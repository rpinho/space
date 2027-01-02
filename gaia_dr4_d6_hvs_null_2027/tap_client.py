"""Minimal, zero-assert TAP client for ESA Gaia (sync + async) and CDS services."""

import csv
import io
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET


ESA_SYNC = "https://gea.esac.esa.int/tap-server/tap/sync"
ESA_ASYNC = "https://gea.esac.esa.int/tap-server/tap/async"


def tap_sync_csv(url, query, timeout=90, retries=6, backoff=4.0):
    params = urllib.parse.urlencode(
        {
            "REQUEST": "doQuery",
            "LANG": "ADQL",
            "FORMAT": "csv",
            "QUERY": query,
        }
    )
    req_url = f"{url}?{params}"
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                req_url, headers={"User-Agent": "cosmic-hunt-2-hvs/1.0"}
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                body = resp.read().decode("utf-8", errors="replace")
            if body.lstrip().startswith("<") and ("SERVICE ERROR" in body or "ERROR" in body.upper()):
                last_err = RuntimeError(f"TAP XML/HTML error: {body[:300]}")
                time.sleep(backoff * (attempt + 1))
                continue
            reader = csv.DictReader(io.StringIO(body))
            return list(reader)
        except urllib.error.HTTPError as exc:
            err_body = ""
            try:
                err_body = exc.read().decode("utf-8", errors="replace")[:300]
            except Exception:
                pass
            last_err = RuntimeError(f"HTTP {exc.code}: {err_body}")
            if exc.code in (429, 500, 502, 503, 504):
                time.sleep(backoff * (attempt + 1))
                continue
            raise last_err
        except Exception as exc:
            last_err = exc
            time.sleep(backoff * (attempt + 1))
    raise RuntimeError(f"TAP sync failed after {retries} retries: {last_err}")


def tap_async_csv(async_url, query, timeout=300, poll_interval=4.0):
    data = urllib.parse.urlencode(
        {
            "REQUEST": "doQuery",
            "LANG": "ADQL",
            "FORMAT": "csv",
            "PHASE": "RUN",
            "QUERY": query,
        }
    ).encode("utf-8")

    class NoRedirect(urllib.request.HTTPRedirectHandler):
        def redirect_request(self, req, fp, code, msg, headers, newurl):
            return None

    opener = urllib.request.build_opener(NoRedirect)
    req = urllib.request.Request(
        async_url,
        data=data,
        headers={
            "User-Agent": "cosmic-hunt-2-hvs/1.0",
            "Content-Type": "application/x-www-form-urlencoded",
        },
        method="POST",
    )
    job_url = None
    try:
        with opener.open(req, timeout=60) as resp:
            job_url = resp.headers.get("Location")
            if not job_url:
                body = resp.read().decode("utf-8", errors="replace")
                root = ET.fromstring(body)
                for elem in root.iter():
                    if elem.tag.endswith("jobId") and elem.text:
                        job_url = f"{async_url.rstrip('/')}/{elem.text.strip()}"
                        break
    except urllib.error.HTTPError as exc:
        if exc.code in (301, 302, 303, 307, 308):
            job_url = exc.headers.get("Location")
        else:
            err_body = exc.read().decode("utf-8", errors="replace")[:400]
            raise RuntimeError(f"TAP async submit HTTP {exc.code}: {err_body}")

    if not job_url:
        raise RuntimeError("TAP async did not return a job URL")

    t0 = time.time()
    phase = "UNKNOWN"
    while time.time() - t0 < timeout:
        with urllib.request.urlopen(f"{job_url}/phase", timeout=30) as resp:
            phase = resp.read().decode("utf-8", errors="replace").strip()
        if phase == "COMPLETED":
            break
        if phase in ("ERROR", "ABORTED"):
            err_txt = ""
            try:
                with urllib.request.urlopen(f"{job_url}/error", timeout=30) as resp:
                    err_txt = resp.read().decode("utf-8", errors="replace")[:2000]
            except Exception:
                pass
            raise RuntimeError(f"TAP async job {phase}: {err_txt}")
        time.sleep(poll_interval)

    if phase != "COMPLETED":
        raise RuntimeError(f"TAP async timed out in phase {phase} ({job_url})")

    with urllib.request.urlopen(f"{job_url}/results/result", timeout=120) as resp:
        body = resp.read().decode("utf-8", errors="replace")
    reader = csv.DictReader(io.StringIO(body))
    return list(reader)


def gaia_query(query, prefer_async=False, timeout=300):
    if prefer_async:
        return tap_async_csv(ESA_ASYNC, query, timeout=timeout)
    try:
        return tap_sync_csv(ESA_SYNC, query, timeout=60, retries=3, backoff=3.0)
    except Exception:
        return tap_async_csv(ESA_ASYNC, query, timeout=timeout)
