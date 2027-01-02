"""Resilient public astronomical archive clients (Gaia DR4, IRSA WISE/NEOWISE, ALeRCE ZTF, Gaia Alerts, Simbad)."""

from __future__ import annotations

import csv
import io
import time
from typing import Any

import requests

ESA_TAP_ASYNC = "https://gea.esac.esa.int/tap-server/tap/async"
ESA_TAP_SYNC = "https://gea.esac.esa.int/tap-server/tap/sync"
IRSA_TAP_SYNC = "https://irsa.ipac.caltech.edu/TAP/sync"
SIMBAD_TAP_SYNC = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"
ALERCE_ZTF_API = "https://api.alerce.online/ztf/v1"
GAIA_ALERTS_CSV = "https://gsaweb.ast.cam.ac.uk/alerts/alerts.csv"

USER_AGENT = "rpinho-space-technosignature-audit/1.0"


def _parse_csv_rows(text: str) -> list[dict[str, str]]:
    reader = csv.DictReader(io.StringIO(text))
    return [dict(row) for row in reader]


def gaia_async_query(adql: str, timeout: int = 180, max_retries: int = 4) -> list[dict[str, str]]:
    """Run an ADQL query against ESA Gaia TAP async endpoint with retry on transient 5xx."""
    headers = {"User-Agent": USER_AGENT}
    last_err: Exception | None = None
    for attempt in range(max_retries):
        try:
            resp = requests.post(
                ESA_TAP_ASYNC,
                data={
                    "REQUEST": "doQuery",
                    "LANG": "ADQL",
                    "FORMAT": "csv",
                    "PHASE": "RUN",
                    "QUERY": adql,
                },
                headers=headers,
                timeout=30,
                allow_redirects=False,
            )
            if resp.status_code in (429, 500, 502, 503, 504):
                time.sleep(2.5 * (attempt + 1))
                continue
            if resp.status_code not in (302, 303):
                raise RuntimeError(f"ESA async submit failed: HTTP {resp.status_code} {resp.text[:300]}")
            loc = resp.headers["Location"]
            t0 = time.monotonic()
            while time.monotonic() - t0 < timeout:
                ph_resp = requests.get(f"{loc}/phase", headers=headers, timeout=20)
                phase = ph_resp.text.strip()
                if phase == "COMPLETED":
                    res = requests.get(f"{loc}/results/result", headers=headers, timeout=60)
                    res.raise_for_status()
                    return _parse_csv_rows(res.text)
                if phase in ("ERROR", "ABORTED"):
                    err_txt = requests.get(f"{loc}/error", headers=headers, timeout=20).text
                    raise RuntimeError(f"ESA async job {phase}: {err_txt[:500]}")
                time.sleep(2.0)
            raise TimeoutError(f"ESA async job timed out after {timeout}s: {loc}")
        except (requests.RequestException, TimeoutError) as exc:
            last_err = exc
            time.sleep(3.0 * (attempt + 1))
    raise RuntimeError(f"ESA Gaia TAP query failed after {max_retries} attempts: {last_err}")


def irsa_sync_query(adql: str, timeout: int = 90, max_retries: int = 4) -> list[dict[str, str]]:
    """Run an ADQL query against IRSA TAP (AllWISE, NEOWISE-R, Gaia DR3 mirror)."""
    headers = {"User-Agent": USER_AGENT}
    last_err: Exception | None = None
    for attempt in range(max_retries):
        try:
            resp = requests.post(
                IRSA_TAP_SYNC,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                headers=headers,
                timeout=timeout,
            )
            if resp.status_code in (429, 500, 502, 503, 504):
                time.sleep(2.0 * (attempt + 1))
                continue
            resp.raise_for_status()
            if resp.text.lstrip().startswith("<"):
                raise RuntimeError(f"IRSA TAP returned XML/error instead of CSV: {resp.text[:300]}")
            return _parse_csv_rows(resp.text)
        except requests.RequestException as exc:
            last_err = exc
            time.sleep(2.5 * (attempt + 1))
    raise RuntimeError(f"IRSA TAP query failed after {max_retries} attempts: {last_err}")


def simbad_cone_query(ra: float, dec: float, radius_arcsec: float = 10.0, timeout: int = 30) -> list[dict[str, str]]:
    """Query Simbad TAP within radius_arcsec of (ra, dec)."""
    radius_deg = radius_arcsec / 3600.0
    adql = (
        "SELECT TOP 10 main_id, otype, otype_txt, ra, dec, rvz_redshift, "
        f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.7f}, {dec:.7f})) * 3600.0 AS sep_arcsec "
        "FROM basic "
        f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.7f}, {dec:.7f}, {radius_deg:.6f})) = 1 "
        "ORDER BY sep_arcsec ASC"
    )
    try:
        resp = requests.post(
            SIMBAD_TAP_SYNC,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
            headers={"User-Agent": USER_AGENT},
            timeout=timeout,
        )
        if resp.status_code == 200:
            return _parse_csv_rows(resp.text)
    except requests.RequestException:
        return []
    return []


def alerce_ztf_cone(ra: float, dec: float, radius_arcsec: float = 3.0, timeout: int = 20) -> list[dict[str, Any]]:
    """Query ALeRCE ZTF public alert objects within radius_arcsec of (ra, dec)."""
    try:
        resp = requests.get(
            f"{ALERCE_ZTF_API}/objects/",
            params={"ra": f"{ra:.6f}", "dec": f"{dec:.6f}", "radius": f"{radius_arcsec:.2f}", "page_size": 20},
            headers={"User-Agent": USER_AGENT},
            timeout=timeout,
        )
        if resp.status_code == 200:
            data = resp.json()
            return list(data.get("items", []))
    except requests.RequestException:
        return []
    return []


def alerce_ztf_probabilities(oid: str, timeout: int = 15) -> list[dict[str, Any]]:
    """Fetch ALeRCE classifier probabilities for a ZTF object ID."""
    try:
        resp = requests.get(
            f"{ALERCE_ZTF_API}/objects/{oid}/probabilities",
            headers={"User-Agent": USER_AGENT},
            timeout=timeout,
        )
        if resp.status_code == 200:
            return list(resp.json())
    except requests.RequestException:
        return []
    return []


def fetch_gaia_alerts(timeout: int = 45) -> list[dict[str, str]]:
    """Download the complete Gaia Science Alerts catalog CSV."""
    resp = requests.get(GAIA_ALERTS_CSV, headers={"User-Agent": USER_AGENT}, timeout=timeout)
    resp.raise_for_status()
    lines = resp.text.splitlines()
    if lines and lines[0].startswith("#"):
        lines[0] = lines[0].lstrip("#").strip()
    reader = csv.DictReader(lines)
    out: list[dict[str, str]] = []
    for row in reader:
        cleaned = {k.strip(): (v.strip() if isinstance(v, str) else "") for k, v in row.items() if k is not None}
        out.append(cleaned)
    return out
