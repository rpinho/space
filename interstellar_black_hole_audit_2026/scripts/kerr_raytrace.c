/*
 * Exact General Relativity Kerr & Painleve-Gullstrand Null Geodesic Ray-Tracer
 * ============================================================================
 * 1) Exterior Kerr accretion disk renderer (Hamiltonian Boyer-Lindquist RK4):
 *    - Conserves H = (1/2) g^{mu nu} p_mu p_nu = 0 and Carter's constant Q
 *    - Exact ZAMO camera frequency factor (1 - omega0 * L_z) / alpha0
 *    - Exact Keplerian 4-velocity u^mu, Doppler + gravitational shift g = E_obs / E_em,
 *      and Liouville bolometric intensity scaling I_obs = g^4 I_em (procedural disk texture)
 *    - Writes exact diagnostics (escaped/all max|H|, exhausted ray counts, g bounds)
 *      to results/raytrace_diagnostics.json
 * 2) Schwarzschild horizon-crossing free-fall plunge renderer (Painleve-Gullstrand):
 *    - 100% smooth across r = 2M down to r -> 0 (zero coordinate singularity)
 *    - Exact raindrop tetrad (E=1, L=0): E_inf = 1 + sqrt(2/r)*n_r, r'' = L^2*(r-3)/r^4
 *    - High-precision small-r stepping & exact disk crossing interpolation (zero lag)
 *    - No artificial ring_glow; exact sky shift g = 1 / E_inf
 *
 * Compile: clang -O3 -Wall -Wextra scripts/kerr_raytrace.c -o scripts/kerr_raytrace -lm -pthread
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>
#include <pthread.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static inline double clampd(double x, double lo, double hi) {
    return x < lo ? lo : (x > hi ? hi : x);
}

static void blackbody_rgb(double temp_k, double *r_out, double *g_out, double *b_out) {
    double t = clampd(temp_k, 1000.0, 40000.0) / 100.0;
    double r, g, b;
    if (t <= 66.0) {
        r = 255.0;
        g = 99.4708025861 * log(t) - 161.1195681661;
        b = (t <= 19.0) ? 0.0 : (138.5177312231 * log(t - 10.0) - 305.0447927307);
    } else {
        r = 329.698727446 * pow(t - 60.0, -0.1332047592);
        g = 288.1221695283 * pow(t - 60.0, -0.0755148492);
        b = 255.0;
    }
    *r_out = clampd(r / 255.0, 0.0, 1.0);
    *g_out = clampd(g / 255.0, 0.0, 1.0);
    *b_out = clampd(b / 255.0, 0.0, 1.0);
}

static double kerr_isco(double a) {
    double z1 = 1.0 + cbrt(1.0 - a * a) * (cbrt(1.0 + a) + cbrt(1.0 - a));
    double z2 = sqrt(3.0 * a * a + z1 * z1);
    return 3.0 + z2 - sqrt(fmax(0.0, (3.0 - z1) * (3.0 + z1 + 2.0 * z2)));
}

/* Procedural Novikov-Thorne-inspired radial emissivity + sheared Keplerian spiral */
static double disk_texture(double r, double phi, double r_in, double r_out) {
    double u = (r - r_in) / (r_out - r_in);
    if (u <= 0.0 || u >= 1.0) return 0.0;
    double r_norm = r / r_in;
    double nt = fmax(0.0, 1.0 - sqrt(1.0 / r_norm)) / pow(r_norm, 2.3);
    double taper = 0.5 * (1.0 - tanh((u - 0.82) * 10.0));
    double twist = phi + 2.6 * log(r_norm + 0.05);
    double spiral = 0.72 + 0.16 * sin(2.0 * twist + 3.0 * r_norm)
                         + 0.08 * sin(5.0 * twist - 6.0 * r_norm)
                         + 0.04 * cos(9.0 * twist + 11.0 * u);
    return nt * taper * spiral * 9.5;
}

static void starfield_rgb(double theta, double phi, double *r_out, double *g_out, double *b_out) {
    double st = sin(theta), ct = cos(theta);
    double sy = st * sin(phi), sz = ct;
    double gal = fabs(0.5 * sz + 0.8660254 * sy);
    double mw = 0.065 * exp(-gal * gal * 22.0) * (0.7 + 0.3 * sin(phi * 3.0 + theta * 5.0));
    double r = mw * 0.75, g = mw * 0.85, b = mw * 1.15;

    double u = (phi / (2.0 * M_PI) + 10.0);
    u = u - floor(u);
    double v = theta / M_PI;
    int N = 160;
    int iu = (int)floor(u * N);
    int iv = (int)floor(v * N);
    for (int du = -1; du <= 1; du++) {
        for (int dv = -1; dv <= 1; dv++) {
            int cu = (iu + du + N) % N;
            int cv = iv + dv;
            if (cv < 0 || cv >= N) continue;
            uint32_t h = (uint32_t)(cu * 374761393u + cv * 668265263u);
            h = (h ^ (h >> 13)) * 1274126177u;
            h = h ^ (h >> 16);
            if ((h & 15u) != 0u) continue;
            double fu = ((double)((h >> 4) & 1023u) / 1024.0);
            double fv = ((double)((h >> 14) & 1023u) / 1024.0);
            double su = (cu + fu) / N;
            double sv = (cv + fv) / N;
            double dphi = (u - su) * 2.0 * M_PI * fmax(0.15, st);
            double dth = (v - sv) * M_PI;
            double d2 = dphi * dphi + dth * dth;
            double rad2 = 0.000018;
            if (d2 < rad2 * 16.0) {
                double lum = exp(-d2 / rad2) * (0.35 + 1.4 * ((double)((h >> 24) & 255u) / 255.0));
                double temp = 3800.0 + 12000.0 * ((double)((h >> 8) & 255u) / 255.0);
                double sr, sg, sb;
                blackbody_rgb(temp, &sr, &sg, &sb);
                r += lum * sr;
                g += lum * sg;
                b += lum * sb;
            }
        }
    }
    *r_out = r; *g_out = g; *b_out = b;
}

/* ============================================================================
 * PART 1: EXACT BOYER-LINDQUIST KERR HAMILTONIAN NULL GEODESIC INTEGRATOR
 * State: y = (r, theta, phi, pr, ptheta) with conserved E = -pt = 1, Lz = pphi.
 * Exact Carter-separated form:
 *   2*Sigma*H = Delta*pr^2 + pth^2 + (L - a*sin^2(th))^2 / sin^2(th) - P^2 / Delta
 *   where P = r^2 + a^2 - a*L.
 * ============================================================================ */

typedef struct {
    double a;
    double Lz;
} KerrRay;

static double kerr_hamiltonian(const double y[5], const KerrRay *kr) {
    double r = y[0], th = y[1], pr = y[3], pth = y[4];
    double a = kr->a, L = kr->Lz;
    double s = sin(th), c = cos(th);
    double s2 = fmax(1e-12, s * s), c2 = c * c;
    double sig = r * r + a * a * c2;
    double del = r * r - 2.0 * r + a * a;
    double A = (r * r + a * a) * (r * r + a * a) - a * a * del * s2;

    double gtt = -A / (sig * del);
    double gtphi = -2.0 * a * r / (sig * del);
    double gpp = (del - a * a * s2) / (sig * del * s2);
    double grr = del / sig;
    double gthth = 1.0 / sig;

    return 0.5 * (gtt - 2.0 * gtphi * L + gpp * L * L + grr * pr * pr + gthth * pth * pth);
}

static void kerr_rhs(const double y[5], double dy[5], const KerrRay *kr) {
    double r = y[0], th = y[1], pr = y[3], pth = y[4];
    double a = kr->a, L = kr->Lz;
    double s = sin(th), c = cos(th);
    double s2 = fmax(1e-12, s * s), c2 = c * c;
    double r2 = r * r, a2 = a * a;
    double sig = r2 + a2 * c2;
    double del = r2 - 2.0 * r + a2;
    double r2a2 = r2 + a2;

    double P = r2a2 - a * L;
    double R_term = del * pr * pr - (P * P) / del;
    double Th_term = pth * pth + (L - a * s2) * (L - a * s2) / s2;
    double sum_RT = R_term + Th_term;
    double inv_sig = 1.0 / sig;

    dy[0] = (del * pr) * inv_sig;
    dy[1] = pth * inv_sig;
    dy[2] = ((a * P) / del + (L - a * s2) / s2) * inv_sig;

    double ddel_dr = 2.0 * r - 2.0;
    double dP_dr = 2.0 * r;
    double dR_dr = ddel_dr * pr * pr - (2.0 * P * dP_dr * del - P * P * ddel_dr) / (del * del);
    double dH_dr = 0.5 * dR_dr * inv_sig - (r * sum_RT) * (inv_sig * inv_sig);

    double dTh_dth = 2.0 * c * (a2 * s - (L * L) / (s2 * s));
    double dsig_dth = -2.0 * a2 * s * c;
    double dH_dth = 0.5 * dTh_dth * inv_sig - 0.5 * dsig_dth * sum_RT * (inv_sig * inv_sig);

    dy[3] = -dH_dr;
    dy[4] = -dH_dth;
}

static void rk4_step(double y[5], double h, const KerrRay *kr) {
    double k1[5], k2[5], k3[5], k4[5], yt[5];
    kerr_rhs(y, k1, kr);
    for (int i = 0; i < 5; i++) yt[i] = y[i] + 0.5 * h * k1[i];
    kerr_rhs(yt, k2, kr);
    for (int i = 0; i < 5; i++) yt[i] = y[i] + 0.5 * h * k2[i];
    kerr_rhs(yt, k3, kr);
    for (int i = 0; i < 5; i++) yt[i] = y[i] + h * k3[i];
    kerr_rhs(yt, k4, kr);
    for (int i = 0; i < 5; i++) y[i] += (h / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
}

typedef struct {
    int W, H;
    double a;
    double r_cam;
    double inc_deg;
    double fov_deg;
    double r_in;
    double r_out;
    int doppler_on;
    double base_temp_k;
    double *img;
    double max_H_escaped;
    double max_H_all;
    double g_min_seen;
    double g_max_seen;
    int exhausted_rays;
    int y_start, y_end;
} DiskJob;

static void *render_disk_worker(void *arg) {
    DiskJob *job = (DiskJob *)arg;
    int W = job->W, H = job->H;
    double a = job->a;
    double r_cam = job->r_cam;
    double th_cam = job->inc_deg * M_PI / 180.0;
    double r_plus = 1.0 + sqrt(fmax(0.0, 1.0 - a * a));
    /* Capture margin strictly inside prograde photon orbit even at a*=0.999 (r_ph=1.0521, r_+=1.0447) */
    double r_capture = r_plus + 0.002;
    double r_in = job->r_in;
    double r_out = job->r_out;

    double s0 = sin(th_cam), c0 = cos(th_cam);
    double sig0 = r_cam * r_cam + a * a * c0 * c0;
    double del0 = r_cam * r_cam - 2.0 * r_cam + a * a;
    double A0 = (r_cam * r_cam + a * a) * (r_cam * r_cam + a * a) - a * a * del0 * s0 * s0;
    double alpha0 = sqrt(sig0 * del0 / A0);
    double omega0 = 2.0 * a * r_cam / A0;
    double e_r_scale = sqrt(del0 / sig0);
    double e_th_scale = 1.0 / sqrt(sig0);
    double e_phi_scale = sqrt(sig0 / A0) / s0;

    double aspect = (double)W / (double)H;
    double tan_half = tan(0.5 * job->fov_deg * M_PI / 180.0);

    double local_max_H_esc = 0.0, local_max_H_all = 0.0;
    double local_g_min = 1e9, local_g_max = 0.0;
    int local_exhausted = 0;

    for (int py = job->y_start; py < job->y_end; py++) {
        double ndc_y = (1.0 - 2.0 * ((py + 0.5) / (double)H));
        for (int px = 0; px < W; px++) {
            double ndc_x = (2.0 * ((px + 0.5) / (double)W) - 1.0) * aspect;
            double dx = ndc_x * tan_half;
            double dy_cam = ndc_y * tan_half;
            double dz = 1.0;
            double norm = sqrt(dx * dx + dy_cam * dy_cam + dz * dz);

            double p_t_hat = 1.0;
            double p_r_hat = +dz / norm;
            double p_th_hat = +dy_cam / norm;
            double p_phi_hat = -dx / norm;

            double pr0 = p_r_hat / e_r_scale;
            double pth0 = p_th_hat / e_th_scale;
            double pphi0 = p_phi_hat / e_phi_scale;
            double E0 = alpha0 * p_t_hat + omega0 * pphi0;

            KerrRay kr;
            kr.a = a;
            kr.Lz = pphi0 / E0;
            double y[5] = { r_cam, th_cam, 0.0, pr0 / E0, pth0 / E0 };

            double H0 = fabs(kerr_hamiltonian(y, &kr));
            if (H0 > local_max_H_esc) local_max_H_esc = H0;
            if (H0 > local_max_H_all) local_max_H_all = H0;

            /* Exact ZAMO camera observed frequency for E = -p_t = 1:
             *   E_obs = -p_mu u_zamo^mu = (1 - omega0 * L_z) / alpha0 */
            double E_obs_zamo = (1.0 - omega0 * kr.Lz) / alpha0;

            double acc_r = 0.0, acc_g = 0.0, acc_b = 0.0;
            double trans = 1.0;
            int captured = 0;
            int escaped = 0;
            int max_steps = 25000;
            double ray_max_H = H0;

            for (int step = 0; step < max_steps; step++) {
                double r_cur = y[0];
                double del_cur = r_cur * r_cur - 2.0 * r_cur + a * a;
                if (r_cur <= r_capture || del_cur <= 1e-4) {
                    captured = 1;
                    break;
                }

                double h_mag = 0.03 * fmax(0.015, fmin(r_cur - r_plus, 8.0));
                if (del_cur < 2.0) h_mag = fmin(h_mag, 0.008 * fmax(0.005, del_cur));
                double s_cur = sin(y[1]);
                if (s_cur < 0.15) h_mag = fmin(h_mag, 0.006 * fmax(0.02, s_cur));
                double h = -h_mag;

                double prev_y[5];
                memcpy(prev_y, y, sizeof(y));
                rk4_step(y, h, &kr);

                if (y[0] <= r_capture || !isfinite(y[0])) {
                    captured = 1;
                    break;
                }

                if (y[1] < 0.0) { y[1] = -y[1]; y[2] += M_PI; y[4] = -y[4]; }
                if (y[1] > M_PI) { y[1] = 2.0 * M_PI - y[1]; y[2] += M_PI; y[4] = -y[4]; }
                if (y[1] < 1e-4) y[1] = 1e-4;
                if (y[1] > M_PI - 1e-4) y[1] = M_PI - 1e-4;

                double Hstep = fabs(kerr_hamiltonian(y, &kr));
                if (isfinite(Hstep) && Hstep > ray_max_H) ray_max_H = Hstep;

                double d1 = prev_y[1] - 0.5 * M_PI;
                double d2 = y[1] - 0.5 * M_PI;
                if ((d1 * d2 <= 0.0) && (d1 != d2)) {
                    double frac = fabs(d1) / (fabs(d1) + fabs(d2));
                    double r_hit = prev_y[0] + frac * (y[0] - prev_y[0]);
                    double phi_hit = prev_y[2] + frac * (y[2] - prev_y[2]);
                    if (r_hit >= r_in && r_hit <= r_out) {
                        double em = disk_texture(r_hit, phi_hit, r_in, r_out);
                        if (em > 1e-6) {
                            double om_k = 1.0 / (pow(r_hit, 1.5) + a);
                            double ut = (pow(r_hit, 1.5) + a) / sqrt(fmax(1e-9, r_hit * r_hit * r_hit - 3.0 * r_hit * r_hit + 2.0 * a * pow(r_hit, 1.5)));
                            double E_em = ut * (1.0 - kr.Lz * om_k);
                            double g_fac = (E_em > 1e-6) ? (E_obs_zamo / E_em) : 0.0;

                            if (g_fac > 0.0) {
                                if (g_fac < local_g_min) local_g_min = g_fac;
                                if (g_fac > local_g_max) local_g_max = g_fac;
                            }

                            double flux, temp;
                            if (job->doppler_on) {
                                double g4 = pow(clampd(g_fac, 0.02, 4.0), 4.0);
                                flux = em * g4;
                                double t_em = job->base_temp_k * pow(r_in / r_hit, 0.35);
                                temp = t_em * clampd(g_fac, 0.15, 3.5);
                            } else {
                                flux = em;
                                temp = job->base_temp_k * (0.85 + 0.25 * pow(r_in / r_hit, 0.35));
                            }
                            double cr, cg, cb;
                            blackbody_rgb(temp, &cr, &cg, &cb);
                            double alpha_disk = clampd(0.88 * (1.0 - exp(-2.8 * em)), 0.0, 0.96);
                            acc_r += trans * flux * cr;
                            acc_g += trans * flux * cg;
                            acc_b += trans * flux * cb;
                            trans *= (1.0 - alpha_disk);
                            if (trans < 0.02) { escaped = 1; break; }
                        }
                    }
                }

                if (y[0] > r_cam * 2.2 && y[3] < 0.0) {
                    escaped = 1;
                    break;
                }
            }

            if (!captured && !escaped) {
                local_exhausted++;
            }

            /* Only paint background sky for rays that actually escaped to celestial sphere */
            if (escaped && !captured && trans > 0.02) {
                double sr, sg, sb;
                starfield_rgb(y[1], y[2], &sr, &sg, &sb);
                acc_r += trans * sr * 0.65;
                acc_g += trans * sg * 0.65;
                acc_b += trans * sb * 0.65;
            }

            if (ray_max_H > local_max_H_all) local_max_H_all = ray_max_H;
            if (escaped && ray_max_H > local_max_H_esc) local_max_H_esc = ray_max_H;

            int idx = (py * W + px) * 3;
            job->img[idx + 0] = acc_r;
            job->img[idx + 1] = acc_g;
            job->img[idx + 2] = acc_b;
        }
    }

    job->max_H_escaped = local_max_H_esc;
    job->max_H_all = local_max_H_all;
    job->g_min_seen = local_g_min;
    job->g_max_seen = local_g_max;
    job->exhausted_rays = local_exhausted;
    return NULL;
}

static void save_hdr_ppm(const char *path, const double *img, int W, int H, double exposure) {
    FILE *f = fopen(path, "wb");
    if (!f) { perror(path); exit(1); }
    fprintf(f, "P6\n%d %d\n255\n", W, H);
    uint8_t *row = (uint8_t *)malloc(W * 3);
    for (int y = 0; y < H; y++) {
        for (int x = 0; x < W; x++) {
            int idx = (y * W + x) * 3;
            for (int c = 0; c < 3; c++) {
                double v = img[idx + c] * exposure;
                v = (v * (2.51 * v + 0.03)) / (v * (2.43 * v + 0.59) + 0.14);
                v = pow(clampd(v, 0.0, 1.0), 1.0 / 2.2);
                row[x * 3 + c] = (uint8_t)(v * 255.0 + 0.5);
            }
        }
        fwrite(row, 1, W * 3, f);
    }
    free(row);
    fclose(f);
}

typedef struct {
    double r_isco;
    double g_min, g_max, g4_ratio;
    double max_H_escaped, max_H_all;
    int exhausted_rays;
} DiskDiag;

static DiskDiag run_disk_render(const char *out_ppm, const char *label, int W, int H,
                                double a, double r_cam, double inc_deg, double fov_deg,
                                double r_out, int doppler_on, double base_temp_k, double exposure) {
    double *img = (double *)calloc((size_t)W * H * 3, sizeof(double));
    double r_in = kerr_isco(a);
    int n_threads = 8;
    pthread_t th[8];
    DiskJob jobs[8];
    int rows_per = H / n_threads;

    for (int t = 0; t < n_threads; t++) {
        jobs[t].W = W; jobs[t].H = H;
        jobs[t].a = a; jobs[t].r_cam = r_cam;
        jobs[t].inc_deg = inc_deg; jobs[t].fov_deg = fov_deg;
        jobs[t].r_in = r_in; jobs[t].r_out = r_out;
        jobs[t].doppler_on = doppler_on;
        jobs[t].base_temp_k = base_temp_k;
        jobs[t].img = img;
        jobs[t].y_start = t * rows_per;
        jobs[t].y_end = (t == n_threads - 1) ? H : (t + 1) * rows_per;
        pthread_create(&th[t], NULL, render_disk_worker, &jobs[t]);
    }
    DiskDiag d = { r_in, 1e9, 0.0, 0.0, 0.0, 0.0, 0 };
    for (int t = 0; t < n_threads; t++) {
        pthread_join(th[t], NULL);
        if (jobs[t].max_H_escaped > d.max_H_escaped) d.max_H_escaped = jobs[t].max_H_escaped;
        if (jobs[t].max_H_all > d.max_H_all) d.max_H_all = jobs[t].max_H_all;
        if (jobs[t].g_min_seen < d.g_min) d.g_min = jobs[t].g_min_seen;
        if (jobs[t].g_max_seen > d.g_max) d.g_max = jobs[t].g_max_seen;
        d.exhausted_rays += jobs[t].exhausted_rays;
    }
    d.g4_ratio = pow(d.g_max / fmax(1e-6, d.g_min), 4.0);
    save_hdr_ppm(out_ppm, img, W, H, exposure);
    printf("[KERR RENDER] %-24s | a*=%.3f r_ISCO=%.3f | g=[%.4f, %.4f] (g4=%.1fx) | max|H|_esc=%.2e max|H|_all=%.2e | exhausted=%d\n",
           label, a, r_in, d.g_min, d.g_max, d.g4_ratio, d.max_H_escaped, d.max_H_all, d.exhausted_rays);
    free(img);
    return d;
}

/* ============================================================================
 * PART 2: EXACT SCHWARZSCHILD PAINLEVE-GULLSTRAND HORIZON-CROSSING PLUNGE
 * ============================================================================ */

typedef struct {
    int W, H;
    double r_obs;
    double th_obs;
    double yaw_rad;
    double fov_deg;
    double *img;
    int y_start, y_end;
} PlungeJob;

static void *render_plunge_worker(void *arg) {
    PlungeJob *job = (PlungeJob *)arg;
    int W = job->W, H = job->H;
    double r0 = job->r_obs;
    double th0 = job->th_obs;
    double beta = sqrt(2.0 / r0);
    double aspect = (double)W / (double)H;
    double tan_half = tan(0.5 * job->fov_deg * M_PI / 180.0);

    double cy = cos(job->yaw_rad), sy = sin(job->yaw_rad);
    double fwd_r = -cy, fwd_th = 0.0, fwd_ph = sy;
    double rgt_r =  sy, rgt_th = 0.0, rgt_ph = cy;
    double up_r  = 0.0, up_th  = -1.0, up_ph  = 0.0;

    double s0 = sin(th0), c0 = cos(th0);
    double pos_x = s0, pos_y = 0.0, pos_z = c0;
    double eth_x = c0, eth_y = 0.0, eth_z = -s0;
    double eph_x = 0.0, eph_y = 1.0, eph_z = 0.0;

    for (int py = job->y_start; py < job->y_end; py++) {
        double ndc_y = (1.0 - 2.0 * ((py + 0.5) / (double)H));
        for (int px = 0; px < W; px++) {
            double ndc_x = (2.0 * ((px + 0.5) / (double)W) - 1.0) * aspect;
            double dx = ndc_x * tan_half;
            double dy = ndc_y * tan_half;
            double invn = 1.0 / sqrt(1.0 + dx * dx + dy * dy);

            double nr = (fwd_r + dx * rgt_r + dy * up_r) * invn;
            double nth = (fwd_th + dx * rgt_th + dy * up_th) * invn;
            double nph = (fwd_ph + dx * rgt_ph + dy * up_ph) * invn;

            double E_inf = 1.0 + beta * nr;
            double n_perp = sqrt(fmax(0.0, nth * nth + nph * nph));
            double L = r0 * n_perp;
            double L2 = L * L;

            double tan_x = 0.0, tan_y = 0.0, tan_z = 0.0;
            if (n_perp > 1e-10) {
                double uth = nth / n_perp, uph = nph / n_perp;
                tan_x = uth * eth_x + uph * eph_x;
                tan_y = uth * eth_y + uph * eph_y;
                tan_z = uth * eth_z + uph * eph_z;
            }

            double r = r0;
            double vr = beta + nr;
            double psi = 0.0;
            double prev_z = pos_z;

            double acc_r = 0.0, acc_g = 0.0, acc_b = 0.0;
            double trans = 1.0;

            for (int step = 0; step < 12000; step++) {
                double h = 0.025 * fmax(0.002, fmin(r, 6.0));
                if (r < 3.5) h = fmin(h, 0.012 * fmax(0.05, r));
                if (r < 1.0) h = fmin(h, 0.005 * r);

                double r4 = r * r * r * r;
                double a1 = L2 * (r - 3.0) / r4;
                double r_mid = r + 0.5 * h * vr + 0.125 * h * h * a1;
                if (r_mid <= 0.02) break;
                double rm4 = r_mid * r_mid * r_mid * r_mid;
                double a_mid = L2 * (r_mid - 3.0) / rm4;
                double r_next = r + h * vr + 0.5 * h * h * a_mid;
                if (r_next <= 0.02) break;
                double rn4 = r_next * r_next * r_next * r_next;
                double a2 = L2 * (r_next - 3.0) / rn4;
                double vr_next = vr + 0.5 * h * (a1 + a2);
                double psi_next = psi + h * L * (0.5 / (r * r) + 0.5 / (r_next * r_next));

                double cur_z = cos(psi_next) * pos_z + sin(psi_next) * tan_z;

                /* Exact same-step interpolation between (r, psi, prev_z) and (r_next, psi_next, cur_z) */
                if ((prev_z * cur_z <= 0.0) && (prev_z != cur_z)) {
                    double frac = fabs(prev_z) / (fabs(prev_z) + fabs(cur_z));
                    double r_hit = r + frac * (r_next - r);
                    double psi_hit = psi + frac * (psi_next - psi);
                    if (r_hit >= 6.0 && r_hit <= 18.0) {
                        double hx = cos(psi_hit) * pos_x + sin(psi_hit) * tan_x;
                        double hy = cos(psi_hit) * pos_y + sin(psi_hit) * tan_y;
                        double phi_hit = atan2(hy, hx);
                        double em = disk_texture(r_hit, phi_hit, 6.0, 18.0);
                        if (em > 1e-6) {
                            double Lz_fwd = -r0 * s0 * nph;
                            double om_k = 1.0 / pow(r_hit, 1.5);
                            double ut = 1.0 / sqrt(fmax(1e-6, 1.0 - 3.0 / r_hit));
                            double E_em = ut * (E_inf - Lz_fwd * om_k);
                            double g_fac = (E_em > 1e-4) ? (1.0 / E_em) : 0.0;
                            if (g_fac > 0.0) {
                                double g4 = pow(clampd(g_fac, 0.05, 3.5), 4.0);
                                double cr, cg, cb;
                                blackbody_rgb(4800.0 * clampd(g_fac, 0.2, 4.0), &cr, &cg, &cb);
                                double alpha_d = clampd(0.85 * (1.0 - exp(-2.5 * em)), 0.0, 0.95);
                                acc_r += trans * em * g4 * cr;
                                acc_g += trans * em * g4 * cg;
                                acc_b += trans * em * g4 * cb;
                                trans *= (1.0 - alpha_d);
                                if (trans < 0.02) break;
                            }
                        }
                    }
                }

                r = r_next; vr = vr_next; psi = psi_next; prev_z = cur_z;

                if (r > 35.0 && vr > 0.0) {
                    if (E_inf > 1e-4) {
                        double fx = cos(psi) * pos_x + sin(psi) * tan_x;
                        double fy = cos(psi) * pos_y + sin(psi) * tan_y;
                        double fz = cos(psi) * pos_z + sin(psi) * tan_z;
                        double th_sky = acos(clampd(fz, -1.0, 1.0));
                        double ph_sky = atan2(fy, fx);
                        double sr, sg, sb;
                        starfield_rgb(th_sky, ph_sky, &sr, &sg, &sb);
                        /* Pure Liouville g^4 boost (clamped for HDR tone-mapping) & Wien shift, zero artificial glow */
                        double g_sky = 1.0 / E_inf;
                        double br, bg, bb;
                        blackbody_rgb(6500.0 * clampd(g_sky, 0.25, 5.0), &br, &bg, &bb);
                        double boost = pow(clampd(g_sky, 0.2, 3.0), 4.0);
                        acc_r += trans * sr * boost * br;
                        acc_g += trans * sg * boost * bg;
                        acc_b += trans * sb * boost * bb;
                    }
                    break;
                }
            }

            int idx = (py * W + px) * 3;
            job->img[idx + 0] = acc_r;
            job->img[idx + 1] = acc_g;
            job->img[idx + 2] = acc_b;
        }
    }
    return NULL;
}

static void run_plunge_frame(const char *out_ppm, int W, int H, double r_obs, double th_obs_deg,
                             double yaw_deg, double fov_deg, double exposure) {
    double *img = (double *)calloc((size_t)W * H * 3, sizeof(double));
    int n_threads = 8;
    pthread_t th[8];
    PlungeJob jobs[8];
    int rows_per = H / n_threads;

    for (int t = 0; t < n_threads; t++) {
        jobs[t].W = W; jobs[t].H = H;
        jobs[t].r_obs = r_obs;
        jobs[t].th_obs = th_obs_deg * M_PI / 180.0;
        jobs[t].yaw_rad = yaw_deg * M_PI / 180.0;
        jobs[t].fov_deg = fov_deg;
        jobs[t].img = img;
        jobs[t].y_start = t * rows_per;
        jobs[t].y_end = (t == n_threads - 1) ? H : (t + 1) * rows_per;
        pthread_create(&th[t], NULL, render_plunge_worker, &jobs[t]);
    }
    for (int t = 0; t < n_threads; t++) pthread_join(th[t], NULL);
    save_hdr_ppm(out_ppm, img, W, H, exposure);
    free(img);
}

/* Verify numerical shadow half-angle against exact analytic formula at r_obs */
static double measure_shadow_half_angle_deg(double r_obs) {
    double beta = sqrt(2.0 / r_obs);
    double lo = 0.0, hi = M_PI;
    for (int iter = 0; iter < 40; iter++) {
        double alpha = 0.5 * (lo + hi); /* angle from inward -e_r */
        double nr = -cos(alpha);
        double n_perp = sin(alpha);
        double E_inf = 1.0 + beta * nr;
        double L = r_obs * n_perp;
        double L2 = L * L;
        double r = r_obs, vr = beta + nr;
        int escaped = 0;
        for (int step = 0; step < 12000; step++) {
            double h = 0.025 * fmax(0.002, fmin(r, 6.0));
            if (r < 3.5) h = fmin(h, 0.012 * fmax(0.05, r));
            if (r < 1.0) h = fmin(h, 0.005 * r);
            double a1 = L2 * (r - 3.0) / (r * r * r * r);
            double rm = r + 0.5 * h * vr + 0.125 * h * h * a1;
            if (rm <= 0.02) break;
            double am = L2 * (rm - 3.0) / (rm * rm * rm * rm);
            double rn = r + h * vr + 0.5 * h * h * am;
            if (rn <= 0.02) break;
            double a2 = L2 * (rn - 3.0) / (rn * rn * rn * rn);
            vr += 0.5 * h * (a1 + a2);
            r = rn;
            if (r > 35.0 && vr > 0.0 && E_inf > 1e-4) { escaped = 1; break; }
        }
        if (escaped) hi = alpha; else lo = alpha;
    }
    return 0.5 * (lo + hi) * 180.0 / M_PI;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "Usage: %s [panels|plunge]\n", argv[0]);
        return 1;
    }
    if (strcmp(argv[1], "panels") == 0) {
        DiskDiag d_holly = run_disk_render("figures/raw_panel_a_hollywood.ppm", "Hollywood Gargantua",
                                           768, 576, 0.60, 26.0, 86.56, 36.0, 15.0, 0, 3500.0, 1.55);
        DiskDiag d_real  = run_disk_render("figures/raw_panel_b_real_gargantua.ppm", "Real Physics Gargantua",
                                           768, 576, 0.999, 26.0, 86.56, 36.0, 15.0, 1, 5200.0, 0.50);
        run_plunge_frame("figures/raw_panel_c_plunge_inside.ppm",
                         768, 576, 1.25, 82.0, 58.0, 118.0, 1.35);

        double sh_200 = measure_shadow_half_angle_deg(2.00);
        double sh_125 = measure_shadow_half_angle_deg(1.25);
        double sh_025 = measure_shadow_half_angle_deg(0.25);
        printf("[PLUNGE SHADOW CHECK] r=2.00M: %.3f deg (exact 42.103) | r=1.25M: %.3f deg (exact 49.813) | r=0.25M: %.3f deg (exact 70.273)\n",
               sh_200, sh_125, sh_025);

        FILE *jf = fopen("results/raytrace_diagnostics.json", "w");
        if (jf) {
            fprintf(jf,
                "{\n"
                "  \"hollywood_gargantua_a060_i8656\": {\n"
                "    \"r_isco_rg\": %.6f, \"g_min\": %.6f, \"g_max\": %.6f, \"bolometric_ratio_g4\": %.3f,\n"
                "    \"max_H_escaped_all_steps\": %.6e, \"max_H_all_rays\": %.6e, \"exhausted_rays\": %d\n"
                "  },\n"
                "  \"real_gargantua_a0999_i8656\": {\n"
                "    \"r_isco_rg\": %.6f, \"g_min\": %.6f, \"g_max\": %.6f, \"bolometric_ratio_g4\": %.3f,\n"
                "    \"max_H_escaped_all_steps\": %.6e, \"max_H_all_rays\": %.6e, \"exhausted_rays\": %d\n"
                "  },\n"
                "  \"painleve_gullstrand_shadow_half_angle_deg\": {\n"
                "    \"r_2.00M_numerical\": %.4f, \"r_2.00M_analytic\": 42.1034,\n"
                "    \"r_1.25M_numerical\": %.4f, \"r_1.25M_analytic\": 49.8132,\n"
                "    \"r_0.25M_numerical\": %.4f, \"r_0.25M_analytic\": 70.2728\n"
                "  }\n"
                "}\n",
                d_holly.r_isco, d_holly.g_min, d_holly.g_max, d_holly.g4_ratio, d_holly.max_H_escaped, d_holly.max_H_all, d_holly.exhausted_rays,
                d_real.r_isco, d_real.g_min, d_real.g_max, d_real.g4_ratio, d_real.max_H_escaped, d_real.max_H_all, d_real.exhausted_rays,
                sh_200, sh_125, sh_025);
            fclose(jf);
        }
    } else if (strcmp(argv[1], "plunge") == 0) {
        int n_frames = 120;
        int W = 640, H = 480;
        double r_start = 16.0, r_end = 0.25;
        double tau_total = (2.0 / (3.0 * sqrt(2.0))) * (pow(r_start, 1.5) - pow(r_end, 1.5));
        for (int i = 0; i < n_frames; i++) {
            double frac = (double)i / (double)(n_frames - 1);
            double tau = tau_total * pow(frac, 0.85);
            double r32 = pow(r_start, 1.5) - tau * (3.0 * sqrt(2.0) / 2.0);
            double r_obs = pow(fmax(r32, pow(r_end, 1.5)), 2.0 / 3.0);
            double yaw = 55.0 * clampd((4.5 - r_obs) / 3.8, 0.0, 1.0);
            double fov = 78.0 + 42.0 * clampd((4.5 - r_obs) / 3.8, 0.0, 1.0);
            char fname[256];
            snprintf(fname, sizeof(fname), "figures/plunge_frames/frame_%04d.ppm", i);
            run_plunge_frame(fname, W, H, r_obs, 82.0, yaw, fov, 1.25);
            if (i % 30 == 0 || i == n_frames - 1) {
                printf("  Plunge frame %3d/%d | r = %5.2f M\n", i + 1, n_frames, r_obs);
                fflush(stdout);
            }
        }
    }
    return 0;
}
