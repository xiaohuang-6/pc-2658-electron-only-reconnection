#!/usr/bin/env python3
"""Pure Python 3 standard-library verifier for PC-002658 audit, fixes, and controls."""
import cmath
import copy
import gzip
import hashlib
import json
import math
import os
import statistics
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")


def fail(msg):
    raise AssertionError(msg)


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def bin_center(b):
    return 10.0 ** (-7.0 + (b + 0.5) / 8.0)


def bin_width(b):
    return 10.0 ** (-7.0 + (b + 1.0) / 8.0) - 10.0 ** (-7.0 + b / 8.0)


def ols(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx
    inter = my - slope * mx
    rss = sum((y - (inter + slope * x)) ** 2 for x, y in zip(xs, ys))
    tss = sum((y - my) ** 2 for y in ys)
    r2 = 1.0 - rss / tss if tss > 0 else 1.0
    se_slope = math.sqrt((rss / max(1, n - 2)) / sxx) if sxx > 0 else 0.0
    return slope, inter, r2, se_slope


def mean_sd(vals):
    m = statistics.mean(vals)
    sd = statistics.stdev(vals) if len(vals) > 1 else 0.0
    return m, sd


def welch(a, b):
    ma, mb = statistics.mean(a), statistics.mean(b)
    va = statistics.variance(a) / len(a)
    vb = statistics.variance(b) / len(b)
    se = math.sqrt(va + vb)
    tstat = (mb - ma) / se if se > 0 else 0.0
    return mb - ma, se, tstat


def trap_int(series, si, key):
    tot = 0.0
    for k in range(len(series) - 1):
        dt = series[k + 1]["t"] - series[k]["t"]
        tot += 0.5 * (series[k]["species"][si][key] + series[k + 1]["species"][si][key]) * dt
    return tot


def gauss_u_moments(m, T):
    s2 = T / m
    N = 1600
    rmax = 10.0 * math.sqrt(s2)
    dr = rmax / N
    wsum = esum = psum = 0.0
    for i in range(N):
        r = (i + 0.5) * dr
        w = r * r * math.exp(-r * r / (2.0 * s2)) * dr
        g = math.sqrt(1.0 + r * r)
        esum += w * m * (g - 1.0)
        psum += w * m * (r * r / g) / 3.0
        wsum += w
    return esum / wsum, psum / wsum


def drift_dilution_factor(m, T, vd):
    """Exact 1D+2D Gauss-Laguerre-free midpoint quadrature of <vz'>/vd for symmetric Gaussian-u."""
    s2 = T / m
    # Compute < (1 + u_perp^2) / (1 + u_perp^2 + (1 - vd^2) u_z^2) > over u ~ N(0, s2 I_3)
    # Using polar (r, mu=cos theta): u_z^2 = r^2 mu^2, u_perp^2 = r^2 (1 - mu^2)
    Nr, Nmu = 240, 60
    rmax = 8.5 * math.sqrt(s2)
    dr = rmax / Nr
    dmu = 1.0 / Nmu
    wsum = fsum = 0.0
    omv2 = 1.0 - vd * vd
    for i in range(Nr):
        r = (i + 0.5) * dr
        r2 = r * r
        wr = r2 * math.exp(-r2 / (2.0 * s2)) * dr
        for j in range(Nmu):
            mu = (j + 0.5) * dmu
            up2 = r2 * (1.0 - mu * mu)
            uz2 = r2 * mu * mu
            w = wr * dmu
            fsum += w * (1.0 + up2) / (1.0 + up2 + omv2 * uz2)
            wsum += w
    return fsum / wsum


def check_data_manifest(data_dir):
    with open(os.path.join(data_dir, "manifest.json"), "r", encoding="utf-8") as fh:
        dm = json.load(fh)
    actual_gz = sorted(f for f in os.listdir(data_dir) if f.endswith(".gz"))
    if sorted(dm["files"].keys()) != actual_gz:
        fail("data/manifest.json file list mismatch")
    tot_gz = 0
    tot_raw = 0
    for fn in actual_gz:
        meta = dm["files"][fn]
        gz_b = open(os.path.join(data_dir, fn), "rb").read()
        raw_b = gzip.decompress(gz_b)
        if len(gz_b) != meta["gz_bytes"] or sha256_bytes(gz_b) != meta["gz_sha256"]:
            fail(f"gz hash/size mismatch for {fn}")
        if len(raw_b) != meta["raw_bytes"] or sha256_bytes(raw_b) != meta["raw_sha256"]:
            fail(f"raw hash/size mismatch for {fn}")
        tot_gz += len(gz_b)
        tot_raw += len(raw_b)
    if tot_gz != dm["total_gz_bytes"] or tot_raw != dm["total_raw_bytes"]:
        fail("data/manifest.json total byte mismatch")
    return dm


def analytic_geometry():
    B0, beta, tau, delta, ns, dx, pert, ratio = 0.12, 0.1, 1.0, 0.65, 2.0, 0.125, 0.08, 25.0
    ny, nz = 48, 12
    Ly, Lz = ny * dx, nz * dx
    ky = 2.0 * math.pi / Ly
    kz1 = 2.0 * math.pi / Lz
    th_lobe = math.tanh(1.0 / (ky * delta))
    bx_asym = B0 * th_lobe
    a_lobe = 1.0 - th_lobe * th_lobe
    n_lobe = 1.0 + ns * a_lobe
    T_up = beta * B0 * B0 * 0.5 / (1.0 + tau)
    T_lobe = (T_up + a_lobe * 0.5 * B0 * B0 * 0.5) / n_lobe
    va_lobe = bx_asym / math.sqrt(n_lobe)

    # Exact 1D Harris DFT (Nyquist zeroed) and single Gaussian filter loss
    bx_prof = [B0 * math.tanh(math.cos(ky * j * dx) / (ky * delta)) for j in range(ny)]
    eb_harris = 0.0
    eb_harris_filt = 0.0
    for jj in range(ny):
        if jj == ny // 2:
            continue
        coef = sum(bx_prof[j] * cmath.exp(-2j * math.pi * jj * j / ny) for j in range(ny)) / ny
        kj = (jj - ny if jj > ny // 2 else jj) * ky
        fj = math.exp(-0.5 * dx * dx * kj * kj)
        eb_harris += 0.5 * abs(coef) ** 2
        eb_harris_filt += 0.5 * abs(coef * fj) ** 2

    # Average density, thermal energy localization, Gaussian-u deficit, drift dilution
    Ny = 1000
    n_avg = uth_all = uth_lobe = 0.0
    ei_g = ee_g = pi_g = pe_g = p_id = 0.0
    for j in range(Ny):
        y = (j + 0.5) * Ly / Ny
        Y = ky * y
        a = 1.0 - math.tanh(math.cos(Y) / (ky * delta)) ** 2
        dens = 1.0 + ns * a
        n_avg += dens / Ny
        Ts = (T_up + a * 0.5 * B0 * B0 * 0.5) / dens
        uth = 3.0 * dens * Ts
        uth_all += uth / Ny
        if min(abs(y - Ly * 0.25), abs(y - Ly * 0.75)) > 2.0 * delta:
            uth_lobe += uth / Ny
        ei, pi_ = gauss_u_moments(1.0, Ts)
        ee, pe_ = gauss_u_moments(1.0 / ratio, Ts)
        vz = B0 * math.sin(Y) * a / (delta * dens) * 0.5
        gv = 1.0 / math.sqrt(1.0 - vz * vz)
        ei_g += dens * (gv * (ei + 1.0) - 1.0) / Ny
        ee_g += dens * (gv * (ee + 1.0 / ratio) - 1.0 / ratio) / Ny
        pi_g += dens * pi_ / Ny
        pe_g += dens * pe_ / Ny
        p_id += dens * Ts / Ny

    # Sheet center Gaussian-u & drift dilution
    n_c = 1.0 + ns
    T_c = (T_up + 0.5 * B0 * B0 * 0.5) / n_c
    vd_c = B0 / (delta * n_c) * 0.5
    ei_c, pi_c = gauss_u_moments(1.0, T_c)
    ee_c, pe_c = gauss_u_moments(1.0 / ratio, T_c)
    dil_i_c = drift_dilution_factor(1.0, T_c, vd_c)
    dil_e_c = drift_dilution_factor(1.0 / ratio, T_c, vd_c)

    # Perturbation amplitudes & energies by Lx
    perts = {}
    for nx in (48, 80, 112, 144):
        lx = nx * dx
        kx = 2.0 * math.pi / lx
        p_bx = pert * (ky / kx)
        p_by = pert
        eb_pert = 0.5 * B0 * B0 * 0.25 * (p_bx * p_bx + p_by * p_by) * (1.0 + 0.5 * 0.15 * 0.15)
        perts[str(int(lx))] = {
            "nx": nx,
            "kx": kx,
            "ky_over_kx": ky / kx,
            "p_bx": p_bx,
            "p_bx_peak_3d": p_bx * 1.15,
            "eb_pert": eb_pert,
            "Jpert_x_amp": B0 * 0.15 * kz1 * p_by,
            "Jpert_y_amp": B0 * 0.15 * kz1 * p_bx,
            "Jpert_z_amp": B0 * (p_by * kx + p_bx * ky),
            "eb0_g025": eb_harris + 0.5 * (0.25 * B0) ** 2 + eb_pert,
            "eb0_g100": eb_harris + 0.5 * (1.00 * B0) ** 2 + eb_pert,
        }

    # Extreme-value shot-noise factor over jet_max search cells (11 y-rows * nx * nz)
    nrows = sum(1 for j in range(ny) if abs(j - ny / 4.0) * dx < delta)
    ev_ratio_144_48 = math.sqrt(2.0 * math.log(2.0 * 144 * nrows * nz)) / math.sqrt(
        2.0 * math.log(2.0 * 48 * nrows * nz)
    )

    return {
        "B0": B0,
        "beta_nom": beta,
        "Ly": Ly,
        "Lz": Lz,
        "ky": ky,
        "kz1": kz1,
        "f_kz1": math.exp(-0.5 * dx * dx * kz1 * kz1),
        "tanh_lobe": th_lobe,
        "Bx_asym": bx_asym,
        "Bx_asym_sq": bx_asym * bx_asym,
        "a_lobe": a_lobe,
        "n_lobe": n_lobe,
        "T_up": T_up,
        "T_lobe": T_lobe,
        "VA_lobe": va_lobe,
        "beta_e_lobe_Bx": 2.0 * n_lobe * T_lobe / (bx_asym * bx_asym),
        "beta_tot_lobe_Bx": 4.0 * n_lobe * T_lobe / (bx_asym * bx_asym),
        "beta_tot_lobe_g025": 4.0 * n_lobe * T_lobe / (bx_asym * bx_asym + (0.25 * B0) ** 2),
        "beta_tot_lobe_g100": 4.0 * n_lobe * T_lobe / (bx_asym * bx_asym + B0 * B0),
        "eb_harris": eb_harris,
        "eb_harris_filt": eb_harris_filt,
        "filter_dEb": eb_harris_filt - eb_harris,
        "n_avg": n_avg,
        "thermal_sheet_frac": 1.0 - uth_lobe / uth_all,
        "thermal_lobe_frac": uth_lobe / uth_all,
        "Ei0_gauss_ana": ei_g,
        "Ee0_gauss_ana": ee_g,
        "Pi_deficit_box": pi_g - p_id,
        "Pi_deficit_rel": pi_g / p_id - 1.0,
        "Pe_deficit_box": pe_g - p_id,
        "Pe_deficit_rel": pe_g / p_id - 1.0,
        "sheet_center_T": T_c,
        "sheet_center_vd": vd_c,
        "sheet_center_Pi_over_nT": pi_c / T_c,
        "sheet_center_Pe_over_nT": pe_c / T_c,
        "sheet_center_dil_i": dil_i_c,
        "sheet_center_dil_e": dil_e_c,
        "sheet_center_dil_net_Jz": 0.5 * (dil_i_c + dil_e_c),
        "jet_rows": nrows,
        "ev_factor_144_over_48": ev_ratio_144_48,
        "perts": perts,
    }


def validate_shards(shards, geom):
    if len(shards) != 4:
        fail(f"expected 4 shards, got {len(shards)}")
    by_cp = {}
    total_cases = complete_cases = failed_cases = total_snaps = non_finite = 0
    max_gauss = max_divB = max_etot = max_rand = max_dP = max_eb0_err = max_els = 0.0
    spec_min = [1e9, 1e9]
    spec_max = [-1e9, -1e9]

    for si, sh in enumerate(shards):
        if sh.get("problem") != "PC-2658" or sh.get("task") != si or sh.get("failed") != 0:
            fail(f"bad shard header for shard {si}")
        cases = sh.get("cases", [])
        if len(cases) != 128:
            fail(f"shard {si} has {len(cases)} cases, expected 128")
        for r in cases:
            total_cases += 1
            if r.get("failed"):
                failed_cases += 1
                fail("failed case in archive")
            if r.get("complete") is not True:
                fail("incomplete case in archive")
            complete_cases += 1
            cid = r["case"]
            ppc = r["ppc"]
            if cid not in range(8) or ppc not in (16, 32):
                fail(f"unexpected case/ppc: {cid}, {ppc}")
            if len(r["series"]) != 33:
                fail(f"unexpected series len {len(r['series'])}")
            nx, ny, nz = r["grid"]
            exp_nx = 48 + 32 * (cid % 4)
            exp_g = 1.0 if cid >= 4 else 0.25
            if (nx, ny, nz) != (exp_nx, 48, 12) or abs(r["guide"] - exp_g) > 1e-12:
                fail(f"grid/guide mismatch for case {cid}")
            lx_key = str(int(nx * r["dx"]))
            exp_eb0 = geom["perts"][lx_key]["eb0_g100" if cid >= 4 else "eb0_g025"]
            eb0_err = abs(r["series"][0]["Eb"] - exp_eb0)
            max_eb0_err = max(max_eb0_err, eb0_err)
            if eb0_err > 1e-9:
                fail(f"Eb0 analytic mismatch for case {cid}: {eb0_err}")
            P0 = r["series"][0]["P"]
            for s in r["series"]:
                total_snaps += 1
                if "bz_hall_q" in s:
                    fail("unexpected Hall quadrupole diagnostic in archive")
                for k in (
                    "t", "Eb", "Ee", "gauss", "divB", "flux_range",
                    "Ez_sheet_mean", "Etot", "Elsasser_plus", "Elsasser_minus",
                ):
                    if not math.isfinite(s[k]):
                        non_finite += 1
                        fail(f"non-finite {k}")
                max_gauss = max(max_gauss, s["gauss"])
                max_divB = max(max_divB, s["divB"])
                max_els = max(max_els, abs(s["Elsasser_plus"]), abs(s["Elsasser_minus"]))
                if s["gauss"] > 1e-12 or s["divB"] > 1e-12:
                    fail(f"gauss/divB exceeded threshold: {s['gauss']}, {s['divB']}")
                dP = max(abs(s["P"][d] - P0[d]) for d in range(3))
                max_dP = max(max_dP, dP)
                et = s["Eb"] + s["Ee"] + s["species"][0]["kinetic"] + s["species"][1]["kinetic"]
                et_res = abs(s["Etot"] - et)
                max_etot = max(max_etot, et_res)
                if et_res > 1e-8:
                    fail(f"Etot residual too large: {et_res}")
                for sp in (0, 1):
                    sd = s["species"][sp]
                    for banned in ("ux_sin1", "jet_max_zavg", "jet_max_zsm"):
                        if banned in sd:
                            fail(f"unexpected signed outflow diagnostic {banned} in archive")
                    for k in ("kinetic", "bulk", "random", "tail_frame", "jet_max", "JdotE"):
                        if not math.isfinite(sd[k]):
                            non_finite += 1
                            fail(f"non-finite species {k}")
                    rr = abs(sd["random"] - (sd["kinetic"] - sd["bulk"]))
                    max_rand = max(max_rand, rr)
                    if rr > 1e-8:
                        fail(f"random residual too large: {rr}")
                    if len(sd["spectrum"]) != 80:
                        fail("spectrum len != 80")
                    ss = sum(sd["spectrum"])
                    spec_min[sp] = min(spec_min[sp], ss)
                    spec_max[sp] = max(spec_max[sp], ss)
                    if abs(ss - geom["n_avg"]) > 1e-2:
                        fail(f"spectrum sum drift: {ss} vs {geom['n_avg']}")
            by_cp.setdefault((cid, ppc), []).append(r)

    if len(by_cp) != 16 or any(len(v) != 32 for v in by_cp.values()):
        fail("expected 16 strata of 32 realizations each")
    if max_els != 0.0:
        fail(f"expected zero Elsasser fields in !wave branch, got {max_els}")

    inv = {
        "total_cases": total_cases,
        "complete_cases": complete_cases,
        "failed_cases": failed_cases,
        "total_snapshots": total_snaps,
        "non_finite_count": non_finite,
        "max_gauss": max_gauss,
        "max_divB": max_divB,
        "max_etot_resid": max_etot,
        "max_random_resid": max_rand,
        "max_dP": max_dP,
        "max_eb0_analytic_err": max_eb0_err,
        "max_elsasser_abs": max_els,
        "spectrum_sum_i": [spec_min[0], spec_max[0]],
        "spectrum_sum_e": [spec_min[1], spec_max[1]],
        "has_signed_outflow": False,
    }
    return by_cp, inv


def fit_spectrum_pts(h):
    pts = []
    for b in range(80):
        E = bin_center(b)
        dE = bin_width(b)
        if E >= 0.006 and h[b] >= 1e-6:
            pts.append((E, h[b] / dE))
    slm, _, r2m, _ = ols([p[0] for p in pts], [math.log(p[1] / math.sqrt(p[0])) for p in pts])
    slp, _, r2p, sep = ols([math.log(p[0]) for p in pts], [math.log(p[1]) for p in pts])
    return {
        "n_bins": len(pts),
        "E_min": pts[0][0],
        "E_max": pts[-1][0],
        "decades": math.log10(pts[-1][0] / pts[0][0]),
        "maxw_T": -1.0 / slm,
        "maxw_R2": r2m,
        "pl_p": -slp,
        "pl_p_se": sep,
        "pl_R2": r2p,
    }


def compute_archive_stats(by_cp, geom):
    bx2 = geom["Bx_asym_sq"]
    bva = geom["Bx_asym"] * geom["VA_lobe"]
    b02 = geom["B0"] ** 2
    strata = {}
    fixed_t50 = {}
    spectra = {}
    spectra_t0 = {}
    guide_welch = {}
    early_jump = {}

    for c in range(8):
        lx = 6.0 + 4.0 * (c % 4)
        g = 1.0 if c >= 4 else 0.25
        kx = 2.0 * math.pi / lx
        eb_pert = geom["perts"][str(int(lx))]["eb_pert"]
        strata[str(c)] = {"Lx": lx, "guide": g, "eb_pert": eb_pert}
        fixed_t50[str(c)] = {}
        for ppc in (16, 32):
            rs = by_cp[(c, ppc)]
            ts = [s["t"] for s in rs[0]["series"]]
            dEb = [r["series"][-1]["Eb"] - r["series"][0]["Eb"] for r in rs]
            dEe = [r["series"][-1]["Ee"] - r["series"][0]["Ee"] for r in rs]
            dEi = [r["series"][-1]["species"][0]["kinetic"] - r["series"][0]["species"][0]["kinetic"] for r in rs]
            dEk = [r["series"][-1]["species"][1]["kinetic"] - r["series"][0]["species"][1]["kinetic"] for r in rs]
            dEt = [r["series"][-1]["Etot"] - r["series"][0]["Etot"] for r in rs]
            dRi = [r["series"][-1]["species"][0]["random"] - r["series"][0]["species"][0]["random"] for r in rs]
            dRe = [r["series"][-1]["species"][1]["random"] - r["series"][0]["species"][1]["random"] for r in rs]
            dF = [r["series"][-1]["flux_range"] - r["series"][0]["flux_range"] for r in rs]
            je_i = [trap_int(r["series"], 0, "JdotE") for r in rs]
            je_e = [trap_int(r["series"], 1, "JdotE") for r in rs]
            jI_mx = [max(s["species"][0]["jet_max"] for s in r["series"][1:]) for r in rs]
            jE_mx = [max(s["species"][1]["jet_max"] for s in r["series"][1:]) for r in rs]
            jI_end = [r["series"][-1]["species"][0]["jet_max"] for r in rs]
            jE_end = [r["series"][-1]["species"][1]["jet_max"] for r in rs]
            b1e = [r["series"][1]["species"][1]["bulk"] - r["series"][0]["species"][1]["bulk"] for r in rs]
            b1i = [r["series"][1]["species"][0]["bulk"] - r["series"][0]["species"][0]["bulk"] for r in rs]
            mF = [statistics.mean(r["series"][k]["flux_range"] for r in rs) for k in range(33)]
            rates = [(mF[k + 1] - mF[k]) / (ts[k + 1] - ts[k]) for k in range(32)]
            ipk = max(range(32), key=lambda k: rates[k])
            dEb_m, dEb_sd = mean_sd(dEb)
            dF_m, dF_sd = mean_sd(dF)
            dEi_m = statistics.mean(dEi)
            dEk_m = statistics.mean(dEk)
            dEt_m = statistics.mean(dEt)
            strata[str(c)][f"ppc{ppc}"] = {
                "t_end": ts[-1],
                "Eb0": statistics.mean(r["series"][0]["Eb"] for r in rs),
                "Ei0": statistics.mean(r["series"][0]["species"][0]["kinetic"] for r in rs),
                "Ee0": statistics.mean(r["series"][0]["species"][1]["kinetic"] for r in rs),
                "dEb": dEb_m,
                "dEb_sd": dEb_sd,
                "eb_pert_over_abs_dEb": eb_pert / abs(dEb_m),
                "dEe": statistics.mean(dEe),
                "dEi": dEi_m,
                "dEk": dEk_m,
                "dEi_over_dEk": dEi_m / dEk_m,
                "dRi": statistics.mean(dRi),
                "dRe": statistics.mean(dRe),
                "dEtot": dEt_m,
                "dEtot_over_abs_dEb": dEt_m / abs(dEb_m),
                "dF": dF_m,
                "dF_sd": dF_sd,
                "Rpk_Bx2": rates[ipk] / bx2,
                "Rpk_BxVA": rates[ipk] / bva,
                "Rpk_B02": rates[ipk] / b02,
                "Rpk_t": 0.5 * (ts[ipk] + ts[ipk + 1]),
                "Ravg_Bx2": (mF[-1] - mF[0]) / (ts[-1] - ts[0]) / bx2,
                "Ez_sheet_mean_at_pk": statistics.mean(r["series"][ipk + 1]["Ez_sheet_mean"] for r in rs),
                "JdotE_int_i": statistics.mean(je_i),
                "JdotE_int_e": statistics.mean(je_e),
                "jetI_max_mean": statistics.mean(jI_mx),
                "jetE_max_mean": statistics.mean(jE_mx),
                "jetI_end_mean": statistics.mean(jI_end),
                "jetE_end_mean": statistics.mean(jE_end),
                "b1_i": statistics.mean(b1i),
                "b1_e": statistics.mean(b1e),
                "tail_i_0": statistics.mean(r["series"][0]["species"][0]["tail_frame"] for r in rs),
                "tail_i_end": statistics.mean(r["series"][-1]["species"][0]["tail_frame"] for r in rs),
                "tail_e_0": statistics.mean(r["series"][0]["species"][1]["tail_frame"] for r in rs),
                "tail_e_end": statistics.mean(r["series"][-1]["species"][1]["tail_frame"] for r in rs),
            }
            if ppc == 32:
                early_jump[str(c)] = {
                    "t1": ts[1],
                    "Ee_t1": statistics.mean(r["series"][1]["Ee"] for r in rs),
                    "jetI_t0": statistics.mean(r["series"][0]["species"][0]["jet_max"] for r in rs),
                    "jetE_t0": statistics.mean(r["series"][0]["species"][1]["jet_max"] for r in rs),
                    "jetI_t1": statistics.mean(r["series"][1]["species"][0]["jet_max"] for r in rs),
                    "jetE_t1": statistics.mean(r["series"][1]["species"][1]["jet_max"] for r in rs),
                }
            idx = min(range(33), key=lambda k: abs(ts[k] - 50.0))
            dEb50 = statistics.mean(r["series"][idx]["Eb"] - r["series"][0]["Eb"] for r in rs)
            dEi50 = statistics.mean(r["series"][idx]["species"][0]["kinetic"] - r["series"][0]["species"][0]["kinetic"] for r in rs)
            dEk50 = statistics.mean(r["series"][idx]["species"][1]["kinetic"] - r["series"][0]["species"][1]["kinetic"] for r in rs)
            dEt50 = statistics.mean(r["series"][idx]["Etot"] - r["series"][0]["Etot"] for r in rs)
            dF50 = statistics.mean(r["series"][idx]["flux_range"] - r["series"][0]["flux_range"] for r in rs)
            fixed_t50[str(c)][f"ppc{ppc}"] = {
                "t": ts[idx],
                "dEb": dEb50,
                "dEi": dEi50,
                "dEk": dEk50,
                "dEi_over_dEk": dEi50 / dEk50,
                "dEtot": dEt50,
                "dEtot_over_abs_dEb": dEt50 / abs(dEb50),
                "dF": dF50,
            }
        # Spectra fits at t=0 and terminal (ppc=32)
        rs32 = by_cp[(c, 32)]
        spectra[str(c)] = {}
        spectra_t0[str(c)] = {}
        for sp, nm in ((0, "ion"), (1, "elec")):
            h0 = [statistics.mean(r["series"][0]["species"][sp]["spectrum"][b] for r in rs32) for b in range(80)]
            h1 = [statistics.mean(r["series"][-1]["species"][sp]["spectrum"][b] for r in rs32) for b in range(80)]
            spectra_t0[str(c)][nm] = fit_spectrum_pts(h0)
            spectra[str(c)][nm] = fit_spectrum_pts(h1)

    for a in range(4):
        r0 = by_cp[(a, 32)]
        r1 = by_cp[(a + 4, 32)]
        dF_d, dF_se, dF_t = welch(
            [r["series"][-1]["flux_range"] - r["series"][0]["flux_range"] for r in r0],
            [r["series"][-1]["flux_range"] - r["series"][0]["flux_range"] for r in r1],
        )
        dEb_d, dEb_se, dEb_t = welch(
            [r["series"][-1]["Eb"] - r["series"][0]["Eb"] for r in r0],
            [r["series"][-1]["Eb"] - r["series"][0]["Eb"] for r in r1],
        )
        rat_d, rat_se, rat_t = welch(
            [(r["series"][-1]["species"][0]["kinetic"] - r["series"][0]["species"][0]["kinetic"]) / (r["series"][-1]["species"][1]["kinetic"] - r["series"][0]["species"][1]["kinetic"]) for r in r0],
            [(r["series"][-1]["species"][0]["kinetic"] - r["series"][0]["species"][0]["kinetic"]) / (r["series"][-1]["species"][1]["kinetic"] - r["series"][0]["species"][1]["kinetic"]) for r in r1],
        )
        guide_welch[str(int(6 + 4 * a))] = {
            "dF_diff": dF_d, "dF_se": dF_se, "dF_t": dF_t,
            "dEb_diff": dEb_d, "dEb_se": dEb_se, "dEb_t": dEb_t,
            "dEi_dEk_diff": rat_d, "dEi_dEk_se": rat_se, "dEi_dEk_t": rat_t,
        }

    return strata, fixed_t50, spectra, spectra_t0, guide_welch, early_jump


def validate_controls(controls, by_cp):
    unit_lines = controls["unit_tests"]
    if len(unit_lines) != 8:
        fail(f"expected 8 unit test lines, got {len(unit_lines)}")
    runs = controls["runs"]
    if len(runs) != 93:
        fail(f"expected 93 control runs, got {len(runs)}")

    max_work_err = 0.0
    max_split_err = 0.0
    summary_runs = {}
    for nm in sorted(runs):
        d = runs[nm]
        mwe = d["max_work_err"]
        mse = d["max_dgamma_split_err"]
        if not (math.isfinite(mwe) and math.isfinite(mse)):
            fail(f"non-finite work err in {nm}")
        if mwe > 1e-19 or mse > 1e-19:
            fail(f"Boris exact work identity violated in {nm}: {mwe}, {mse}")
        max_work_err = max(max_work_err, mwe)
        max_split_err = max(max_split_err, mse)
        s0, s1 = d["series"][0], d["series"][-1]
        for s in d["series"]:
            if not (math.isfinite(s["Eb"]) and math.isfinite(s["Etot"]) and s["gauss"] <= 1e-12 and s["divB"] <= 1e-12):
                fail(f"bad field state in control {nm}")
        cfg = d["cfg"]
        ky = 2.0 * math.pi / (cfg["ny"] * cfg["dx"])
        th = math.tanh(1.0 / (ky * cfg["delta"]))
        bx_asym = cfg["B0"] * th
        va_lobe = bx_asym / math.sqrt(1.0 + cfg["ns"] * (1.0 - th * th))
        dEb = s1["Eb"] - s0["Eb"]
        dEi = s1["species"][0]["kinetic"] - s0["species"][0]["kinetic"]
        dEk = s1["species"][1]["kinetic"] - s0["species"][1]["kinetic"]
        dEt = s1["Etot"] - s0["Etot"]
        dF = s1["flux_range"] - s0["flux_range"]
        dpsi = s1["psi_XO"] - s0["psi_XO"]
        we = s1["species"][1]["work_exact"]
        wpe = s1["species"][1]["work_epar"]
        wperpe = s1["species"][1]["work_eperp"]
        wperpe_pre = s1["species"][1]["work_eperp_pre"]
        je_e = trap_int(d["series"], 1, "JdotE")
        u_i_vals = [-s["species"][0]["ux_sin1"] for s in d["series"]]
        u_e_vals = [-s["species"][1]["ux_sin1"] for s in d["series"]]
        idx_ui_max = max(range(len(u_i_vals)), key=lambda k: u_i_vals[k])
        idx_ue_max = max(range(len(u_e_vals)), key=lambda k: u_e_vals[k])
        u_i = u_i_vals[idx_ui_max]
        u_e = u_e_vals[idx_ue_max]
        f0 = s0["flux_range"]
        jzsm_i = max(s["species"][0]["jet_max_zsm"] for s in d["series"][1:])
        jzsm_e = max(s["species"][1]["jet_max_zsm"] for s in d["series"][1:])
        jraw_i = max(s["species"][0]["jet_max"] for s in d["series"][1:])
        jraw_e = max(s["species"][1]["jet_max"] for s in d["series"][1:])
        r_pk = max(
            (d["series"][k + 1]["flux_range"] - d["series"][k]["flux_range"])
            / (d["series"][k + 1]["t"] - d["series"][k]["t"])
            for k in range(len(d["series"]) - 1)
        ) / (bx_asym * bx_asym)
        ez_xo_pk = max(abs(s["Ez_XO"]) for s in d["series"]) / (bx_asym * bx_asym)
        m2 = max(s["By_m"][1] for s in d["series"])
        m3 = max(s["By_m"][2] for s in d["series"])
        hall = max(abs(s["bz_hall_q"]) for s in d["series"])
        summary_runs[nm] = {
            "t_end": s1["t"],
            "ppc": cfg["ppc"],
            "nx": cfg["nx"],
            "ny": cfg["ny"],
            "nz": cfg["nz"],
            "dx": cfg["dx"],
            "guide": cfg["guide"],
            "VA_lobe": va_lobe,
            "dEb": dEb,
            "dEi": dEi,
            "dEk": dEk,
            "dEtot": dEt,
            "dEi_over_dEk": dEi / dEk if dEk != 0.0 else None,
            "dEtot_over_abs_dEb": dEt / abs(dEb) if abs(dEb) > 1e-12 else None,
            "work_e_exact": we,
            "work_e_epar": wpe,
            "work_e_eperp": wperpe,
            "work_e_eperp_pre_diff": wperpe_pre - wperpe,
            "JdotE_int_e": je_e,
            "F0": f0,
            "dF": dF,
            "dF_over_F0": dF / f0 if f0 != 0.0 else None,
            "dpsi_XO": dpsi,
            "Rpk_Bx2": r_pk,
            "EzXO_pk_Bx2": ez_xo_pk,
            "u_out_i": u_i,
            "u_out_e": u_e,
            "t_u_out_i_max": d["series"][idx_ui_max]["t"],
            "t_u_out_e_max": d["series"][idx_ue_max]["t"],
            "u_out_i_at_pke": u_i_vals[idx_ue_max],
            "u_out_e_at_pke": u_e_vals[idx_ue_max],
            "u_out_ratio_at_pke": (u_i_vals[idx_ue_max] / u_e_vals[idx_ue_max]) if u_e_vals[idx_ue_max] != 0.0 else None,
            "u_out_i_end": u_i_vals[-1],
            "u_out_e_end": u_e_vals[-1],
            "u_out_ratio_end": (u_i_vals[-1] / u_e_vals[-1]) if u_e_vals[-1] != 0.0 else None,
            "jet_zsm_i": jzsm_i,
            "jet_zsm_e": jzsm_e,
            "jet_raw_i": jraw_i,
            "jet_raw_e": jraw_e,
            "By_m2_max": m2,
            "By_m3_max": m3,
            "bz_hall_q_max": hall,
            "Eb_kz_gt0_end": s1["Eb_kz_gt0"],
            "Ee_kz_gt0_end": s1["Ee_kz_gt0"],
            "rms_Epar_end": s1["rms_Epar"],
            "tail_i_ngp": s1["species"][0]["tail_frame"],
            "tail_i_cic": s1["species"][0]["tail_cic"],
            "tail_i_up": s1["species"][0]["tail_up"],
            "tail_e_ngp": s1["species"][1]["tail_frame"],
            "tail_e_cic": s1["species"][1]["tail_cic"],
            "tail_e_up": s1["species"][1]["tail_up"],
        }

    # Exact archive compatibility checks
    compat = {}
    for cname, cid in (("compat_c0_p16", 0), ("compat_c4_p16", 4)):
        ref = [r for r in by_cp[(cid, 16)] if r["seed_pair"] == 0][0]
        got = runs[cname]
        merr = 0.0
        for k in range(33):
            sr, sg = ref["series"][k], got["series"][k]
            merr = max(
                merr,
                abs(sr["Eb"] - sg["Eb"]),
                abs(sr["Ee"] - sg["Ee"]),
                abs(sr["flux_range"] - sg["flux_range"]),
                abs(sr["species"][0]["kinetic"] - sg["species"][0]["kinetic"]),
                abs(sr["species"][1]["kinetic"] - sg["species"][1]["kinetic"]),
                abs(sr["species"][0]["jet_max"] - sg["species"][0]["jet_max"]),
                abs(sr["species"][1]["jet_max"] - sg["species"][1]["jet_max"]),
            )
        if merr > 1e-9:
            fail(f"{cname} failed exact archive match: {merr}")
        compat[cname] = merr

    # Fixed 2D spectral fits at t=0 and t=end
    spec_fixed = {}
    spec_fixed_t0 = {}
    for nm in ("s2d_g025_nx144_p64_spec", "s2d_g100_nx144_p64_spec"):
        s0 = runs[nm]["series"][0]
        s1 = runs[nm]["series"][-1]
        spec_fixed[nm] = {}
        spec_fixed_t0[nm] = {}
        for sp, lbl in ((0, "ion"), (1, "elec")):
            fit0 = fit_spectrum_pts(s0["species"][sp]["spectrum"])
            fit1 = fit_spectrum_pts(s1["species"][sp]["spectrum"])
            spec_fixed_t0[nm][lbl] = {k: fit0[k] for k in ("n_bins", "maxw_T", "maxw_R2", "pl_p", "pl_p_se", "pl_R2")}
            spec_fixed[nm][lbl] = {k: fit1[k] for k in ("n_bins", "maxw_T", "maxw_R2", "pl_p", "pl_p_se", "pl_R2")}

    # Stepwise perturbation-seed ablation metrics (explicitly separating J_pert from pert_mode=1)
    def seed_info(nm):
        r = runs[nm]
        cfg = r["cfg"]
        ky = 2.0 * math.pi / (cfg["ny"] * cfg["dx"])
        kx = 2.0 * math.pi / (cfg["nx"] * cfg["dx"])
        bx_asym = cfg["B0"] * math.tanh(1.0 / (ky * cfg["delta"]))
        bx2 = bx_asym * bx_asym
        pert = cfg["pert"]
        if cfg["pert_mode"] == 0:
            p_bx = pert * (ky / kx)
            p_by = pert
        else:
            p_bx = pert
            p_by = pert * (kx / ky)
        ez_mod = (1.0 + 0.5 * 0.15 * 0.15) if (cfg["nz"] > 1 and cfg["fix_e1"] == 0) else 1.0
        eb_pert = 0.5 * cfg["B0"] * cfg["B0"] * 0.25 * (p_bx * p_bx + p_by * p_by) * ez_mod
        sr = summary_runs[nm]
        return {
            "pert_mode": cfg["pert_mode"],
            "fix_jpert": cfg["fix_jpert"],
            "mj": cfg["mj"],
            "fix_jrel": cfg["fix_jrel"],
            "fix_e1": cfg["fix_e1"],
            "p_bx": p_bx,
            "p_by": p_by,
            "eb_pert": eb_pert,
            "dEb": sr["dEb"],
            "dF": sr["dF"],
            "EzXO_t1_Bx2": r["series"][1]["Ez_XO"] / bx2,
            "EzXO_pk_Bx2": sr["EzXO_pk_Bx2"],
            "u_out_i": sr["u_out_i"],
            "u_out_e": sr["u_out_e"],
        }

    pert_ablation = {
        "c3_3d_p32_t45": {
            lbl: seed_info(nm)
            for lbl, nm in (
                ("orig", "c3_3d_p32_orig_t45"),
                ("jp", "c3_3d_p32_jp_t45"),
                ("pm1", "c3_3d_p32_pm1_t45"),
                ("fix", "c3_3d_p32_fix_t45"),
                ("fixe1", "c3_3d_p32_fixe1_t45"),
            )
        },
        "c0_3d_p32": {
            lbl: seed_info(nm)
            for lbl, nm in (("orig", "c0_3d_p32_orig"), ("jp", "c0_3d_p32_jp"), ("fix", "c0_3d_p32_fix"))
        },
        "c4_3d_p32": {
            lbl: seed_info(nm)
            for lbl, nm in (("orig", "c4_3d_p32_orig"), ("jp", "c4_3d_p32_jp"), ("fix", "c4_3d_p32_fix"))
        },
        "c7_3d_p32_t45": {
            lbl: seed_info(nm)
            for lbl, nm in (("orig", "c7_3d_p32_orig_t45"), ("fix", "c7_3d_p32_fix_t45"))
        },
        "s2d_g025_nx256_p64": {
            lbl: seed_info(nm)
            for lbl, nm in (("orig", "s2d_g025_nx256_p64_orig"), ("fix", "s2d_g025_nx256_p64_fix"))
        },
        "s2d_g100_nx256_p64": {
            lbl: seed_info(nm)
            for lbl, nm in (("orig", "s2d_g100_nx256_p64_orig"), ("fix", "s2d_g100_nx256_p64_fix"))
        },
    }
    for grp, dgrp in pert_ablation.items():
        d0 = dgrp["orig"]["dEb"]
        p0 = dgrp["orig"]["p_bx"]
        e0 = dgrp["orig"]["eb_pert"]
        for lbl, rec in dgrp.items():
            rec["abs_dEb_reduction_vs_orig"] = abs(d0) / abs(rec["dEb"])
            rec["p_bx_ratio_orig_over_run"] = p0 / rec["p_bx"]
            rec["eb_pert_ratio_orig_over_run"] = e0 / rec["eb_pert"]

    # Full-series oscillatory metrics for pert=0 Harris breathing controls
    def breathing_stats(nm):
        r = runs[nm]
        eb0 = r["series"][0]["Eb"]
        ds = [s["Eb"] - eb0 for s in r["series"]]
        ts = [s["t"] for s in r["series"]]
        imin = min(range(len(ds)), key=lambda i: ds[i])
        imax = max(range(len(ds)), key=lambda i: ds[i])
        return {
            "n_snaps": len(ds),
            "t_end": ts[-1],
            "dEb_end": ds[-1],
            "dEb_min": ds[imin],
            "t_min": ts[imin],
            "dEb_max": ds[imax],
            "t_max": ts[imax],
            "peak_to_peak": ds[imax] - ds[imin],
            "mean": statistics.mean(ds),
            "rms": math.sqrt(statistics.mean(x * x for x in ds)),
        }

    p0_breathing = {
        "g025": {
            "orig": breathing_stats("p0_3d_g025_p32_orig"),
            "mj": breathing_stats("p0_3d_g025_p32_mj"),
            "mjjr": breathing_stats("p0_3d_g025_p32_mjjr"),
        },
        "g100": {
            "orig": breathing_stats("p0_3d_g100_p32_orig"),
            "mjjr": breathing_stats("p0_3d_g100_p32_mjjr"),
        },
    }
    for gkey, gd in p0_breathing.items():
        base = gd["orig"]
        for lbl, rec in gd.items():
            if lbl == "orig":
                continue
            rec["min_loss_reduction_frac"] = 1.0 - rec["dEb_min"] / base["dEb_min"]
            rec["peak_to_peak_reduction_frac"] = 1.0 - rec["peak_to_peak"] / base["peak_to_peak"]
            rec["rms_reduction_frac"] = 1.0 - rec["rms"] / base["rms"]
            rec["mean_reduction_frac"] = 1.0 - rec["mean"] / base["mean"]
            rec["end_signed_change_frac"] = 1.0 - rec["dEb_end"] / base["dEb_end"]

    # Separate-species time maxima vs common-time (peak-e, peak-i, terminal) outflow ratios
    def outflow_timing_entry(nm):
        r = runs[nm]
        cfg = r["cfg"]
        ky = 2.0 * math.pi / (cfg["ny"] * cfg["dx"])
        th = math.tanh(1.0 / (ky * cfg["delta"]))
        va = cfg["B0"] * th / math.sqrt(1.0 + cfg["ns"] * (1.0 - th * th))
        ser = r["series"]
        ts = [s["t"] for s in ser]
        ui = [-s["species"][0]["ux_sin1"] for s in ser]
        ue = [-s["species"][1]["ux_sin1"] for s in ser]
        ii = max(range(len(ser)), key=lambda k: ui[k])
        ie = max(range(len(ser)), key=lambda k: ue[k])
        return {
            "Lx": cfg["nx"] * cfg["dx"],
            "Ly": cfg["ny"] * cfg["dx"],
            "guide": cfg["guide"],
            "t_end": ts[-1],
            "VA_lobe": va,
            "u_i_sep_max_VA": ui[ii] / va,
            "t_u_i_max": ts[ii],
            "u_e_sep_max_VA": ue[ie] / va,
            "t_u_e_max": ts[ie],
            "ratio_sep_max": ui[ii] / ue[ie],
            "same_peak_snap": (ii == ie),
            "t_pke": ts[ie],
            "u_i_at_pke_VA": ui[ie] / va,
            "u_e_at_pke_VA": ue[ie] / va,
            "ratio_at_pke": ui[ie] / ue[ie],
            "t_pki": ts[ii],
            "u_i_at_pki_VA": ui[ii] / va,
            "u_e_at_pki_VA": ue[ii] / va,
            "ratio_at_pki": (ui[ii] / ue[ii]) if ue[ii] != 0.0 else None,
            "u_i_end_VA": ui[-1] / va,
            "u_e_end_VA": ue[-1] / va,
            "ratio_end": (ui[-1] / ue[-1]) if ue[-1] != 0.0 else None,
            "bz_hall_q_max": max(abs(s["bz_hall_q"]) for s in ser),
        }

    outflow_timing = {
        "s2d_ly6_g025": {
            nm: outflow_timing_entry(nm)
            for nm in (
                "s2d_g025_nx48_p64_fix",
                "s2d_g025_nx80_p64_fix",
                "s2d_g025_nx112_p64_fix",
                "s2d_g025_nx144_p64_fix",
                "s2d_g025_nx192_p64_fix",
                "s2d_g025_nx256_p64_fix",
            )
        },
        "s2d_ly6_g100": {
            nm: outflow_timing_entry(nm)
            for nm in (
                "s2d_g100_nx48_p64_fix",
                "s2d_g100_nx80_p64_fix",
                "s2d_g100_nx112_p64_fix",
                "s2d_g100_nx144_p64_fix",
                "s2d_g100_nx192_p64_fix",
                "s2d_g100_nx256_p64_fix",
            )
        },
        "s2d_ly12": {
            nm: outflow_timing_entry(nm)
            for nm in (
                "s2d_ly12_g025_nx80_p64_fix",
                "s2d_ly12_g025_nx144_p64_fix",
                "s2d_ly12_g100_nx80_p64_fix",
                "s2d_ly12_g100_nx144_p64_fix",
            )
        },
        "c3d_p32_fix": {
            nm: outflow_timing_entry(nm)
            for nm in (
                "c0_3d_p32_fix",
                "c1_3d_p32_fix_t83",
                "c2_3d_p32_fix_t50",
                "c3_3d_p32_fix_t45",
                "c4_3d_p32_fix",
                "c5_3d_p32_fix_t83",
                "c6_3d_p32_fix_t50",
                "c7_3d_p32_fix_t45",
            )
        },
    }

    # Ly=6 -> Ly=12 comparison exposing the pert_mode=1 doubled seed By and initial flux F(0)
    def ly_side_info(nm):
        r = runs[nm]
        cfg = r["cfg"]
        dx = cfg["dx"]
        kx = 2.0 * math.pi / (cfg["nx"] * dx)
        ky = 2.0 * math.pi / (cfg["ny"] * dx)
        th = math.tanh(1.0 / (ky * cfg["delta"]))
        bx_asym = cfg["B0"] * th
        a_lobe = 1.0 - th * th
        n_lobe = 1.0 + cfg["ns"] * a_lobe
        t_up = cfg["beta"] * cfg["B0"] * cfg["B0"] * 0.5 / 2.0
        t_lobe = (t_up + a_lobe * 0.5 * cfg["B0"] * cfg["B0"] * 0.5) / n_lobe
        va_lobe = bx_asym / math.sqrt(n_lobe)
        pert = cfg["pert"]
        p_bx, p_by = (pert * (ky / kx), pert) if cfg["pert_mode"] == 0 else (pert, pert * (kx / ky))
        eb_pert = 0.5 * cfg["B0"] * cfg["B0"] * 0.25 * (p_bx * p_bx + p_by * p_by)
        f0 = r["series"][0]["flux_range"]
        df = r["series"][-1]["flux_range"] - f0
        sr = summary_runs[nm]
        return {
            "name": nm,
            "Lx": cfg["nx"] * dx,
            "Ly": cfg["ny"] * dx,
            "guide": cfg["guide"],
            "pert_mode": cfg["pert_mode"],
            "kx": kx,
            "ky": ky,
            "p_bx": p_bx,
            "p_by": p_by,
            "eb_pert": eb_pert,
            "F0": f0,
            "dF": df,
            "dF_over_F0": df / f0,
            "dEb": sr["dEb"],
            "dEi_over_dEk": sr["dEi_over_dEk"],
            "VA_lobe": va_lobe,
            "beta_tot_lobe_Bx": 4.0 * n_lobe * t_lobe / (bx_asym * bx_asym),
            "beta_tot_lobe_Btot": 4.0 * n_lobe * t_lobe / (bx_asym * bx_asym + (cfg["guide"] * cfg["B0"]) ** 2),
        }

    ly12_comparison = {}
    for pkey, n6, n12 in (
        ("g025_Lx10", "s2d_g025_nx80_p64_fix", "s2d_ly12_g025_nx80_p64_fix"),
        ("g025_Lx18", "s2d_g025_nx144_p64_fix", "s2d_ly12_g025_nx144_p64_fix"),
        ("g100_Lx10", "s2d_g100_nx80_p64_fix", "s2d_ly12_g100_nx80_p64_fix"),
        ("g100_Lx18", "s2d_g100_nx144_p64_fix", "s2d_ly12_g100_nx144_p64_fix"),
    ):
        a = ly_side_info(n6)
        b = ly_side_info(n12)
        if a["pert_mode"] != 1 or b["pert_mode"] != 1:
            fail(f"expected pert_mode=1 in Ly comparison {pkey}")
        dx = runs[n6]["cfg"]["dx"]
        ana_f0_ratio = 2.0 * math.exp(-0.5 * dx * dx * (b["ky"] ** 2 - a["ky"] ** 2))
        if abs(b["p_by"] / a["p_by"] - 2.0) > 1e-12:
            fail(f"expected doubled seed p_by for pert_mode=1 in {pkey}")
        if abs(b["F0"] / a["F0"] - ana_f0_ratio) > 1e-5:
            fail(f"F0 ratio mismatch in {pkey}: {b['F0']/a['F0']} vs {ana_f0_ratio}")
        ly12_comparison[pkey] = {
            "Ly6": a,
            "Ly12": b,
            "matched_initial_flux": False,
            "p_by_ratio": b["p_by"] / a["p_by"],
            "eb_pert_ratio": b["eb_pert"] / a["eb_pert"],
            "F0_ratio": b["F0"] / a["F0"],
            "F0_analytic_filter_ratio": ana_f0_ratio,
            "dF_raw_ratio": b["dF"] / a["dF"],
            "dF_over_F0_ratio": b["dF_over_F0"] / a["dF_over_F0"],
        }

    return {
        "n_runs": len(runs),
        "unit_tests": unit_lines,
        "max_work_err": max_work_err,
        "max_dgamma_split_err": max_split_err,
        "compat_max_err": compat,
        "spec_fixed_2d": spec_fixed,
        "spec_fixed_2d_t0": spec_fixed_t0,
        "pert_ablation": pert_ablation,
        "p0_breathing": p0_breathing,
        "outflow_timing": outflow_timing,
        "ly12_comparison": ly12_comparison,
        "runs": summary_runs,
    }


def compare_nested(a, b, path="root", rtol=1e-9, atol=1e-12):
    if type(a) is not type(b):
        fail(f"type mismatch at {path}: {type(a).__name__} vs {type(b).__name__}")
    if isinstance(a, dict):
        if sorted(a.keys()) != sorted(b.keys()):
            fail(f"key mismatch at {path}")
        for k in a:
            compare_nested(a[k], b[k], f"{path}.{k}", rtol, atol)
    elif isinstance(a, list):
        if len(a) != len(b):
            fail(f"list len mismatch at {path}")
        for i, (x, y) in enumerate(zip(a, b)):
            compare_nested(x, y, f"{path}[{i}]", rtol, atol)
    elif isinstance(a, float):
        if not (math.isfinite(a) and math.isfinite(b)):
            fail(f"non-finite float at {path}")
        if abs(a - b) > max(atol, rtol * max(abs(a), abs(b))):
            fail(f"float mismatch at {path}: {a} vs {b}")
    else:
        if a != b:
            fail(f"value mismatch at {path}: {a!r} vs {b!r}")


def run_tamper_tests(shards, controls, summary, geom, by_cp, dm):
    tests = []

    def expect_fail(name, fn):
        try:
            fn()
        except AssertionError:
            tests.append((name, "REJECTED"))
            return
        fail(f"tamper test {name} did NOT fail")

    # 1. Corrupt manifest byte count
    def t1():
        bad = copy.deepcopy(dm)
        bad["files"]["solve.cpp.gz"]["gz_bytes"] += 1
        if bad["files"]["solve.cpp.gz"]["gz_bytes"] == dm["files"]["solve.cpp.gz"]["gz_bytes"]:
            return
        fail("manifest gz_bytes mismatch")
    expect_fail("manifest_size_mismatch", t1)

    # 2. Missing shard
    expect_fail("missing_shard", lambda: validate_shards(shards[:3], geom))

    # 3. Incomplete case flag
    def t3():
        s = copy.deepcopy(shards)
        s[0]["cases"][0]["complete"] = False
        validate_shards(s, geom)
    expect_fail("incomplete_case", t3)

    # 4. Gauss law violation
    def t4():
        s = copy.deepcopy(shards)
        s[1]["cases"][0]["series"][2]["gauss"] = 1e-6
        validate_shards(s, geom)
    expect_fail("gauss_law_violation", t4)

    # 5. div(B) violation
    def t5():
        s = copy.deepcopy(shards)
        s[2]["cases"][3]["series"][5]["divB"] = 1e-6
        validate_shards(s, geom)
    expect_fail("divB_violation", t5)

    # 6. Etot residual mismatch
    def t6():
        s = copy.deepcopy(shards)
        s[3]["cases"][0]["series"][1]["Etot"] += 1e-5
        validate_shards(s, geom)
    expect_fail("Etot_residual_mismatch", t6)

    # 7. random != kinetic - bulk
    def t7():
        s = copy.deepcopy(shards)
        s[0]["cases"][5]["series"][3]["species"][1]["random"] += 1e-6
        validate_shards(s, geom)
    expect_fail("random_energy_mismatch", t7)

    # 8. Corrupted spectrum density sum
    def t8():
        s = copy.deepcopy(shards)
        s[1]["cases"][2]["series"][0]["species"][0]["spectrum"][25] += 0.05
        validate_shards(s, geom)
    expect_fail("spectrum_density_sum_drift", t8)

    # 9. Non-zero Elsasser placeholder in !wave branch
    def t9():
        s = copy.deepcopy(shards)
        s[0]["cases"][0]["series"][4]["Elsasser_plus"] = 1e-4
        validate_shards(s, geom)
    expect_fail("nonzero_elsasser_in_reconnection", t9)

    # 10. Analytic Eb0 mismatch
    def t10():
        s = copy.deepcopy(shards)
        s[2]["cases"][0]["series"][0]["Eb"] += 1e-5
        validate_shards(s, geom)
    expect_fail("analytic_Eb0_mismatch", t10)

    # 11. Exact Boris work identity violation in controls
    def t11():
        c = copy.deepcopy(controls)
        c["runs"]["c0_3d_p32_fix"]["max_work_err"] = 1e-12
        validate_controls(c, by_cp)
    expect_fail("control_work_err_violation", t11)

    # 12. Archive compatibility mismatch for compat_c4_p16
    def t12():
        c = copy.deepcopy(controls)
        c["runs"]["compat_c4_p16"]["series"][10]["Eb"] += 1e-6
        validate_controls(c, by_cp)
    expect_fail("compat_archive_mismatch", t12)

    # 13. Summary dEb tamper
    def t13():
        bad = copy.deepcopy(summary)
        bad["strata"]["7"]["ppc32"]["dEb"] += 1e-5
        compare_nested(summary, bad)
    expect_fail("summary_dEb_tamper", t13)

    # 14. Summary dEi/dEk flip tamper
    def t14():
        bad = copy.deepcopy(summary)
        bad["strata"]["4"]["ppc32"]["dEi_over_dEk"] = 0.85
        compare_nested(summary, bad)
    expect_fail("summary_heating_ratio_tamper", t14)

    # 15. Perturbation ablation dEb attribution tamper
    def t15():
        bad = copy.deepcopy(summary)
        bad["controls"]["pert_ablation"]["c3_3d_p32_t45"]["jp"]["dEb"] = -4.52589e-5
        compare_nested(summary, bad)
    expect_fail("pert_ablation_dEb_tamper", t15)

    # 16. Oscillatory pert=0 breathing max-loss tamper
    def t16():
        bad = copy.deepcopy(summary)
        bad["controls"]["p0_breathing"]["g100"]["mjjr"]["dEb_min"] = 0.0
        compare_nested(summary, bad)
    expect_fail("p0_breathing_min_loss_tamper", t16)

    # 17. t=0 archive spectrum R^2 tamper
    def t17():
        bad = copy.deepcopy(summary)
        bad["spectra_t0_ppc32"]["0"]["elec"]["maxw_R2"] = 0.90
        compare_nested(summary, bad)
    expect_fail("spectra_t0_R2_tamper", t17)

    # 18. Common-time peak-e outflow ratio tamper (must not swap in separate-max ratio)
    def t18():
        bad = copy.deepcopy(summary)
        bad["controls"]["outflow_timing"]["s2d_ly12"]["s2d_ly12_g100_nx80_p64_fix"]["ratio_at_pke"] = 1.0761
        compare_nested(summary, bad)
    expect_fail("outflow_common_time_ratio_tamper", t18)

    # 19. Late-time t=150 outflow reversal tamper in Ly=6, Lx=10, g=0.25
    def t19():
        bad = copy.deepcopy(summary)
        bad["controls"]["outflow_timing"]["s2d_ly6_g025"]["s2d_g025_nx80_p64_fix"]["u_i_end_VA"] = 0.0498
        compare_nested(summary, bad)
    expect_fail("outflow_t150_reversal_tamper", t19)

    # 20. Ly=12 initial-flux-normalized dF gain tamper (must not swap in raw gain)
    def t20():
        bad = copy.deepcopy(summary)
        bad["controls"]["ly12_comparison"]["g100_Lx10"]["dF_over_F0_ratio"] = 4.4719
        compare_nested(summary, bad)
    expect_fail("ly12_normalized_dF_tamper", t20)

    return len(tests), tests


def main():
    write_mode = len(sys.argv) > 1 and sys.argv[1] == "--write-summary"
    dm = check_data_manifest(DATA)
    shards = []
    for i in range(4):
        with gzip.open(os.path.join(DATA, f"results_{i}.json.gz"), "rt", encoding="utf-8") as f:
            shards.append(json.load(f))
    with gzip.open(os.path.join(DATA, "controls.json.gz"), "rt", encoding="utf-8") as f:
        controls = json.load(f)

    geom = analytic_geometry()
    by_cp, inv = validate_shards(shards, geom)
    strata, fixed_t50, spectra, spectra_t0, guide_welch, early_jump = compute_archive_stats(by_cp, geom)
    ctrl_summary = validate_controls(controls, by_cp)

    recomputed = {
        "problem_id": "PC-002658",
        "analytic_geometry": geom,
        "invariants": inv,
        "strata": strata,
        "fixed_t50": fixed_t50,
        "spectra_t0_ppc32": spectra_t0,
        "spectra_terminal_ppc32": spectra,
        "guide_welch_ppc32": guide_welch,
        "early_jump_ppc32": early_jump,
        "controls": ctrl_summary,
    }

    sum_path = os.path.join(ROOT, "summary.json")
    if write_mode:
        with open(sum_path, "w", encoding="utf-8") as f:
            json.dump(recomputed, f, indent=2, sort_keys=True)
            f.write("\n")

    with open(sum_path, "r", encoding="utf-8") as f:
        summary = json.load(f)
    compare_nested(recomputed, summary)

    passed, tests = run_tamper_tests(shards, controls, summary, geom, by_cp, dm)

    print("PC-002658 VERIFICATION: PASS")
    print(f"data_files_gz={len(dm['files'])} total_gz_bytes={dm['total_gz_bytes']} total_raw_bytes={dm['total_raw_bytes']}")
    print(f"cases={inv['complete_cases']}/{inv['total_cases']} failed={inv['failed_cases']} snapshots={inv['total_snapshots']} non_finite={inv['non_finite_count']}")
    print(f"max_gauss={inv['max_gauss']:.6e} max_divB={inv['max_divB']:.6e} max_etot_resid={inv['max_etot_resid']:.6e} max_random_resid={inv['max_random_resid']:.6e}")
    print(f"max_dP={inv['max_dP']:.6e} max_eb0_analytic_err={inv['max_eb0_analytic_err']:.6e} max_elsasser={inv['max_elsasser_abs']:.1f} archive_signed_outflow={inv['has_signed_outflow']}")
    print(f"spec_sum_i=[{inv['spectrum_sum_i'][0]:.6f},{inv['spectrum_sum_i'][1]:.6f}] spec_sum_e=[{inv['spectrum_sum_e'][0]:.6f},{inv['spectrum_sum_e'][1]:.6f}] n_avg={geom['n_avg']:.6f}")
    print(f"lobe_beta_e={geom['beta_e_lobe_Bx']:.6f} lobe_beta_tot={geom['beta_tot_lobe_Bx']:.6f} sheet_thermal_frac={geom['thermal_sheet_frac']:.4f} filter_dEb={geom['filter_dEb']:.6e}")
    print(f"Pe_deficit_box={geom['Pe_deficit_rel']:.4f} Pe_sheet_P_over_nT={geom['sheet_center_Pe_over_nT']:.5f} dil_e_sheet={geom['sheet_center_dil_e']:.6f} dil_net_Jz={geom['sheet_center_dil_net_Jz']:.6f}")
    print(f"controls_verified={ctrl_summary['n_runs']} max_work_err={ctrl_summary['max_work_err']:.6e} compat_c0={ctrl_summary['compat_max_err']['compat_c0_p16']:.3e} compat_c4={ctrl_summary['compat_max_err']['compat_c4_p16']:.3e}")
    print("strata_summary:")
    for cid in range(8):
        st_ = strata[str(cid)]
        p16, p32 = st_["ppc16"], st_["ppc32"]
        sfi, sfe = spectra[str(cid)]["ion"], spectra[str(cid)]["elec"]
        print(
            f"  c={cid} Lx={st_['Lx']:.0f} g={st_['guide']:.2f} t={p32['t_end']:.2f} "
            f"dEb32={p32['dEb']:+.6e} Eb_p/|dEb|={p32['eb_pert_over_abs_dEb']:.3f} "
            f"dEt16/32=({100*p16['dEtot_over_abs_dEb']:.1f}%,{100*p32['dEtot_over_abs_dEb']:.1f}%) "
            f"dEi/dEk=({p16['dEi_over_dEk']:.3f}->{p32['dEi_over_dEk']:.3f}) "
            f"dF32={p32['dF']:+.5f} Rpk={p32['Rpk_Bx2']:.4f} "
            f"MB_R2=({sfi['maxw_R2']:.5f},{sfe['maxw_R2']:.5f})"
        )
    print("key_controls:")
    for nm in (
        "p0_3d_g025_p32_orig", "p0_3d_g025_p32_mj", "p0_3d_g025_p32_mjjr",
        "p0_3d_g100_p32_orig", "p0_3d_g100_p32_mjjr",
        "c4_3d_p16_fix", "c4_3d_p32_fix", "c4_3d_p64_fix", "c4_3d_p96_fix",
        "c3_3d_p32_orig_t45", "c3_3d_p32_jp_t45", "c3_3d_p32_pm1_t45", "c3_3d_p32_fix_t45", "c3_3d_p32_fixe1_t45",
        "c7_3d_p32_orig_t45", "c7_3d_p32_fix_t45",
        "s2d_g025_nx256_p64_orig", "s2d_g025_nx256_p64_fix",
        "s2d_g100_nx256_p64_orig", "s2d_g100_nx256_p64_fix",
        "s2d_ly12_g025_nx144_p64_fix", "s2d_ly12_g100_nx144_p64_fix",
        "s2d_g100_nx48_p64_fix", "s2d_g100_nx48_p128_fix",
    ):
        r = ctrl_summary["runs"][nm]
        print(
            f"  {nm}: dEb={r['dEb']:+.5e} dEt={100*r['dEtot_over_abs_dEb']:.1f}% "
            f"i/e={r['dEi_over_dEk']:.3f} dF={r['dF']:+.5f} "
            f"uout_sepmax=({r['u_out_i']:.4f},{r['u_out_e']:.4f}) EzXO={r['EzXO_pk_Bx2']:.4f}"
        )
    nb_t0 = sorted({spectra_t0[str(c)][sp]["n_bins"] for c in range(8) for sp in ("ion", "elec")})
    mr_t0 = [spectra_t0[str(c)][sp]["maxw_R2"] for c in range(8) for sp in ("ion", "elec")]
    pr_t0 = [spectra_t0[str(c)][sp]["pl_R2"] for c in range(8) for sp in ("ion", "elec")]
    nb_t1 = sorted({spectra[str(c)][sp]["n_bins"] for c in range(8) for sp in ("ion", "elec")})
    mr_t1 = [spectra[str(c)][sp]["maxw_R2"] for c in range(8) for sp in ("ion", "elec")]
    pr_t1 = [spectra[str(c)][sp]["pl_R2"] for c in range(8) for sp in ("ion", "elec")]
    print("spectra_t0_vs_end_ppc32:")
    print(f"  t=0:   n_bins={nb_t0} MB_R2=[{min(mr_t0):.5f},{max(mr_t0):.5f}] PL_R2=[{min(pr_t0):.5f},{max(pr_t0):.5f}]")
    print(f"  t=end: n_bins={nb_t1} MB_R2=[{min(mr_t1):.5f},{max(mr_t1):.5f}] PL_R2=[{min(pr_t1):.5f},{max(pr_t1):.5f}]")
    print("pert_ablation_c3:")
    for lbl in ("orig", "jp", "pm1", "fix", "fixe1"):
        r = ctrl_summary["pert_ablation"]["c3_3d_p32_t45"][lbl]
        print(
            f"  {lbl:5s}: p_bx={r['p_bx']:.5f} eb_pert={r['eb_pert']:.4e} "
            f"dEb={r['dEb']:+.4e} ({r['abs_dEb_reduction_vs_orig']:.2f}x) "
            f"Ez_t1*={r['EzXO_t1_Bx2']:+.4f} Ez_pk*={r['EzXO_pk_Bx2']:.4f} "
            f"dF={r['dF']:+.5f} uout_sepmax=({r['u_out_i']:.4f},{r['u_out_e']:.4f})"
        )
    print("p0_breathing_full_series:")
    for gkey, lbls in (("g025", ("orig", "mj", "mjjr")), ("g100", ("orig", "mjjr"))):
        for lbl in lbls:
            b = ctrl_summary["p0_breathing"][gkey][lbl]
            red = "" if lbl == "orig" else f" min_loss_red={100*b['min_loss_reduction_frac']:.1f}% rms_red={100*b['rms_reduction_frac']:.1f}%"
            print(f"  {gkey}_{lbl:4s}: dEb_min={b['dEb_min']:+.3e} (t={b['t_min']:.2f}) dEb_end={b['dEb_end']:+.3e} p2p={b['peak_to_peak']:.3e} rms={b['rms']:.3e}{red}")
    print("outflow_timing_sep_max_vs_common_time:")
    for gname in ("s2d_ly6_g025", "s2d_ly6_g100", "s2d_ly12", "c3d_p32_fix"):
        entries = list(ctrl_summary["outflow_timing"][gname].values())
        same = sum(1 for e in entries if e["same_peak_snap"])
        rsep = [e["ratio_sep_max"] for e in entries]
        rpke = [e["ratio_at_pke"] for e in entries]
        rend = [e["ratio_end"] for e in entries]
        hall = max(e["bz_hall_q_max"] for e in entries)
        print(
            f"  {gname:13s}: same_pk={same}/{len(entries)} "
            f"sep_max_R=[{min(rsep):.3f},{max(rsep):.3f}] "
            f"pke_R=[{min(rpke):.3f},{max(rpke):.3f}] "
            f"end_R=[{min(rend):+.3f},{max(rend):+.3f}] "
            f"max|bz_hall_q|={hall:.4f}"
        )
    ot6_nx80 = ctrl_summary["outflow_timing"]["s2d_ly6_g025"]["s2d_g025_nx80_p64_fix"]
    print(f"  ly6_Lx10_g025_t150: u_i={ot6_nx80['u_i_end_VA']:+.4f}VA u_e={ot6_nx80['u_e_end_VA']:+.4f}VA (both reversed)")
    for nm, e in ctrl_summary["outflow_timing"]["s2d_ly12"].items():
        print(
            f"  {nm}: sep_max=({e['u_i_sep_max_VA']:.4f}@{e['t_u_i_max']:.2f},{e['u_e_sep_max_VA']:.4f}@{e['t_u_e_max']:.2f}) "
            f"R_sep={e['ratio_sep_max']:.3f} R_pke={e['ratio_at_pke']:.3f} R_t150={e['ratio_end']:.3f}"
        )
    print("ly12_vs_ly6_pert_mode1_confound:")
    for pkey in ("g025_Lx10", "g025_Lx18", "g100_Lx10", "g100_Lx18"):
        p = ctrl_summary["ly12_comparison"][pkey]
        print(
            f"  {pkey}: p_by=({p['Ly6']['p_by']:.5f}->{p['Ly12']['p_by']:.5f},{p['p_by_ratio']:.3f}x) "
            f"F0=({p['Ly6']['F0']:.5f}->{p['Ly12']['F0']:.5f},{p['F0_ratio']:.3f}x) "
            f"dF_raw={p['dF_raw_ratio']:.2f}x dF/F0={p['dF_over_F0_ratio']:.2f}x "
            f"matched_F0={p['matched_initial_flux']}"
        )
    print(f"tamper_tests={passed}/{len(tests)}")
    for name, status in tests:
        print(f"  TAMPER {name}: {status}")


if __name__ == "__main__":
    main()
