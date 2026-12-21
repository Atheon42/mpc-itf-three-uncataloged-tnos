#!/usr/bin/env python3
# Copyright (c) 2026 Tianjian Li (ATHEON) · Licensed under the MIT License
"""Standalone Offline-Capable Topocentric 5-Body N-Body Verification Suite
for ATHEON-ITF-1, ATHEON-ITF-2, and ATHEON-ITF-3 (IAU MPC ITF, 21 tracklets, 136 obs).

Reproduces directly from the bundled verbatim 80-column MPC observations in data/mpc80/:
  1. 5-body (Sun + 4 Giant Planets) topocentric REBOUND IAS15 orbits (W84/T09, UTC->TDB, 3-iter light-time)
  2. Heliocentric Ecliptic J2000 osculating elements & 6x6 SVD 1-sigma uncertainties
  3. Instantaneous phase- & color-corrected Johnson H_V and p_V=0.20..0.04 diameter intervals
  4. Diurnal parallax control (topocentric vs geocentric 500) & forced circular (e=0) control
  5. 21-night intra-night sky-rate coherence (r = +0.9984, median |Delta v| = 0.09"/hr)
  6. All-night Leave-One-Tracklet-Out (LOTO) blind prediction, ITF-1 LOV diagnostics,
     and ITF-2 2014->2015 330-day holdout analytical Mahalanobis distance (2.0 sigma)
  7. 500-kyr 5-body WHFast (dt=45 d, 41 3x-covariance clones) resonant libration tests
     (ITF-2 in Neptune 4:3; ITF-3 in Neptune 3:2) — pass --skip-500kyr for ~10 s fast mode
  8. Exact 00:00 UTC 2027 opposition recovery ephemerides & strict parity check against
     data/results/itf_three_worlds_summary.json
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
from typing import Any

from astropy.coordinates import EarthLocation, get_body_barycentric_posvel
from astropy.time import Time
import astropy.units as u
import numpy as np
import rebound
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[1]
MPC80_DIR = ROOT / "data" / "mpc80"
SUMMARY_JSON = ROOT / "data" / "results" / "itf_three_worlds_summary.json"

GM_SUN_AU3_D2 = 0.01720209895**2  # Gauss k^2 [AU^3 / day^2]
C_AU_PER_DAY = 173.14463267424034
OBLIQUITY_J2000_DEG = 23.439291111

# Official IAU MPC observatory geodetic coordinates
STATION_LOCATIONS: dict[str, EarthLocation] = {
    "W84": EarthLocation.from_geodetic(lon=(289.19358 - 360.0) * u.deg, lat=-30.1691 * u.deg, height=2207.0 * u.m),
    "T09": EarthLocation.from_geodetic(lon=(204.52398 - 360.0) * u.deg, lat=19.8256 * u.deg, height=4163.0 * u.m),
}

CHAMPIONS = [
    {
        "id": "ATHEON-ITF-1",
        "mpc80": "ATHEON-ITF-1_mpc80.txt",
        "trks": ["HvxF1et", "Hy1e2Ao", "IALN1Km", "IYfp1LY"],
        "r_init": 41.0,
        "mmr": None,
    },
    {
        "id": "ATHEON-ITF-2",
        "mpc80": "ATHEON-ITF-2_mpc80.txt",
        "trks": ["H476281", "H501338", "H496504", "H473897", "H494812"],
        "r_init": 30.0,
        "mmr": (4, 3),
    },
    {
        "id": "ATHEON-ITF-3",
        "mpc80": "ATHEON-ITF-3_mpc80.txt",
        "trks": [
            "H501203", "H501199", "H501198", "H501200", "H501201", "H501204",
            "H501208", "H501209", "H501210", "H501215", "H501213", "H501212",
        ],
        "r_init": 50.5,
        "mmr": (3, 2),
    },
]


def eq_to_ecl_j2000(vec: np.ndarray) -> np.ndarray:
    """Rotate ICRS Equatorial J2000 Cartesian vector(s) to Ecliptic J2000 (+eps about +X)."""
    eps = math.radians(OBLIQUITY_J2000_DEG)
    ce, se = math.cos(eps), math.sin(eps)
    x, y, z = vec[..., 0], vec[..., 1], vec[..., 2]
    return np.stack([x, y * ce + z * se, -y * se + z * ce], axis=-1)


def filter_color_to_johnson_v(mag: float, band: str) -> float:
    """Empirical TNO color transformation to Johnson V (Hainaut et al. 2012; Schwamb et al. 2019)."""
    b = (band or "").strip()
    if b in ("g", "g1"):
        return mag - 0.50
    if b in ("r", "r1"):
        return mag + 0.25
    if b in ("i", "i1"):
        return mag + 0.55
    if b in ("z", "z1"):
        return mag + 0.75
    return mag


def load_mpc80_observations(path: Path) -> dict[str, list[dict[str, Any]]]:
    """Parse verbatim 80-column MPC observations grouped by tracklet ID."""
    obs_map: dict[str, list[dict[str, Any]]] = {}
    for line in path.read_text(encoding="ascii").splitlines():
        if len(line) < 80:
            continue
        trk = line[0:12].strip()
        yr, mo, day = int(line[15:19]), int(line[20:22]), float(line[23:32])
        rh, rm, rs = int(line[32:34]), int(line[35:37]), float(line[38:44])
        ra = (rh + rm / 60.0 + rs / 3600.0) * 15.0
        dsgn = -1.0 if line[44] == "-" else 1.0
        dd, dm, ds = int(line[45:47]), int(line[48:50]), float(line[51:56])
        dec = dsgn * (dd + dm / 60.0 + ds / 3600.0)
        mstr = line[65:70].strip()
        mag = float(mstr) if mstr else np.nan
        band = line[70:72].strip()
        stn = line[77:80].strip()
        t_utc = Time(f"{yr:04d}-{mo:02d}-{int(day):02d}", format="iso", scale="utc") + (day - int(day)) * u.day
        obs_map.setdefault(trk, []).append({
            "jd": float(t_utc.jd),
            "t_utc": t_utc,
            "ra": ra,
            "dec": dec,
            "mag": mag,
            "band": band,
            "stn": stn,
            "trk": trk,
            "line": line.rstrip(),
        })
    for trk in obs_map:
        obs_map[trk].sort(key=lambda x: x["jd"])
    return obs_map


def observer_barycentric_posvel_au(
    obs_list: list[dict[str, Any]], topocentric: bool = True
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact (t_jd_tdb, r_obs_bary_au, v_obs_bary_au_d) with UTC->TDB & topocentric diurnal parallax."""
    t_utc = Time([o["t_utc"] for o in obs_list])
    t_tdb = t_utc.tdb
    pe, ve = get_body_barycentric_posvel("earth", t_tdb)
    r_bary = pe.xyz.to(u.au).value.T.copy()
    v_bary = ve.xyz.to(u.au / u.day).value.T.copy()
    if topocentric:
        for k, o in enumerate(obs_list):
            loc = STATION_LOCATIONS.get(o["stn"])
            if loc is not None:
                pg, vg = loc.get_gcrs_posvel(t_utc[k])
                r_bary[k] += pg.xyz.to(u.au).value
                v_bary[k] += vg.xyz.to(u.au / u.day).value
    return np.asarray(t_tdb.jd, dtype=np.float64), r_bary, v_bary


def state6_to_ecliptic_elements(
    state6_eq: np.ndarray, sun_pv_eq: tuple[np.ndarray, np.ndarray], epoch_jd_tdb: float
) -> dict[str, float]:
    """Convert barycentric ICRS J2000 state vector to heliocentric Ecliptic J2000 Keplerian elements."""
    r_sun, v_sun = sun_pv_eq
    dr = eq_to_ecl_j2000(np.asarray(state6_eq[:3], dtype=np.float64) - r_sun)
    dv = eq_to_ecl_j2000(np.asarray(state6_eq[3:], dtype=np.float64) - v_sun)
    r_mag = float(np.linalg.norm(dr))
    inv_a = 2.0 / r_mag - float(np.dot(dv, dv)) / GM_SUN_AU3_D2
    a = 1.0 / inv_a if abs(inv_a) > 1e-12 else 1e9
    h_vec = np.cross(dr, dv)
    h_mag = float(np.linalg.norm(h_vec))
    inc_deg = math.degrees(math.acos(float(np.clip(h_vec[2] / max(h_mag, 1e-15), -1.0, 1.0))))
    e_vec = np.cross(dv, h_vec) / GM_SUN_AU3_D2 - dr / r_mag
    e = float(np.linalg.norm(e_vec))
    q = a * (1.0 - e)
    n_vec = np.array([-h_vec[1], h_vec[0], 0.0])
    n_mag = float(np.linalg.norm(n_vec))
    node_deg = math.degrees(math.atan2(n_vec[1], n_vec[0])) % 360.0 if n_mag > 1e-12 else 0.0
    if n_mag > 1e-12 and e > 1e-9:
        cos_w = float(np.clip(np.dot(n_vec, e_vec) / (n_mag * e), -1.0, 1.0))
        arg_peri_deg = math.degrees(math.acos(cos_w))
        if e_vec[2] < 0:
            arg_peri_deg = 360.0 - arg_peri_deg
    else:
        arg_peri_deg = 0.0

    if a > 0 and e < 1.0:
        if e > 1e-9:
            cos_nu = float(np.clip(np.dot(e_vec, dr) / (e * r_mag), -1.0, 1.0))
            nu = math.acos(cos_nu)
            if float(np.dot(dr, dv)) < 0:
                nu = 2.0 * math.pi - nu
            e_anom = 2.0 * math.atan2(math.sqrt(1.0 - e) * math.sin(0.5 * nu), math.sqrt(1.0 + e) * math.cos(0.5 * nu))
            m_rad = (e_anom - e * math.sin(e_anom)) % (2.0 * math.pi)
        else:
            m_rad = 0.0
        n_rad_d = math.sqrt(GM_SUN_AU3_D2 / (a**3))
        m_signed = m_rad - 2.0 * math.pi if m_rad > math.pi else m_rad
        tp_jd = epoch_jd_tdb - m_signed / n_rad_d
        mean_anom_deg = math.degrees(m_rad)
        period_yr = (2.0 * math.pi / n_rad_d) / 365.25
    else:
        tp_jd, mean_anom_deg, period_yr = epoch_jd_tdb, 0.0, float("nan")

    return {
        "r_helio_au": r_mag, "a_au": a, "e": e, "q_au": q, "Q_au": a * (1.0 + e),
        "inc_deg": inc_deg, "node_deg": node_deg, "arg_peri_deg": arg_peri_deg,
        "mean_anom_deg": mean_anom_deg, "tp_jd": tp_jd, "period_yr": period_yr,
    }


def predict_topocentric_radec_and_geometry(
    state6: list[float] | np.ndarray,
    t0_jd_tdb: float,
    target_jds_tdb: np.ndarray,
    target_r_obs_au: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """5-body (Sun + 4 Giants) REBOUND IAS15 ephemeris with 3-iteration light-time correction."""
    t_ast0 = Time(float(t0_jd_tdb), format="jd", scale="tdb")
    giant_names = ["sun", "jupiter", "saturn", "uranus", "neptune"]
    giant_masses = [1.0, 1.0 / 1047.348644, 1.0 / 3497.898, 1.0 / 22902.98, 1.0 / 19412.24]
    gp_pv = [get_body_barycentric_posvel(nm, t_ast0) for nm in giant_names]

    def make_sim() -> rebound.Simulation:
        sim = rebound.Simulation()
        sim.G = GM_SUN_AU3_D2
        sim.integrator = "ias15"
        for m, (p, v) in zip(giant_masses, gp_pv):
            px, py, pz = p.xyz.to(u.au).value
            vx, vy, vz = v.xyz.to(u.au / u.day).value
            sim.add(m=m, x=float(px), y=float(py), z=float(pz), vx=float(vx), vy=float(vy), vz=float(vz))
        sim.add(
            m=0.0,
            x=float(state6[0]), y=float(state6[1]), z=float(state6[2]),
            vx=float(state6[3]), vy=float(state6[4]), vz=float(state6[5]),
        )
        return sim

    dts = np.asarray(target_jds_tdb, dtype=np.float64) - float(t0_jd_tdb)
    n = len(dts)
    ra_p, dec_p, delta_p, r_helio_p, alpha_p = (np.empty(n, dtype=np.float64) for _ in range(5))
    for idxs in (np.where(dts >= 0.0)[0], np.where(dts < 0.0)[0][::-1]):
        if len(idxs) == 0:
            continue
        sim = make_sim()
        for k in idxs:
            sim.integrate(float(dts[k]))
            ps = sim.particles[0]
            r_sun_k = np.array([ps.x, ps.y, ps.z], dtype=np.float64)
            tp = sim.particles[-1]
            r_tp = np.array([tp.x, tp.y, tp.z], dtype=np.float64)
            v_tp = np.array([tp.vx, tp.vy, tp.vz], dtype=np.float64)
            tau = float(np.linalg.norm(r_tp - target_r_obs_au[k])) / C_AU_PER_DAY
            for _ in range(3):
                r_ret = r_tp - v_tp * tau
                rho = r_ret - target_r_obs_au[k]
                tau = float(np.linalg.norm(rho)) / C_AU_PER_DAY
            r_ret = r_tp - v_tp * tau
            rho = r_ret - target_r_obs_au[k]
            dist = float(np.linalg.norm(rho))
            delta_p[k] = dist
            vec_st = r_ret - r_sun_k
            rk = float(np.linalg.norm(vec_st))
            r_helio_p[k] = rk
            cos_a = float(np.dot(-vec_st, -rho) / max(rk * dist, 1e-12))
            alpha_p[k] = math.degrees(math.acos(max(-1.0, min(1.0, cos_a))))
            u_p = rho / dist
            ra_p[k] = math.degrees(math.atan2(u_p[1], u_p[0])) % 360.0
            dec_p[k] = math.degrees(math.asin(max(-1.0, min(1.0, u_p[2]))))
    return ra_p, dec_p, delta_p, r_helio_p, alpha_p


def fit_rebound_orbit(
    obs_list: list[dict[str, Any]],
    d_init_au: float = 45.0,
    topocentric: bool = True,
    compute_covariance: bool = False,
) -> dict[str, Any]:
    """Fit 6D barycentric ICRS J2000 state vector via topocentric 5-body REBOUND IAS15."""
    t_jd_tdb, r_obs, _ = observer_barycentric_posvel_au(obs_list, topocentric=topocentric)
    ra_obs = np.array([o["ra"] for o in obs_list], dtype=np.float64)
    dec_obs = np.array([o["dec"] for o in obs_list], dtype=np.float64)
    t0 = float(t_jd_tdb[0])

    ra_r, dec_r = np.deg2rad(ra_obs), np.deg2rad(dec_obs)
    n_obs = np.column_stack([np.cos(dec_r) * np.cos(ra_r), np.cos(dec_r) * np.sin(ra_r), np.sin(dec_r)])
    r0_init = r_obs[0] + d_init_au * n_obs[0]
    r1_init = r_obs[-1] + d_init_au * n_obs[-1]
    v0_init = (r1_init - r0_init) / max(t_jd_tdb[-1] - t0, 1.0)
    x_init = np.concatenate([r0_init, v0_init])

    p_sun, v_sun = get_body_barycentric_posvel("sun", Time(t0, format="jd", scale="tdb"))
    sun_pv = (p_sun.xyz.to(u.au).value, v_sun.xyz.to(u.au / u.day).value)

    def residuals(state6: np.ndarray) -> np.ndarray:
        ra_p, dec_p, _, _, _ = predict_topocentric_radec_and_geometry(state6, t0, t_jd_tdb, r_obs)
        dra = ((ra_obs - ra_p + 180.0) % 360.0 - 180.0) * np.cos(np.deg2rad(dec_obs)) * 3600.0
        ddec = (dec_obs - dec_p) * 3600.0
        res = np.empty(2 * len(t_jd_tdb), dtype=np.float64)
        res[0::2], res[1::2] = dra, ddec
        return res

    sol = least_squares(residuals, x_init, method="lm", ftol=1e-11, xtol=1e-11, gtol=1e-11, max_nfev=200)
    r_vec = sol.fun
    rms_as = float(np.sqrt(np.mean(r_vec**2)))
    rms_2d = float(np.sqrt(np.mean(r_vec[0::2] ** 2 + r_vec[1::2] ** 2)))
    el = state6_to_ecliptic_elements(sol.x, sun_pv, t0)

    _, _, delta_arr, r_helio_arr, alpha_arr = predict_topocentric_radec_and_geometry(sol.x, t0, t_jd_tdb, r_obs)
    hv_list = [
        filter_color_to_johnson_v(float(o["mag"]), o["band"])
        - 5.0 * math.log10(max(float(r_helio_arr[k]) * float(delta_arr[k]), 1.0))
        - 0.12 * float(alpha_arr[k])
        for k, o in enumerate(obs_list)
        if np.isfinite(o["mag"])
    ]
    h_est = float(np.median(hv_list))
    h_std = float(np.std(hv_list))
    diam_p08 = (1329.0 / math.sqrt(0.08)) * (10.0 ** (-0.2 * h_est))
    diam_p20 = (1329.0 / math.sqrt(0.20)) * (10.0 ** (-0.2 * h_est))
    diam_p04 = (1329.0 / math.sqrt(0.04)) * (10.0 ** (-0.2 * h_est))

    out: dict[str, Any] = {
        "rms_as": round(rms_as, 4),
        "rms_2d_sky_as": round(rms_2d, 4),
        "r_helio_au": round(el["r_helio_au"], 4),
        "a_au": round(el["a_au"], 4),
        "e": round(el["e"], 6),
        "q_au": round(el["q_au"], 4),
        "Q_au": round(el["Q_au"], 4),
        "inc_deg": round(el["inc_deg"], 4),
        "node_deg": round(el["node_deg"], 4),
        "arg_peri_deg": round(el["arg_peri_deg"], 4),
        "tp_jd": round(el["tp_jd"], 4),
        "H_est": round(h_est, 2),
        "H_std": round(h_std, 2),
        "diam_km_est": round(diam_p08, 0),
        "diam_km_range_p20_p04": [int(round(diam_p20)), int(round(diam_p04))],
        "elements_frame": "Ecliptic_J2000",
        "state6_frame": "Barycentric_ICRS_J2000",
        "state6": [float(x) for x in sol.x],
        "t0_jd": t0,
    }

    if compute_covariance:
        steps = np.array([1e-4, 1e-4, 1e-4, 1e-6, 1e-6, 1e-6], dtype=np.float64)
        dof = max(2 * len(t_jd_tdb) - 6, 1)
        J = np.zeros((2 * len(t_jd_tdb), 6), dtype=np.float64)
        for j in range(6):
            dx = np.zeros(6)
            dx[j] = steps[j]
            J[:, j] = (residuals(sol.x + dx) - residuals(sol.x - dx)) / (2.0 * steps[j])
        sig2 = max(float(np.sum(r_vec**2)) / dof, 0.10**2)
        _, sv, vt = np.linalg.svd(J, full_matrices=False)
        cov = (vt.T * np.where(sv > 1e-12 * sv[0], 1.0 / (sv**2), 0.0)) @ vt * sig2
        draws = np.random.default_rng(2026).multivariate_normal(sol.x, cov, size=600)
        valid = [m for m in (state6_to_ecliptic_elements(d, sun_pv, t0) for d in draws) if 0 < m["a_au"] < 5000 and m["e"] < 1]
        out["uncertainties_1sigma"] = {
            f"{k}_err": round(float(0.5 * (np.percentile([m[k] for m in valid], 84) - np.percentile([m[k] for m in valid], 16))), 4)
            for k in ("r_helio_au", "a_au", "e", "q_au", "inc_deg", "node_deg", "arg_peri_deg")
        }
        out["_cov6"] = cov
    return out


def compute_forced_circular_rms(obs_list: list[dict[str, Any]], fit_best: dict[str, Any]) -> float:
    """4-parameter forced circular (e=0) negative control."""
    t_jd_tdb, r_obs, _ = observer_barycentric_posvel_au(obs_list, topocentric=True)
    ra_obs = np.array([o["ra"] for o in obs_list], dtype=np.float64)
    dec_obs = np.array([o["dec"] for o in obs_list], dtype=np.float64)
    t0 = float(fit_best["t0_jd"])
    p_sun, v_sun = get_body_barycentric_posvel("sun", Time(t0, format="jd", scale="tdb"))
    r_sun, v_sun_v = p_sun.xyz.to(u.au).value, v_sun.xyz.to(u.au / u.day).value
    st_best = np.asarray(fit_best["state6"], dtype=np.float64)

    def circ_res(p4: np.ndarray) -> np.ndarray:
        dr = p4[:3]
        rmag = float(np.linalg.norm(dr))
        u_r = dr / rmag
        ref = np.array([0.0, 0.0, 1.0]) if abs(u_r[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
        e1 = np.cross(ref, u_r)
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(u_r, e1)
        v_c = math.sqrt(GM_SUN_AU3_D2 / rmag) * (math.cos(float(p4[3])) * e1 + math.sin(float(p4[3])) * e2)
        ra_p, dec_p, _, _, _ = predict_topocentric_radec_and_geometry(np.concatenate([r_sun + dr, v_sun_v + v_c]), t0, t_jd_tdb, r_obs)
        res = np.empty(2 * len(t_jd_tdb))
        res[0::2] = ((ra_obs - ra_p + 180.0) % 360.0 - 180.0) * np.cos(np.deg2rad(dec_obs)) * 3600.0
        res[1::2] = (dec_obs - dec_p) * 3600.0
        return res

    dr0, dv0 = st_best[:3] - r_sun, st_best[3:] - v_sun_v
    u_r0 = dr0 / np.linalg.norm(dr0)
    ref0 = np.array([0.0, 0.0, 1.0]) if abs(u_r0[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    e10 = np.cross(ref0, u_r0)
    e10 /= np.linalg.norm(e10)
    e20 = np.cross(u_r0, e10)
    psi0 = math.atan2(float(np.dot(dv0, e20)), float(np.dot(dv0, e10)))
    sol = least_squares(circ_res, np.array([dr0[0], dr0[1], dr0[2], psi0]), method="lm", max_nfev=150)
    return round(float(np.sqrt(np.mean(sol.fun**2))), 3)


def compute_500kyr_resonance(
    fit: dict[str, Any], p_mmr: int, q_mmr: int, n_clones: int = 40, cov_scale: float = 3.0, t_yr: int = 500000
) -> dict[str, Any]:
    """500-kyr 5-body WHFast (dt=45 d, 500-yr sampling) resonant libration test."""
    x0 = np.asarray(fit["state6"], dtype=np.float64)
    cov = np.asarray(fit["_cov6"], dtype=np.float64) * (cov_scale**2)
    clones = [x0] + list(np.random.default_rng(2026).multivariate_normal(x0, cov, size=n_clones))

    t0 = float(fit["t0_jd"])
    t_ast0 = Time(t0, format="jd", scale="tdb")
    sim = rebound.Simulation()
    sim.G = GM_SUN_AU3_D2
    sim.integrator = "whfast"
    sim.dt = 45.0
    for nm, m in zip(
        ["sun", "jupiter", "saturn", "uranus", "neptune"],
        [1.0, 1.0 / 1047.348644, 1.0 / 3497.898, 1.0 / 22902.98, 1.0 / 19412.24],
    ):
        p, v = get_body_barycentric_posvel(nm, t_ast0)
        sim.add(
            m=m,
            x=float(p.x.to(u.au).value), y=float(p.y.to(u.au).value), z=float(p.z.to(u.au).value),
            vx=float(v.x.to(u.au / u.day).value), vy=float(v.y.to(u.au / u.day).value), vz=float(v.z.to(u.au / u.day).value),
        )
    sim.N_active = 5
    for cl in clones:
        sim.add(m=0.0, x=float(cl[0]), y=float(cl[1]), z=float(cl[2]), vx=float(cl[3]), vy=float(cl[4]), vz=float(cl[5]))
    sim.move_to_com()

    eps = math.radians(OBLIQUITY_J2000_DEG)
    ce, se = math.cos(eps), math.sin(eps)

    def _ecl_l_pw(part: Any, sun: Any) -> tuple[float, float]:
        dx, dy, dz = part.x - sun.x, part.y - sun.y, part.z - sun.z
        dvx, dvy, dvz = part.vx - sun.vx, part.vy - sun.vy, part.vz - sun.vz
        r = np.array([dx, dy * ce + dz * se, -dy * se + dz * ce])
        v = np.array([dvx, dvy * ce + dvz * se, -dvy * se + dvz * ce])
        rmag = float(np.linalg.norm(r))
        h = np.cross(r, v)
        hmag = float(np.linalg.norm(h))
        evec = np.cross(v, h) / GM_SUN_AU3_D2 - r / rmag
        emag = float(np.linalg.norm(evec))
        nvec = np.array([-h[1], h[0], 0.0])
        nmag = float(np.linalg.norm(nvec))
        om = math.atan2(nvec[1], nvec[0]) % (2.0 * math.pi)
        w = math.atan2(float(np.dot(np.cross(nvec, evec), h)) / (nmag * hmag), float(np.dot(nvec, evec)) / nmag) % (2.0 * math.pi)
        pw = (om + w) % (2.0 * math.pi)
        nu = math.atan2(float(np.dot(np.cross(evec, r), h)) / (emag * hmag), float(np.dot(evec, r)) / emag)
        ea = 2.0 * math.atan2(math.sqrt(1.0 - emag) * math.sin(0.5 * nu), math.sqrt(1.0 + emag) * math.cos(0.5 * nu))
        ma = (ea - emag * math.sin(ea)) % (2.0 * math.pi)
        return (pw + ma) % (2.0 * math.pi), pw

    n_tot = len(clones)
    phi_min = np.full(n_tot, 999.0)
    phi_max = np.full(n_tot, -999.0)
    crossed = np.zeros(n_tot, dtype=bool)
    for yr in range(0, t_yr + 1, 500):
        sim.integrate(yr * 365.25)
        lam_n, _ = _ecl_l_pw(sim.particles[4], sim.particles[0])
        for k in range(n_tot):
            lam_t, pw_t = _ecl_l_pw(sim.particles[5 + k], sim.particles[0])
            phi = math.degrees(p_mmr * lam_t - q_mmr * lam_n - (p_mmr - q_mmr) * pw_t) % 360.0
            if phi < 5.0 or phi > 355.0:
                crossed[k] = True
            phi_min[k] = min(phi_min[k], phi)
            phi_max[k] = max(phi_max[k], phi)
    return {
        "resonance": f"{p_mmr}:{q_mmr}",
        "nominal_librates": bool(not crossed[0]),
        "nominal_phi_range_deg": [round(float(phi_min[0]), 1), round(float(phi_max[0]), 1)],
        "clones_librating": int(np.sum(~crossed)),
        "clones_total": n_tot,
    }


def compute_itf1_lov_diagnostics(
    obs_map: dict[str, list[dict[str, Any]]], trks: list[str]
) -> list[dict[str, Any]]:
    """Decompose ITF-1 inter-opposition LOTO errors along vs. perpendicular to the 3-night LOV."""
    out = []
    for held in ("IALN1Km", "IYfp1LY"):
        tr = sorted([o for t in trks if t != held for o in obs_map[t]], key=lambda x: x["jd"])
        hd = obs_map[held]
        ftr = fit_rebound_orbit(tr, d_init_au=41.0, topocentric=True, compute_covariance=True)
        x0 = np.asarray(ftr["state6"], dtype=np.float64)
        t_ref = float(ftr["t0_jd"])
        cov = np.asarray(ftr["_cov6"], dtype=np.float64)

        th, rh, _ = observer_barycentric_posvel_au(hd, topocentric=True)
        rp, dp, _, _, _ = predict_topocentric_radec_and_geometry(x0, t_ref, th, rh)
        err_ra = ((np.array([o["ra"] for o in hd]) - rp + 180.0) % 360.0 - 180.0) * np.cos(np.deg2rad([o["dec"] for o in hd])) * 3600.0
        err_de = (np.array([o["dec"] for o in hd]) - dp) * 3600.0
        err_vec = np.array([float(np.mean(err_ra)), float(np.mean(err_de))])

        draws = np.random.default_rng(7).multivariate_normal(x0, cov, size=400)
        pra, pde = [], []
        for d in draws:
            r1, d1, _, _, _ = predict_topocentric_radec_and_geometry(d, t_ref, th[:1], rh[:1])
            pra.append(((r1[0] - rp[0] + 180.0) % 360.0 - 180.0) * math.cos(math.radians(dp[0])) * 3600.0)
            pde.append((d1[0] - dp[0]) * 3600.0)
        eigvals, eigvecs = np.linalg.eigh(np.cov(np.vstack([pra, pde])))
        v_maj, v_min = eigvecs[:, 1], eigvecs[:, 0]
        lov_ang = math.degrees(math.atan2(v_maj[1], v_maj[0]))
        err_ang = math.degrees(math.atan2(err_vec[1], err_vec[0]))
        axis_diff = abs(((err_ang - lov_ang + 90.0) % 180.0) - 90.0)
        out.append({
            "held_trk": held,
            "along_lov_as": round(float(abs(np.dot(err_vec, v_maj))), 2),
            "cross_lov_as": round(float(np.dot(err_vec, v_min)), 3),
            "lov_axis_alignment_deg": round(axis_diff, 1),
        })
    return out


def compute_itf2_full_opposition_holdout(obs_map: dict[str, list[dict[str, Any]]]) -> dict[str, float]:
    """Fit ITF-2 on 2014 only (3 nights) and predict 2015 first night (H473897, 330 d) with analytical Mahalanobis sigma."""
    train = sorted([o for t in ("H476281", "H501338", "H496504") for o in obs_map[t]], key=lambda x: x["jd"])
    held = obs_map["H473897"]
    f14 = fit_rebound_orbit(train, d_init_au=30.0, topocentric=True, compute_covariance=True)
    x0, t0, cov = np.asarray(f14["state6"], dtype=np.float64), float(f14["t0_jd"]), np.asarray(f14["_cov6"], dtype=np.float64)
    th, rh, _ = observer_barycentric_posvel_au(held, topocentric=True)
    ra_h, dec_h = np.array([o["ra"] for o in held]), np.array([o["dec"] for o in held])
    rp, dp, _, _, _ = predict_topocentric_radec_and_geometry(x0, t0, th, rh)
    dra_m = float(np.mean(((ra_h - rp + 180.0) % 360.0 - 180.0) * np.cos(np.deg2rad(dec_h)) * 3600.0))
    ddec_m = float(np.mean((dec_h - dp) * 3600.0))

    steps = np.array([1e-4, 1e-4, 1e-4, 1e-6, 1e-6, 1e-6])
    Jh = np.zeros((2, 6))
    for j in range(6):
        dx = np.zeros(6)
        dx[j] = steps[j]
        r_p, d_p, _, _, _ = predict_topocentric_radec_and_geometry(x0 + dx, t0, th, rh)
        r_m, d_m, _, _, _ = predict_topocentric_radec_and_geometry(x0 - dx, t0, th, rh)
        Jh[0, j] = float(np.mean(((r_p - r_m + 180.0) % 360.0 - 180.0) * np.cos(np.deg2rad(dec_h)) * 3600.0)) / (2.0 * steps[j])
        Jh[1, j] = float(np.mean((d_p - d_m) * 3600.0)) / (2.0 * steps[j])
    c2 = Jh @ cov @ Jh.T
    v = np.array([dra_m, ddec_m])
    maha = float(np.sqrt(v @ np.linalg.inv(c2) @ v))
    return {"blind_err_as": round(math.hypot(dra_m, ddec_m), 2), "mahalanobis_sigma": round(maha, 2)}


def predict_2027_opposition(fit: dict[str, Any]) -> dict[str, Any]:
    """Compute exact 00:00 UTC 2027 opposition date, sky coordinates, retarded r_helio, V mag, and 1-sigma sky uncertainty."""
    x0, t0, cov = np.asarray(fit["state6"], dtype=np.float64), float(fit["t0_jd"]), np.asarray(fit["_cov6"], dtype=np.float64)
    t_utc = Time("2027-01-01T00:00:00", format="isot", scale="utc") + np.arange(365, dtype=np.float64) * u.day
    t_tdb = np.asarray(t_utc.tdb.jd, dtype=np.float64)
    pe, _ = get_body_barycentric_posvel("earth", t_utc.tdb)
    robs = pe.xyz.to(u.au).value.T
    ra_g, dec_g, d_g, r_g, a_g = predict_topocentric_radec_and_geometry(x0, t0, t_tdb, robs)
    idx = int(np.argmin(d_g))
    ra_o, dec_o, d_o, r_o, a_o = float(ra_g[idx]), float(dec_g[idx]), float(d_g[idx]), float(r_g[idx]), float(a_g[idx])
    v_o = float(fit["H_est"]) + 5.0 * math.log10(r_o * d_o) + 0.12 * a_o

    draws = np.random.default_rng(2027).multivariate_normal(x0, cov, size=300)
    t_opp = np.array([float(t_tdb[idx])])
    r_opp = robs[idx : idx + 1]
    ras, decs = [], []
    for dr in draws:
        rp, dp, _, _, _ = predict_topocentric_radec_and_geometry(dr, t0, t_opp, r_opp)
        ras.append(float(rp[0]))
        decs.append(float(dp[0]))
    dra = ((np.array(ras) - ra_o + 180.0) % 360.0 - 180.0) * math.cos(math.radians(dec_o)) * 3600.0
    ddec = (np.array(decs) - dec_o) * 3600.0
    return {
        "date_utc": t_utc[idx].iso[:10],
        "ra_deg": round(ra_o, 4),
        "dec_deg": round(dec_o, 4),
        "r_helio_au": round(r_o, 2),
        "V_mag_pred": round(v_o, 2),
        "sigma_sky_1sigma_as": round(float(np.percentile(np.hypot(dra, ddec), 68.27)), 1),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description="Independent offline verification of ATHEON-ITF-1/2/3.")
    ap.add_argument("--skip-500kyr", action="store_true", help="Skip 500-kyr 41-clone WHFast integrations for fast ~10 s check.")
    args = ap.parse_args()

    ref_map = {c["id"]: c for c in json.loads(SUMMARY_JSON.read_text(encoding="utf-8"))}
    all_v_obs, all_v_mod, all_dv = [], [], []

    print("=== Independent Topocentric 5-Body REBOUND IAS15 Verification (21 Tracklets, 136 Obs) ===")
    for ch in CHAMPIONS:
        cid = ch["id"]
        ref = ref_map[cid]
        mpc_path = MPC80_DIR / ch["mpc80"]
        sha = hashlib.sha256(mpc_path.read_bytes()).hexdigest()
        assert sha == ref["mpc80_sha256"], f"{cid}: MPC80 SHA-256 mismatch!"

        obs_map = load_mpc80_observations(mpc_path)
        obs_all = sorted([o for t in ch["trks"] for o in obs_map[t]], key=lambda x: x["jd"])
        assert len(obs_all) == ref["n_obs"]

        fit_topo = fit_rebound_orbit(obs_all, d_init_au=ch["r_init"], topocentric=True, compute_covariance=True)
        fit_geo = fit_rebound_orbit(obs_all, d_init_au=ch["r_init"], topocentric=False)
        rms_circ = compute_forced_circular_rms(obs_all, fit_topo)
        dchi2_topo = round(2.0 * len(obs_all) * ((fit_geo["rms_as"] / fit_topo["rms_as"]) ** 2 - 1.0), 2)

        # Verify exact parity with published summary JSON
        rf = ref["fit"]
        assert abs(fit_topo["a_au"] - rf["a_au"]) < 2e-4
        assert abs(fit_topo["e"] - rf["e"]) < 2e-5
        assert abs(fit_topo["q_au"] - rf["q_au"]) < 2e-4
        assert abs(fit_topo["inc_deg"] - rf["inc_deg"]) < 2e-4
        assert abs(fit_topo["rms_as"] - rf["rms_as"]) < 5e-4
        assert abs(fit_topo["H_est"] - rf["H_est"]) <= 0.01
        assert abs(rms_circ - ref["forced_circular_control"]["rms_1d_as"]) < 0.01
        assert abs(dchi2_topo - ref["topocentric_delta_chi2"]) <= 0.05
        for k, ref_err in rf["uncertainties_1sigma"].items():
            assert abs(fit_topo["uncertainties_1sigma"][k] - ref_err) <= 5e-4, f"{cid}: {k} mismatch"

        # Intra-night velocity coherence (with 0/360 deg RA unwrap) & All-Night LOTO
        t_all, r_all, _ = observer_barycentric_posvel_au(obs_all, topocentric=True)
        ra_m, dec_m, _, _, _ = predict_topocentric_radec_and_geometry(fit_topo["state6"], fit_topo["t0_jd"], t_all, r_all)
        for t in ch["trks"]:
            idxs = [i for i, o in enumerate(obs_all) if o["trk"] == t]
            t_h = (t_all[idxs] - t_all[idxs[0]]) * 24.0
            cosd = math.cos(math.radians(float(np.mean([obs_all[i]["dec"] for i in idxs]))))
            ra_obs_u = np.rad2deg(np.unwrap(np.deg2rad([obs_all[i]["ra"] for i in idxs])))
            ra_mod_u = np.rad2deg(np.unwrap(np.deg2rad(ra_m[idxs])))
            vra_o = float(np.polyfit(t_h, ra_obs_u, 1)[0] * cosd * 3600.0)
            vdec_o = float(np.polyfit(t_h, [obs_all[i]["dec"] for i in idxs], 1)[0] * 3600.0)
            vra_m = float(np.polyfit(t_h, ra_mod_u, 1)[0] * cosd * 3600.0)
            vdec_m = float(np.polyfit(t_h, dec_m[idxs], 1)[0] * 3600.0)
            all_v_obs.extend([vra_o, vdec_o])
            all_v_mod.extend([vra_m, vdec_m])
            all_dv.append(math.hypot(vra_o - vra_m, vdec_o - vdec_m))

        ref_loto = {x["trk"]: x["blind_err_as"] for x in ref["all_night_loto"]}
        loto_errs = []
        for held in ch["trks"]:
            tr = sorted([o for t in ch["trks"] if t != held for o in obs_map[t]], key=lambda x: x["jd"])
            hd = obs_map[held]
            ftr = fit_rebound_orbit(tr, d_init_au=fit_topo["r_helio_au"], topocentric=True)
            th, rh, _ = observer_barycentric_posvel_au(hd, topocentric=True)
            rp, dp, _, _, _ = predict_topocentric_radec_and_geometry(ftr["state6"], ftr["t0_jd"], th, rh)
            dra = ((np.array([o["ra"] for o in hd]) - rp + 180.0) % 360.0 - 180.0) * np.cos(np.deg2rad([o["dec"] for o in hd])) * 3600.0
            ddec = (np.array([o["dec"] for o in hd]) - dp) * 3600.0
            err = float(np.mean(np.hypot(dra, ddec)))
            assert abs(err - ref_loto[held]) < 0.05, f"{cid}/{held}: LOTO {err:.3f} vs {ref_loto[held]:.3f}"
            loto_errs.append(err)
        assert max(loto_errs) < 21.0

        res_str = "non-resonant (hot classical)"
        if ch["mmr"] is not None and not args.skip_500kyr:
            res = compute_500kyr_resonance(fit_topo, ch["mmr"][0], ch["mmr"][1])
            assert res["clones_librating"] == ref["resonance_500kyr"]["clones_librating"]
            for got_phi, ref_phi in zip(res["nominal_phi_range_deg"], ref["resonance_500kyr"]["nominal_phi_range_deg"]):
                assert abs(got_phi - ref_phi) <= 0.2
            res_str = f"{res['resonance']} {res['clones_librating']}/{res['clones_total']} clones, nominal phi={res['nominal_phi_range_deg']}"
        elif ch["mmr"] is not None:
            res_str = f"{ch['mmr'][0]}:{ch['mmr'][1]} (skipped via --skip-500kyr)"

        opp27 = predict_2027_opposition(fit_topo)
        ref_opp = ref["opposition_2027"]
        assert opp27["date_utc"] == ref_opp["date_utc"]
        assert abs(opp27["ra_deg"] - ref_opp["ra_deg"]) < 0.002
        assert abs(opp27["dec_deg"] - ref_opp["dec_deg"]) < 0.002
        assert abs(opp27["r_helio_au"] - ref_opp["r_helio_au"]) <= 0.01
        assert abs(opp27["V_mag_pred"] - ref_opp["V_mag_pred"]) <= 0.02
        assert abs(opp27["sigma_sky_1sigma_as"] - ref_opp["sigma_sky_1sigma_as"]) <= 0.2

        extra_note = ""
        if cid == "ATHEON-ITF-1":
            lov = compute_itf1_lov_diagnostics(obs_map, ch["trks"])
            ref_lov = {x["held_trk"]: x for x in ref["loto_lov_diagnostics"]}
            for x in lov:
                rx = ref_lov[x["held_trk"]]
                assert abs(x["cross_lov_as"] - rx["cross_lov_as"]) < 0.005
                assert abs(x["along_lov_as"] - rx["along_lov_as"]) < 0.05
                assert x["lov_axis_alignment_deg"] <= 1.5
            extra_note = " | LOV cross=" + "/".join(f"{x['cross_lov_as']:+.3f}\"" for x in lov)
        elif cid == "ATHEON-ITF-2":
            fo = compute_itf2_full_opposition_holdout(obs_map)
            assert abs(fo["blind_err_as"] - ref["full_opposition_holdout"]["blind_err_as"]) < 0.05
            assert abs(fo["mahalanobis_sigma"] - 2.0) <= 0.05
            extra_note = f" | 2014->2015 330d holdout={fo['blind_err_as']:.2f}\" ({fo['mahalanobis_sigma']:.2f} sigma)"

        print(
            f"\n[{cid}] {len(ch['trks'])} nights, {len(obs_all)} obs | "
            f"a={fit_topo['a_au']:.4f}±{fit_topo['uncertainties_1sigma']['a_au_err']:.4f} AU, "
            f"e={fit_topo['e']:.6f}, q={fit_topo['q_au']:.4f} AU, i={fit_topo['inc_deg']:.4f}°"
        )
        print(
            f"  H_V={fit_topo['H_est']:.2f}±{fit_topo['H_std']:.2f} (D={fit_topo['diam_km_range_p20_p04']} km) | "
            f"RMS topo={fit_topo['rms_as']:.4f}\" vs geo={fit_geo['rms_as']:.4f}\" (dChi2={dchi2_topo:.2f}) | "
            f"e=0 RMS={rms_circ:.2f}\""
        )
        print(f"  LOTO max={max(loto_errs):.2f}\" (all <21\"){extra_note}")
        print(
            f"  2027-Opp ({opp27['date_utc']} 00:00 UTC): RA={opp27['ra_deg']:.3f}°, Dec={opp27['dec_deg']:+.3f}°, "
            f"r={opp27['r_helio_au']:.2f} AU, V={opp27['V_mag_pred']:.2f}, sigma={opp27['sigma_sky_1sigma_as']:.1f}\" | "
            f"500-kyr resonance: {res_str}"
        )

    r_vel = float(np.corrcoef(all_v_obs, all_v_mod)[0, 1])
    med_dv = float(np.median(all_dv))
    assert r_vel > 0.998 and med_dv < 0.10
    print(f"\n=== 21-Night Velocity Coherence: r = +{r_vel:.6f}, median |Delta v| = {med_dv:.4f}\"/hr ===")
    print("ALL INDEPENDENT VERIFICATION ASSERTIONS PASSED 100%!")


if __name__ == "__main__":
    main()
