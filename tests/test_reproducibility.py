# Copyright (c) 2026 Tianjian Li (ATHEON) · Licensed under the MIT License
"""Clean-room reproducibility & scientific integrity tests for ATHEON-ITF-1/2/3."""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
import re
import sys

from astropy.coordinates import BarycentricMeanEcliptic, CartesianDifferential, CartesianRepresentation, ICRS, get_body_barycentric_posvel
from astropy.time import Time
import astropy.units as u
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from verify_itf_three_worlds import (  # noqa: E402
    GM_SUN_AU3_D2,
    OBLIQUITY_J2000_DEG,
    filter_color_to_johnson_v,
    fit_rebound_orbit,
    load_mpc80_observations,
    state6_to_ecliptic_elements,
)


def test_ecliptic_j2000_frame_and_astropy_parity() -> None:
    """Verify state6 (Barycentric ICRS J2000) transforms cleanly to Ecliptic J2000 inclinations."""
    eps = math.radians(OBLIQUITY_J2000_DEG)
    r0 = 40.0
    v0 = math.sqrt(GM_SUN_AU3_D2 / r0)
    el = state6_to_ecliptic_elements(
        np.array([r0, 0.0, 0.0, 0.0, v0 * math.cos(eps), v0 * math.sin(eps)]),
        (np.zeros(3), np.zeros(3)),
        2459000.5,
    )
    assert abs(el["inc_deg"]) < 1e-6

    champs = json.loads((ROOT / "data" / "results" / "itf_three_worlds_summary.json").read_text())
    for c in champs:
        assert c["fit"]["elements_frame"] == "Ecliptic_J2000"
        assert c["fit"]["state6_frame"] == "Barycentric_ICRS_J2000"
        st = np.asarray(c["fit"]["state6"], dtype=np.float64)
        t0 = Time(c["fit"]["t0_jd"], format="jd", scale="tdb")
        ps, vs = get_body_barycentric_posvel("sun", t0)
        dr = (st[:3] - ps.xyz.to(u.au).value) * u.au
        dv = (st[3:] - vs.xyz.to(u.au / u.day).value) * (u.au / u.day)
        c_ecl = ICRS(CartesianRepresentation(dr, differentials=CartesianDifferential(dv))).transform_to(
            BarycentricMeanEcliptic(equinox="J2000")
        )
        rv = c_ecl.cartesian.xyz.to(u.au).value
        vv = c_ecl.cartesian.differentials["s"].d_xyz.to(u.au / u.day).value
        h = np.cross(rv, vv)
        inc_ast = math.degrees(math.acos(h[2] / np.linalg.norm(h)))
        assert abs(inc_ast - c["fit"]["inc_deg"]) < 0.02


def test_subaru_diurnal_parallax_reduces_itf2_rms() -> None:
    """Maunakea (T09) topocentric diurnal parallax reduces ATHEON-ITF-2 1D RMS by >18%."""
    obs_map = load_mpc80_observations(ROOT / "data" / "mpc80" / "ATHEON-ITF-2_mpc80.txt")
    obs = sorted([o for v in obs_map.values() for o in v], key=lambda x: x["jd"])
    assert len(obs) == 23
    fit_geo = fit_rebound_orbit(obs, d_init_au=30.0, topocentric=False)
    fit_topo = fit_rebound_orbit(obs, d_init_au=30.0, topocentric=True)
    assert fit_geo["rms_as"] > 0.175
    assert fit_topo["rms_as"] < 0.150
    assert fit_topo["rms_as"] <= 0.82 * fit_geo["rms_as"]


def test_mpc80_sha256_color_transform_and_metadata_privacy() -> None:
    """Verify all 136 MPC80 lines, SHA-256 hashes, color transforms, CC BY 4.0 PNG/PDF metadata, and zero privacy leaks."""
    assert filter_color_to_johnson_v(25.0, "z") == 25.75
    assert filter_color_to_johnson_v(25.0, "g1") == 24.50

    champs = json.loads((ROOT / "data" / "results" / "itf_three_worlds_summary.json").read_text())
    total_obs = 0
    for c in champs:
        p = ROOT / "data" / "mpc80" / c["mpc80_file"]
        lines = [ln for ln in p.read_text(encoding="ascii").splitlines() if ln.strip()]
        assert all(len(ln) == 80 for ln in lines)
        assert len(lines) == c["n_obs"]
        assert hashlib.sha256(p.read_bytes()).hexdigest() == c["mpc80_sha256"]
        total_obs += len(lines)
    assert total_obs == 136

    pdf_b = (ROOT / "paper" / "Li_2026_Three_Uncataloged_TNOs_MPC_ITF.pdf").read_bytes()
    assert len(re.findall(rb"/Type\s*/Page\b", pdf_b)) == 2
    assert b"/Author (Tianjian Li)" in pdf_b
    assert b"/Rights (CC BY 4.0)" in pdf_b

    for fn in ("Figure_1_itf_three_worlds.png", "atheon_itf_3champions_orbits_and_residuals.png", "decam_proof_ATHEON_ITF_1.png"):
        info = Image.open(ROOT / "figures" / fn).info
        assert "CC BY 4.0" in info.get("Copyright", "")

    host_path_re = re.compile(r"/(?:Users|home)/[A-Za-z0-9._-]+/")
    email_re = re.compile(r"[A-Za-z0-9._%+-]+@(?!example\.com)[A-Za-z0-9.-]+\.[A-Za-z]{2,}", re.I)
    for fn in ("Figure_1_itf_three_worlds.png", "atheon_itf_3champions_orbits_and_residuals.png", "decam_proof_ATHEON_ITF_1.png"):
        info_s = json.dumps(Image.open(ROOT / "figures" / fn).info)
        assert not host_path_re.search(info_s) and not email_re.search(info_s)
    pdf_txt = pdf_b.decode("latin1", errors="ignore")
    assert not host_path_re.search(pdf_txt) and not email_re.search(pdf_txt)
    for p in ROOT.rglob("*"):
        if p.is_file() and p.suffix in {".md", ".tex", ".json", ".py", ".txt", ".cff", ""}:
            if ".git" in p.parts:
                continue
            txt = p.read_text(encoding="utf-8", errors="ignore")
            assert not host_path_re.search(txt), f"Absolute host path found in {p.relative_to(ROOT)}"
            assert not email_re.search(txt), f"Personal email found in {p.relative_to(ROOT)}"
