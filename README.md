# Topocentric N-Body Linkage of Three Uncataloged Trans-Neptunian Objects from the IAU Minor Planet Center Isolated Tracklet File

**Author:** Tianjian Li (李天健) · [ORCID 0009-0002-4332-6564](https://orcid.org/0009-0002-4332-6564) · **ATHEON**  
**Preprint PDF (`v1`):** [`paper/Li_2026_Three_Uncataloged_TNOs_MPC_ITF.pdf`](paper/Li_2026_Three_Uncataloged_TNOs_MPC_ITF.pdf)  
**Zenodo Concept DOI (always latest version):** [`10.5281/zenodo.25476979`](https://doi.org/10.5281/zenodo.25476979) *(v1 archived 2026-12-21 at [`10.5281/zenodo.25476980`](https://doi.org/10.5281/zenodo.25476980))*  
**GitHub Repository:** [`Atheon42/mpc-itf-three-uncataloged-tnos`](https://github.com/Atheon42/mpc-itf-three-uncataloged-tnos)  
**IAU MPC Submission:** Submitted to `/mpcops/submissions/identifications/` (2026-12-21T04:55:20Z, dual `HTTP 200` receipts under `T. Li`) & MPC Helpdesk TNO manual queue (`TNONSHLP-383`)  
**Target Journal:** Prepared for *Research Notes of the AAS (RNAAS)* (reopening January 2027)

---

> **TL;DR:** Applying a heliocentric great-circle and five-body topocentric `REBOUND IAS15` linker to slow tracklets in the **IAU Minor Planet Center (MPC) Isolated Tracklet File (ITF)**, I report **three uncataloged trans-Neptunian objects (TNOs)** totaling **21 tracklets (136 observations)** from **4 m Blanco/DECam (`W84`)** and **8.2 m Subaru (`T09`)**, confirmed unlinked (`136/136 status="I"`) via live MPC `WAMO` queries with zero outer-body matches within $180''$ across $10{,}804$ cataloged orbits:
> 1. **`ATHEON-ITF-1`** — 3-opposition hot classical KBO ($767.9\ \mathrm{d}$; $a = 42.739 \pm 0.005\ \mathrm{AU}$, $q = 38.80 \pm 0.02\ \mathrm{AU}$, $i = 13.7145^\circ \pm 0.0003^\circ$, $H_V = 7.92 \pm 0.27$, $\mathrm{RMS} = 0.101''$);
> 2. **`ATHEON-ITF-2`** — 2-opposition **4:3 Neptune resonant candidate** ($410.0\ \mathrm{d}$; $a = 36.518 \pm 0.006\ \mathrm{AU}$, $q = 29.48 \pm 0.02\ \mathrm{AU}$, $i = 19.4352^\circ \pm 0.0005^\circ$, $H_V = 10.06 \pm 0.33$, $\mathrm{RMS} = 0.144''$; Maunakea diurnal parallax reduces RMS by **$-21\%$**, $\Delta\chi^2 = 27.2$; $41/41$ $3\times$-covariance clones librate over $500\ \mathrm{kyr}$);
> 3. **`ATHEON-ITF-3`** — 12-night high-inclination **3:2 Plutino candidate** near aphelion ($r = 50.551 \pm 0.007\ \mathrm{AU}$, $a = 39.52 \pm 0.03\ \mathrm{AU}$, $i = 25.96^\circ \pm 0.02^\circ$, $H_V = 8.75 \pm 0.30$, $\mathrm{RMS} = 0.135''$; $40/41$ clones librate over $500\ \mathrm{kyr}$).
>
> All 136 verbatim 80-column MPC observations, orbital fits, parallax & $e=0$ controls, 21-night velocity coherence, all-night LOTO blind predictions, and 500-kyr resonant integrations reproduce offline directly from this repository in **~1 minute** (or **~10 seconds** with `--skip-500kyr`).

![Four-panel verification and Ecliptic J2000 orbits of three uncataloged MPC ITF TNOs](figures/Figure_1_itf_three_worlds.png)

---

## Osculating Ecliptic J2000 Orbits & 2027 Recovery Ephemerides

| Object | Site & Arc | $a$ (AU) | $e$ | $q$ (AU) | $i$ (deg) | $H_V$ ($D_{0.20\text{–}0.04}$) | 1D RMS | 500-kyr Resonance | 2027 Opposition (`00:00 UTC`) |
|---|---|---|---|---|---|---|---|---|---|
| **`ATHEON-ITF-1`** | `W84`, 4 nights (21 obs, `767.92 d`) | $42.739 \pm 0.005$ | $0.0923 \pm 0.0005$ | $38.80 \pm 0.02$ | $13.7145 \pm 0.0003$ | $7.92 \pm 0.27$ (`78–174 km`) | $0.101''$ | Hot Classical | `2027-09-27`: $\alpha=2.140^\circ$, $\delta=+2.737^\circ$, $V\approx23.9$, $\sigma=3.4''$ |
| **`ATHEON-ITF-2`** | `T09`, 5 nights (23 obs, `409.97 d`) | $36.518 \pm 0.006$ | $0.1927 \pm 0.0006$ | $29.48 \pm 0.02$ | $19.4352 \pm 0.0005$ | $10.06 \pm 0.33$ (`29–65 km`) | $0.144''$ | **4:3 (`41/41`)** | `2027-11-26`: $\alpha=65.25^\circ$, $\delta=+1.13^\circ$, $V\approx24.8$, $\sigma=104''$ |
| **`ATHEON-ITF-3`** | `T09`, 12 nights (92 obs, `94.76 d`) | $39.52 \pm 0.03$ | $0.293 \pm 0.002$ | $27.94 \pm 0.08$ | $25.96 \pm 0.02$ | $8.75 \pm 0.30$ (`53–118 km`) | $0.135''$ | **3:2 (`40/41`)** | `2027-03-02`: $\alpha=158.65^\circ$, $\delta=+2.84^\circ$, $V\approx25.7$, $\sigma=39''$ |

*Note on coordinate frames in `data/results/itf_three_worlds_summary.json`: Keplerian orbital elements (`a_au`, `e`, `q_au`, `Q_au`, `inc_deg`, `node_deg`, `arg_peri_deg`, `tp_jd`) are explicitly labeled `"elements_frame": "Ecliptic_J2000"`, whereas Cartesian 6D state vectors (`state6`) are explicitly labeled `"state6_frame": "Barycentric_ICRS_J2000"`.*

---

## Verification & Falsification Controls

| Control | Result |
|---|---|
| **Intra-Night Sky-Rate Coherence** | Across all 21 nights, observed $((\mathrm{d}\alpha/\mathrm{d}t)\cos\delta, \mathrm{d}\delta/\mathrm{d}t)$ matches topocentric 5-body predictions with median $\lvert\Delta\mathbf{v}\rvert = 0.09''\ \mathrm{hr}^{-1}$ (**$r = +0.9984$**). |
| **Topocentric Diurnal Parallax vs. Geocentric (`500`)** | Exact geodetic sites (`W84`, `T09`) reduce 1D RMS on all three targets: **`ATHEON-ITF-2` $-21\%$** ($0.181'' \to 0.144''$, **$\Delta\chi^2 = 27.2$**); `ITF-1` $-1.0\%$ ($\Delta\chi^2 = 0.8$); `ITF-3` $-1.5\%$ ($\Delta\chi^2 = 5.5$). |
| **Forced Circular ($e=0$) Negative Control** | 4-parameter circular orbits fail at $\mathrm{RMS} = 12.7''$, $106.2''$, and $3.22''$ (**$\Delta\chi^2 > 10^5$**). |
| **All-Night Leave-One-Tracklet-Out (LOTO)** | **21/21 nights** recover below $21''$: `ITF-1` 351-day holdouts ($5.62''$, $20.45''$) align within $0.5^\circ\text{–}1.0^\circ$ of the 3-night LOV (cross-LOV $-0.10''$, $+0.18''$); `ITF-2` 330-day $2014 \to 2015$ holdout is $12.2''$ ($2.0\sigma$). |
| **External Novelty & Static-Sky Cross-Checks**\* | Live MPC `WAMO` (`136/136 status="I"` on 2026-12-21); zero matches within $180''$ across $10{,}804$ complete JPL SBDB outer orbits ($a \ge 10\ \mathrm{AU}, e < 1$) and $10{,}060$ MPC `Distant.txt` orbits (nearest `2019 QL110`: $183''$ two-body, $274''$ JPL Horizons); zero slow/outer matches within $180''$ in IMCCE `SkyBoT` (7 unrelated foreground MBAs at $56''\text{–}167''$, $17\text{–}39''\ \mathrm{hr}^{-1}$, $r=2.1\text{–}3.6\ \mathrm{AU}$); zero uncataloged or $<10''$ matches forward-propagated across $8.55 \times 10^6$ Rubin `X05` (`2024–2026`) observations (4 cataloged asteroids within $180''$ at $22''\text{–}180''$ along `ITF-1`); DESI LS-DR10 $g,r,i,z$ static co-adds confirm empty sky at $20/21$ midpoints ($\lvert\mathrm{SNR}_{\mathrm{static}}\rvert \le 2.62\sigma$, $17/20 \le 2.5\sigma$; omitting sole red-source appulse `H501201` [$+6.5\sigma$ in $z$, $<0.2''$ closest approach] leaves `ITF-3` unchanged at $\mathrm{RMS}=0.134''$, $a=39.53\ \mathrm{AU}$). |

*\*External archive checks (`WAMO`, `Distant.txt`, `JPL SBDB`, `SkyBoT`, `Rubin X05`, `DESI LS-DR10`, and full 8.93M-line `itf.txt.gz` background FAP counts) require external archive downloads/live API queries and are recorded in `data/results/itf_three_worlds_summary.json` rather than bundled in this lightweight repository.*

---

## One-Command Independent Offline Reproduction

All 136 verbatim 80-column MPC observations are bundled in `data/mpc80/` (`11 KB`), allowing complete offline N-body orbit, parallax, circular-control, velocity-coherence, LOTO, and 500-kyr resonance verification:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# Fast offline check (~10 s, skips 500-kyr WHFast clone integrations):
python scripts/verify_itf_three_worlds.py --skip-500kyr

# Full offline verification including 41-clone 500-kyr WHFast resonances (~60 s):
python scripts/verify_itf_three_worlds.py

# Run permanent scientific integrity & frame regression tests (~1 s):
pytest -q
```

---

## Repository Structure

```text
├── paper/
│   ├── Li_2026_Three_Uncataloged_TNOs_MPC_ITF.pdf            # 2-page preprint PDF (Zenodo v1)
│   └── manuscript_itf_3worlds_rnaas_signed.tex               # AASTeX v6.31 RNAAS LaTeX source
├── figures/
│   ├── Figure_1_itf_three_worlds.png                         # 4-panel publication Figure 1 (220 DPI)
│   ├── atheon_itf_3champions_orbits_and_residuals.png        # Detailed 3-world orbits & residuals overview
│   └── decam_proof_ATHEON_ITF_1.png                          # 4m Blanco DECam archival detections vs DESI LS-DR10
├── data/
│   ├── mpc80/
│   │   ├── ATHEON-ITF-1_mpc80.txt                            # 21 verbatim W84 observations (MPC80)
│   │   ├── ATHEON-ITF-2_mpc80.txt                            # 23 verbatim T09 observations (MPC80)
│   │   └── ATHEON-ITF-3_mpc80.txt                            # 92 verbatim T09 observations (MPC80)
│   └── results/
│       └── itf_three_worlds_summary.json                     # Verified orbital, control, FAP & resonance JSON
├── scripts/
│   └── verify_itf_three_worlds.py                            # Standalone offline 5-body N-body verifier
├── tests/
│   └── test_reproducibility.py                               # Frame, diurnal parallax, SHA-256 & privacy tests
├── CITATION.cff
├── LICENSE
├── NOTICE
└── requirements.txt
```

## Citation

```bibtex
@misc{li_2026_itf_3worlds,
  author       = {Li, Tianjian},
  title        = {{Topocentric N-Body Linkage of Three Uncataloged Trans-Neptunian Objects from the IAU Minor Planet Center Isolated Tracklet File}},
  year         = {2026},
  month        = dec,
  publisher    = {Zenodo},
  version      = {v1},
  doi          = {10.5281/zenodo.25476979},
  url          = {https://doi.org/10.5281/zenodo.25476979}
}
```

---

*© 2026 Tianjian Li (ATHEON · https://atheonyx.com). Original code (`scripts/`, `tests/`) under the MIT License; author preprint (`paper/`), figures (`figures/`), and summary JSON (`data/results/`) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); archival MPC80 observations (`data/mpc80/`) attributed to the IAU Minor Planet Center, CTIO 4 m Blanco/DECam (`W84`), and Subaru Telescope (`T09`).*
