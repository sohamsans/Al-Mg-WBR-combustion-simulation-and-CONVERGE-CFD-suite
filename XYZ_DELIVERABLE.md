# XYZ Deliverable — Al-Mg WBR Combustion & CONVERGE CFD Suite

- **Project Title:** Hydro-Reactive Combustion & BATES Grain Internal Ballistics Simulation Suite (Al-Mg WBR)
- **Category:** Propulsion
- **Verified Links:**
  - GitHub: https://github.com/sohamsans/Al-Mg-WBR-combustion-simulation-and-CONVERGE-CFD-suite
  - Live Netlify URL: None (Desktop/CLI Python & CONVERGE CFD Suite)
- **Verified Tech Stack:** Python 3.12, RocketCEA, NumPy, SciPy, Matplotlib, PyInstaller, pytest, CONVERGE CFD boundary exporter
- **Hard Verified Metrics:**
  - `pytest` suite: `5 passed in 9.26s` (`d:\CEA`)
  - Parametric expulsion & slag optimization sweep: `200` operating points evaluated (`optimize_expulsion.py` -> `expulsion_optimization_results.csv` & `docs/plots/expulsion_optimization_map.png`), with `0 / 200` points meeting the strict `>= 90%` expulsion efficiency threshold in the default sweep.
- **Google XYZ Resume Bullets:**
  - **Option A (Aerospace/Core Focus):** Modeled Al-Mg water-breathing ramjet primary combustion and BATES internal ballistics across 200 operating points, using RocketCEA equilibrium and 1D Lagrangian droplet kinetics.
  - **Option B (Software/Systems Focus):** Built an automated Python propulsion solver and CONVERGE CFD boundary exporter with 5/5 passing tests, generating `converge_thermo.dat` and `converge_inflow_mass_flux.dat`.
- **Portfolio Card Summary (sohamsans.in):**
  Physics-based simulation suite for Al-Mg water-breathing ramjet (WBR) primary combustion, metallic fuel expulsion efficiency, slag deposition, and BATES grain internal ballistics. Couples NASA CEA thermochemical equilibrium with 1D Lagrangian droplet kinetics and automated 3D CONVERGE CFD boundary exports.
  - Badges: `RocketCEA` · `BATES Ballistics` · `CONVERGE CFD`
- **NDA / Accuracy Flags:**
  - All results are numerical/computational simulations (no hot-fire hardware test data in this repo).
  - Default 200-point sweep in `optimize_expulsion.py` yielded `0 / 200` points `>= 90%` expulsion efficiency; wider parameter bounds or chamber-length adjustments are required for `>= 90%` regime.

## Simulation Results

![Al-Mg WBR BATES Internal Ballistics](docs/plots/cea_bates_ballistics.png)

