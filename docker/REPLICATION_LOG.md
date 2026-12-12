---
venue: RAL
year: 2022
repo: camUrban__PteraSoftware
url: https://github.com/camUrban/PteraSoftware
commit: ccc7c69
paper: "- (not identified: no RA-L 2022 paper is cited in the repository; it cites only the software (Zenodo DOI 10.5281/zenodo.19229119) and a 2021 WashU validation report)"
languages: Python
ros: none
upstream_docker: none
replication_files: Dockerfile, docker/entrypoint.sh, docker/run_demo.sh, docker/run_headless.py, docker/quickstart_steady.py
base_image: python:3.12-slim-bookworm
gpu_required: "no"
data: bundled (UIUC airfoil database; digitised Yeo et al. 2011 experimental pressure/lift data in validation/experimental_data)
demo: README steady horseshoe VLM quick-start; unsteady ring UVLM example headless (plots + render); experimental validation study (flapping test stand of Yeo et al. 2011) with UVLM convergence analysis, simulated vs. experimental lift
run_command: docker build --progress=plain -t osrr/campurban__pterasoftware:demo . && docker run --rm --name osrr_ptera -e NVIDIA_VISIBLE_DEVICES=void -v $PWD/demo_out:/out osrr/campurban__pterasoftware:demo
result: success
result_detail: "quick-start VLM CL 0.598, CDi 0.0111; unsteady UVLM example solved in 12 s with 4 plots + render; validation lift MAE 0.0261 N (published report 0.0291 N), exp. RMS 0.0717 N vs sim 0.0878 N, convergence re-run from scratch (33.5 min) picks the same case as the tracked cache; unittest 2897 tests OK; RESULT: PASS"
fixes: none in upstream code; Xvfb + Mesa + libxcursor1 for PyVista off-screen rendering; ps.draw/ps.animate forced to testing=True and plt.show no-op (same wrapper as upstream scripts/regenerate_example_outputs.py); README snippet uses solver.steady_problem.airplanes (solver.airplanes is private)
image_size: 1.78 GB
build_minutes: 2
work_minutes: 110
date: "2026-12-12"
---

## Summary

Ptera Software is a pure-Python (NumPy/SciPy/Numba) package of steady vortex lattice
methods and an unsteady ring vortex lattice method (UVLM) for flapping-wing flight,
with aeroelastic and MuJoCo free-flight extensions. It is CPU only: no GPU, no ROS, no
neural networks. A `python:3.12-slim` image with the pinned `requirements.txt` builds in
about 1 minute. The default `docker run` runs three things: the README quick-start
(steady VLM), the static-geometry UVLM example (headless), and the repository's
experimental validation study (`validation/validation_study.py`, a flapping-wing test
stand from Yeo et al. 2011). The validation run gives a lift mean absolute error of
**0.0261 N**. The validation report bundled with the repository gives 0.0291 N. All 2897
upstream unit and integration tests pass (`DEMO_TESTS=1`).

**Paper identification.** The OSRR index has no paper for this repository. The
repository was listed in `RAL/2022/repos/urls.txt`, but it is missing from the current
`RAL_2022_code_available.csv`, so the abstract that matched could not be traced. The
README, `CITATION.cff` and the docs cite only the software itself (Zenodo concept DOI
10.5281/zenodo.19229119) and `validation/validation_paper.pdf`. That PDF is a 2021
independent-study report by C. Urban and R. K. Agarwal (Washington University in St.
Louis), not an RA-L article. A web search found no RA-L 2022 paper by these authors. The
RA-L 2022 Xplore export has flapping-wing papers that might use the software (for example
"Optimum Design of a Novel Bio-Inspired Bat Robot", 10.1109/LRA.2022.3146536). None of
their abstracts names Ptera Software or a vortex lattice method. **The RA-L 2022 paper
could not be confirmed.** The replication therefore covers the software's own
experimental validation, which is the closest thing to a paper result in the repository.

## Repository

- HEAD `ccc7c69` (2026-12-06, "Regenerate outputs and document API rules (#364)"). It is a single-commit shallow clone of a repository that is still active (v5.1.0, Python 3.11 to 3.15).
- `pterasoftware/`: geometry, movements, problems, and six solvers (steady horseshoe VLM, steady ring VLM, UVLM, coupled, aeroelastic, free-flight with MuJoCo). It also has convergence and trim analysis, output functions (PyVista/Matplotlib) and `.psz` serialisation. The induced-velocity kernels are Numba-jitted.
- `examples/` (17 scripts), `tests/` (unit + integration, unittest), `validation/` (study script, digitised experimental CSVs, convergence cache, report PDF), `tutorials/`.
- There is no upstream Dockerfile.

## Steps

1. I read the README, CI workflow, the contributor notes and `validation/validation_study.py`. CI runs `python -m unittest discover -s tests` under a headless display. The example scripts call `ps.draw`/`ps.animate`, which wait for a key press. Upstream's `scripts/regenerate_example_outputs.py` gets around this by wrapping them with `testing=True` and patching `plt.show`. I reused that approach in `docker/run_headless.py`.
2. Dockerfile: `python:3.12-slim-bookworm`, Xvfb + Mesa GL/EGL, `pip install -r requirements.txt` (numba 0.68, numpy 2.5.2, scipy 1.18.1, pyvista 0.49, mujoco 3.13), then `pip install --no-deps -e .`. The build succeeded on the first try (about 1 min).
3. First run: my quick-start script failed with `AttributeError: 'SteadyHorseshoeVortexLatticeMethodSolver' object has no attribute 'airplanes'` (that attribute is now private). I switched to `solver.steady_problem.airplanes[0]`. VTK printed `Failed to load Xcursor library`, so I added `libxcursor1`. The UVLM example and the validation (with the tracked cache) already worked.
4. Second run with `DEMO_NOCACHE=1 DEMO_TESTS=1`. This deletes the tracked `validation_convergence_cache.json`, so the convergence study re-runs every simulation: about 100 UVLM solves, prescribed and free wake, 1 to 4 cycles, 6 to 10 chordwise panels, aspect ratio 4 to 2. It took 33.5 min on 16 cores. It converged to the same case as the cache (prescribed wake, 2 cycles, aspect ratio 4, 8 chordwise panels) and gave the same lift MAE. Then the full unittest suite ran: 2897 tests, OK, 406 s. Overall RESULT: PASS.
5. I filtered the tqdm progress bars out of the printed log tails and rebuilt. The final default run gave PASS in about 40 s.

## Result

Default run:

```
========== [demo] 1/3 quick-start steady horseshoe VLM ==========
[quickstart] solve time 2.69 s (includes Numba JIT)
[quickstart] forceCoefficients_W  = [-1.1090e-02  2.5478e-19 -5.9752e-01]
[quickstart] momentCoefficients_W = [-3.4345e-17 -2.0091e-01  5.0771e-18]
[quickstart] CL=0.5975 CDi=0.01109 -> OK
========== [demo] 2/3 unsteady ring UVLM example (static geometry) ==========
[demo] unsteady example exit=0 in 12 s; outputs: plots: example_airplane_force_coefficients.png example_airplane_forces.png example_airplane_moment_coefficients.png example_airplane_moments.png  renders: draw.webp
========== [demo] 3/3 experimental validation study (Yeo et al. 2011 flapping test stand) ==========
Simulated Lift RMS: 0.0878 N
Experimental Lift RMS: 0.0717 N
Lift RMS Absolute Percent Error: 22.4%
Lift Mean Absolute Error: 0.0261 N
[demo] validation lift MAE = 0.0261 N (published 0.0291 N, threshold 0.04 N) -> OK
[demo] RESULT: PASS
```

Full run from scratch (`DEMO_NOCACHE=1 DEMO_TESTS=1`):

```
INFO |convergence |The analysis found a converged case:
INFO |convergence |  Wake type: prescribed
INFO |convergence |  Cycles: 2
INFO |convergence |  Panel aspect ratio: 4
INFO |convergence |  Chordwise Panels: 8
INFO |convergence |Convergence analysis completed in 33 min and 30.9 s
Lift Mean Absolute Error: 0.0261 N
Ran 2897 tests in 405.649s
OK
[demo] RESULT: PASS
```

The run writes `lift_validation.pdf`, `draw.webp`, the unsteady example's plots and render, and the logs to `/out`.

## How to reproduce

```bash
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/camUrban__PteraSoftware.git
cd camUrban__PteraSoftware
docker build --progress=plain -t osrr/campurban__pterasoftware:demo .
mkdir -p demo_out
docker run --rm --name osrr_ptera -v "$PWD/demo_out:/out" osrr/campurban__pterasoftware:demo
# full convergence study from scratch (~35 min on 16 cores) + upstream test suite (~7 min):
docker run --rm --name osrr_ptera -e DEMO_NOCACHE=1 -e DEMO_TESTS=1 -v "$PWD/demo_out:/out" osrr/campurban__pterasoftware:demo
```

On a host whose default Docker runtime is `nvidia`, add `-e NVIDIA_VISIBLE_DEVICES=void`. No GPU is used. `DEMO_SKIP_ANIMATE=0` also renders the animated WebPs.

## Limitations / notes

- The specific RA-L 2022 paper could not be identified (see Summary). The demo shows the software's own experimental validation, not a figure from an RA-L article.
- The validation reference is the bundled 2021 report (MAE 0.0291 N, experimental RMS 0.0717 N). The current code gives 0.0261 N. The solver has changed a lot since then (v1 to v5.1), so exact equality is not expected. The demo passes if the MAE is at most 0.04 N (`DEMO_MAE_MAX`).
- The default run uses the tracked convergence cache, so it skips the sweep but still re-runs the converged UVLM case. The cache-free run reproduces the same converged case.
- The aeroelastic and free-flight (MuJoCo) solvers are covered only by the unit/integration tests, not by the demo scripts.
- The repository is at HEAD from December 2026, not at a 2022 state. No 2022 tag was used.
