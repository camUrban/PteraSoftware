# Ptera Software (camUrban/PteraSoftware): steady VLM / unsteady ring UVLM solvers for
# flapping-wing flight, in a headless CPU-only container (OSRR replication).
#
# Build:
#   docker build --progress=plain -t osrr/campurban__pterasoftware:demo .
# Demo (headless, self-terminating; prints "[demo] RESULT: PASS|FAIL"):
#   docker run --rm --name osrr_ptera -e NVIDIA_VISIBLE_DEVICES=void \
#       -v "$PWD/demo_out:/out" osrr/campurban__pterasoftware:demo
#   1. quick-start steady horseshoe VLM (README snippet) -> CL/CDi/Cm
#   2. unsteady ring UVLM example (examples/unsteady_ring_vortex_lattice_method_solver_static.py, no GUI)
#   3. validation/validation_study.py: flapping test stand of Yeo et al. 2011, simulated lift
#      vs. digitised experimental lift; checks the lift MAE against the published report
#      (validation/validation_paper.pdf: MAE 0.0291 N, experimental RMS 0.0717 N)
#   Artifacts (lift_validation.pdf, draw.webp, logs) are copied to /out if mounted.
# Options: DEMO_TESTS=1 also runs the upstream unittest suite (python -m unittest discover -s tests);
#          DEMO_NOCACHE=1 ignores the tracked convergence cache and re-runs the whole convergence study (slow).
# Other: docker run --rm -it -e NVIDIA_VISIBLE_DEVICES=void osrr/campurban__pterasoftware:demo bash
FROM python:3.12-slim-bookworm

ENV DEBIAN_FRONTEND=noninteractive PYTHONUNBUFFERED=1 MPLBACKEND=Agg
# Xvfb + Mesa so PyVista/VTK can render off-screen (ps.draw / ps.animate save WebP files).
RUN apt-get update && apt-get install -y --no-install-recommends \
        xvfb xauth libgl1 libglx-mesa0 libegl1 libxrender1 libxext6 libxcursor1 libsm6 libgomp1 git \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /opt/PteraSoftware
COPY requirements.txt requirements_min.txt ./
RUN pip install --no-cache-dir -r requirements.txt
COPY . .
RUN pip install --no-cache-dir --no-deps -e . \
    && python -c "import pterasoftware as ps; print('pterasoftware', ps.__version__ if hasattr(ps, '__version__') else '')"

ENTRYPOINT ["/opt/PteraSoftware/docker/entrypoint.sh"]
CMD ["/opt/PteraSoftware/docker/run_demo.sh"]
