"""README quick-start: steady horseshoe VLM on a rectangular NACA 2412 wing (no GUI)."""

import time

import numpy as np

import pterasoftware as ps

airplane = ps.Airplane(
    wings=[
        ps.Wing(
            wing_cross_sections=[
                ps.WingCrossSection(
                    airfoil=ps.Airfoil(name="naca2412"),
                    num_spanwise_panels=8,
                    control_surface_symmetry_type="asymmetric",
                    spanwise_spacing="cosine",
                ),
                ps.WingCrossSection(
                    airfoil=ps.Airfoil(name="naca2412"),
                    num_spanwise_panels=None,
                    Lp_Wcsp_Lpp=(0, 5, 0),
                    control_surface_symmetry_type="asymmetric",
                ),
            ],
            symmetric=True,
            symmetryNormal_G=(0, 1, 0),
            symmetryPoint_G_Cg=(0, 0, 0),
        ),
    ],
)
problem = ps.SteadyProblem(airplanes=[airplane], operating_point=ps.OperatingPoint())
solver = ps.SteadyHorseshoeVortexLatticeMethodSolver(steady_problem=problem)
t0 = time.time()
solver.run()
dt = time.time() - t0
cf = np.asarray(solver.steady_problem.airplanes[0].forceCoefficients_W)
cm = np.asarray(solver.steady_problem.airplanes[0].momentCoefficients_W_CgP1)
print(f"[quickstart] solve time {dt:.2f} s (includes Numba JIT)")
print(f"[quickstart] forceCoefficients_W  = {np.array2string(cf, precision=4)}")
print(f"[quickstart] momentCoefficients_W = {np.array2string(cm, precision=4)}")
# Wind axes: x = -drag, z = -lift. A cambered wing at the default operating point must
# produce lift and induced drag.
CL, CDi = -cf[2], -cf[0]
ok = np.all(np.isfinite(cf)) and CL > 0.05 and CDi > 0.0
print(f"[quickstart] CL={CL:.4f} CDi={CDi:.5f} -> {'OK' if ok else 'BAD'}")
raise SystemExit(0 if ok else 1)
