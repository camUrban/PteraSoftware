"""This is a testing case for the UnsteadyRingVortexLatticeMethodSolver at zero speed.

The case is an Airplane whose Wing's tips flap, pitch, and sweep while its CG is at
rest, so the only flow is the flow that the Wing's own motion and wake induce. This
module tests that the solver runs to completion with a free wake without raising any
RuntimeWarnings, that the resulting loads are finite and nonzero, and that every load
coefficient is NaN, since the freestream dynamic pressure that normalizes the
coefficients is 0.0.
"""

import unittest
import warnings

import numpy as np

import pterasoftware as ps
from tests.integration.fixtures import solver_fixtures


class TestUnsteadyRingVortexLatticeMethodZeroSpeed(unittest.TestCase):
    """This is a class for testing the UnsteadyRingVortexLatticeMethodSolver on variable
    geometry at zero speed."""

    solver: ps.UnsteadyRingVortexLatticeMethodSolver

    @classmethod
    def setUpClass(cls) -> None:
        """This method sets up the test by running the zero speed simulation once.

        The run turns RuntimeWarnings into errors, so it also checks that normalizing
        the loads by a freestream dynamic pressure of 0.0 never divides by zero.

        :return: None
        """
        cls.solver = solver_fixtures.make_unsteady_ring_vortex_lattice_method_validation_solver_with_variable_geometry(
            zero_speed=True
        )

        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            cls.solver.run(prescribed_wake=False, show_progress=False)

    def test_every_time_step_has_zero_speed(self) -> None:
        """This method tests that every time step's OperatingPoint has zero speed and a
        freestream dynamic pressure of 0.0.

        :return: None
        """
        for steady_problem in self.solver.steady_problems:
            self.assertEqual(steady_problem.operating_point.vCg__E, 0.0)
            self.assertEqual(steady_problem.operating_point.qInf__E, 0.0)

    def test_run_produces_finite_nonzero_loads(self) -> None:
        """This method tests that every time step's loads are finite, and that the
        Wing's motion produces nonzero loads without any freestream.

        :return: None
        """
        forces_W = np.array(
            [
                steady_problem.airplanes[0].forces_W
                for steady_problem in self.solver.steady_problems
            ]
        )
        moments_W_Cg = np.array(
            [
                steady_problem.airplanes[0].moments_W_Cg
                for steady_problem in self.solver.steady_problems
            ]
        )

        self.assertEqual(len(forces_W), self.solver.unsteady_problem.num_steps)

        self.assertTrue(np.all(np.isfinite(forces_W)))
        self.assertTrue(np.all(np.isfinite(moments_W_Cg)))
        self.assertGreater(float(np.max(np.abs(forces_W))), 0.0)

    def test_load_coefficients_are_nan(self) -> None:
        """This method tests that every time step's load coefficients are NaN.

        :return: None
        """
        for steady_problem in self.solver.steady_problems:
            airplane = steady_problem.airplanes[0]
            assert airplane.forceCoefficients_W is not None
            assert airplane.momentCoefficients_W_Cg is not None

            self.assertTrue(np.all(np.isnan(airplane.forceCoefficients_W)))
            self.assertTrue(np.all(np.isnan(airplane.momentCoefficients_W_Cg)))

    def test_final_mean_loads_are_finite_and_coefficients_are_nan(self) -> None:
        """This method tests that the final cycle-averaged loads are finite and that the
        final cycle-averaged load coefficients are NaN.

        :return: None
        """
        unsteady_problem = self.solver.unsteady_problem

        self.assertTrue(np.all(np.isfinite(unsteady_problem.finalMeanForces_W[0])))
        self.assertTrue(np.all(np.isfinite(unsteady_problem.finalMeanMoments_W_Cg[0])))
        self.assertTrue(
            np.all(np.isnan(unsteady_problem.finalMeanForceCoefficients_W[0]))
        )
        self.assertTrue(
            np.all(np.isnan(unsteady_problem.finalMeanMomentCoefficients_W_Cg[0]))
        )
