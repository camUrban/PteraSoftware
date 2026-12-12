"""This module contains classes to test UnsteadyRingVortexLatticeMethodSolvers."""

import unittest
from types import SimpleNamespace
from typing import Any
from unittest.mock import patch

import numpy as np

import pterasoftware as ps
from tests.unit.fixtures import problem_fixtures, solver_fixtures


class TestUnsteadyRingVortexLatticeMethodSolver(unittest.TestCase):
    """This is a class with functions to test UnsteadyRingVortexLatticeMethodSolvers."""

    def test_initialization_accepts_unsteady_problem(self) -> None:
        """Test that initialization accepts an UnsteadyProblem."""
        solver = solver_fixtures.make_unsteady_ring_solver_fixture()
        self.assertIsInstance(
            solver,
            ps.UnsteadyRingVortexLatticeMethodSolver,
        )

    def test_initialization_rejects_coupled_unsteady_problem(self) -> None:
        """Test that initialization on the base solver raises TypeError for a
        CoupledUnsteadyProblem, while still allowing the coupled subclass to pass one
        through super()."""
        coupled_problem = problem_fixtures.make_basic_coupled_unsteady_problem_fixture()
        with self.assertRaises(TypeError):
            ps.UnsteadyRingVortexLatticeMethodSolver(unsteady_problem=coupled_problem)

    def test_initialization_rejects_non_problem_types(self) -> None:
        """Test that initialization raises TypeError for non-problem inputs."""
        invalid_inputs: list[Any] = [
            None,
            "not_a_problem",
            123,
            [1, 2, 3],
            {"key": "value"},
        ]
        for invalid in invalid_inputs:
            with self.subTest(invalid=invalid):
                with self.assertRaises(TypeError):
                    ps.UnsteadyRingVortexLatticeMethodSolver(unsteady_problem=invalid)

    def test_initialization_rejects_non_zero_body_rates(self) -> None:
        """Test that initialization raises when any per-step operating point carries a
        non-zero body angular velocity, which the base solver does not model."""
        rotating_problem = (
            problem_fixtures.make_with_body_rates_unsteady_problem_fixture()
        )
        with self.assertRaises(ValueError):
            ps.UnsteadyRingVortexLatticeMethodSolver(unsteady_problem=rotating_problem)

    def test_unsteady_problem_is_read_only(self) -> None:
        """Test that the unsteady_problem property cannot be reassigned."""
        solver = solver_fixtures.make_unsteady_ring_solver_fixture()
        with self.assertRaises(AttributeError):
            setattr(solver, "unsteady_problem", solver.unsteady_problem)

    def test_steady_problems_is_read_only(self) -> None:
        """Test that the steady_problems property cannot be reassigned, since it is a
        read-only view of the UnsteadyProblem's SteadyProblems.

        The property is defined on this base solver and inherited by every coupled
        subclass.
        """
        solver = solver_fixtures.make_unsteady_ring_solver_fixture()
        with self.assertRaises(AttributeError):
            setattr(solver, "steady_problems", ())

    def test_prescribed_wake_raises_before_run(self) -> None:
        """Test that reading prescribed_wake before run raises a RuntimeError."""
        solver = solver_fixtures.make_unsteady_ring_solver_fixture()
        with self.assertRaises(RuntimeError):
            _ = solver.prescribed_wake

    def test_prescribed_wake_is_read_only(self) -> None:
        """Test that the prescribed_wake property cannot be reassigned."""
        solver = solver_fixtures.make_unsteady_ring_solver_fixture()
        with self.assertRaises(AttributeError):
            setattr(solver, "prescribed_wake", True)

    def test_force_method_raises_before_run(self) -> None:
        """Test that reading force_method before run raises a RuntimeError."""
        solver = solver_fixtures.make_unsteady_ring_solver_fixture()
        with self.assertRaises(RuntimeError):
            _ = solver.force_method

    def test_force_method_is_read_only(self) -> None:
        """Test that the force_method property cannot be reassigned."""
        solver = solver_fixtures.make_unsteady_ring_solver_fixture()
        with self.assertRaises(AttributeError):
            setattr(solver, "force_method", "joukowski")

    def test_ran_is_false_before_run(self) -> None:
        """Test that ran is False before run has been called."""
        solver = solver_fixtures.make_unsteady_ring_solver_fixture()
        self.assertFalse(solver.ran)

    def test_ran_is_read_only(self) -> None:
        """Test that the ran property cannot be reassigned."""
        solver = solver_fixtures.make_unsteady_ring_solver_fixture()
        with self.assertRaises(AttributeError):
            setattr(solver, "ran", True)

    def test_run_rejects_invalid_force_method_strings(self) -> None:
        """Test that run raises ValueError for invalid force_method strings."""
        solver = solver_fixtures.make_unsteady_ring_solver_fixture()
        invalid_values = ["invalid", "JOUKOWSKI", "Katz", "Pressure", "both", ""]
        for invalid in invalid_values:
            with self.subTest(invalid=invalid):
                with self.assertRaises(ValueError):
                    solver.run(force_method=invalid, show_progress=False)

    def test_run_rejects_non_string_force_methods(self) -> None:
        """Test that run raises TypeError for non-string force_method values."""
        solver = solver_fixtures.make_unsteady_ring_solver_fixture()
        invalid_types: list[Any] = [
            123,
            1.0,
            None,
            True,
            ["joukowski"],
            {"method": "joukowski"},
        ]
        for invalid in invalid_types:
            with self.subTest(invalid=invalid):
                with self.assertRaises(TypeError):
                    solver.run(force_method=invalid, show_progress=False)

    def test_run_rejects_prescribed_wake_at_zero_speed(self) -> None:
        """Test that run raises ValueError for a prescribed wake when a time step's
        operating point has a vCg__E of 0.0, where there is no freestream to move the
        wake."""
        solver = ps.UnsteadyRingVortexLatticeMethodSolver(
            unsteady_problem=problem_fixtures.make_zero_speed_unsteady_problem_fixture()
        )
        with self.assertRaises(ValueError):
            solver.run(prescribed_wake=True, show_progress=False)


class TestUnsteadyRingVortexLatticeMethodSolverWakeCoreRadii(unittest.TestCase):
    """Tests that each wake ring vortex keeps the initial core radius it was shed with,
    rather than taking the current step's Wing's value."""

    def setUp(self) -> None:
        """Solve an unsteady problem whose Wing's standard mean chord changes every time
        step."""
        self.problem = problem_fixtures.make_pitching_tip_unsteady_problem_fixture()
        self.solver = ps.UnsteadyRingVortexLatticeMethodSolver(
            unsteady_problem=self.problem
        )

        # A simulation shorter than one LCM period logs a warning. It is expected here,
        # so capture it to keep it out of the test output.
        with self.assertLogs(
            "pterasoftware.unsteady_ring_vortex_lattice_method", level="WARNING"
        ):
            self.solver.run(show_progress=False)

        # The per step initial core radii that _collapse_geometry assigns to each Wing's
        # trailing edge back legs. The fixture has one Wing per step.
        self.step_r_c0s = []
        for steady_problem in self.problem.steady_problems:
            wing = steady_problem.airplanes[0].wings[0]
            assert wing.standard_mean_chord is not None
            self.step_r_c0s.append(0.03 * wing.standard_mean_chord)

        wing = self.problem.steady_problems[0].airplanes[0].wings[0]
        assert wing.num_spanwise_panels is not None
        self.num_spanwise_panels = wing.num_spanwise_panels

    def test_fixture_chord_changes_every_step(self) -> None:
        """Test that the fixture gives every step a distinct initial core radius, so the
        other tests in this class can tell a frozen value from a recomputed one."""
        self.assertEqual(len(set(self.step_r_c0s)), self.solver._num_steps)

    def test_wake_rows_keep_shedding_steps_core_radii(self) -> None:
        """Test that row c of step s's wake (0-based, newest first) holds the initial
        core radius of the Wing at step s - 1 - c, which shed it."""
        for step in range(1, self.solver._num_steps):
            step_r_c0s = self.solver._list_wake_r_c0s[step]
            self.assertEqual(step_r_c0s.shape, (step * self.num_spanwise_panels,))
            for row in range(step):
                start = row * self.num_spanwise_panels
                end = start + self.num_spanwise_panels
                with self.subTest(step=step, row=row):
                    np.testing.assert_allclose(
                        step_r_c0s[start:end],
                        self.step_r_c0s[step - 1 - row],
                    )

    def test_current_wake_core_radii_match_final_step_list(self) -> None:
        """Test that the current wake core radius array after run holds the final step's
        per step list values on all four legs of every wake ring vortex."""
        final_step = self.solver._num_steps - 1
        expected = np.repeat(
            self.solver._list_wake_r_c0s[final_step][:, np.newaxis], 4, axis=1
        )
        np.testing.assert_array_equal(self.solver._current_wake_r_c0s, expected)


class TestUnsteadyRingVortexLatticeMethodSolverHookDefaults(unittest.TestCase):
    """Tests for the default implementations of the three solver extension hooks added
    to support coupled subclasses: _initialize_step_vortices,
    _reinitialize_step_arrays_hook, and _update_next_step_hook."""

    def setUp(self) -> None:
        """Set up a fresh solver for each hook-default test."""
        self.solver = solver_fixtures.make_unsteady_ring_solver_fixture()

    def test_initialize_step_vortices_initializes_all_on_step_zero(self) -> None:
        """Test that the default _initialize_step_vortices initializes bound vortices
        for all steps when called with step == 0."""
        with patch.object(
            type(self.solver), "_initialize_panel_vortices", autospec=True
        ) as mock_init:
            self.solver._initialize_step_vortices(0)
        mock_init.assert_called_once_with(self.solver)

    def test_initialize_step_vortices_is_noop_for_later_steps(self) -> None:
        """Test that the default _initialize_step_vortices is a no-op for any step
        greater than 0."""
        later_steps = [1, 2, self.solver._num_steps - 1]
        with patch.object(
            type(self.solver), "_initialize_panel_vortices", autospec=True
        ) as mock_init:
            for step in later_steps:
                self.solver._initialize_step_vortices(step)
        mock_init.assert_not_called()

    def test_reinitialize_step_arrays_hook_default_is_noop(self) -> None:
        """Test that the default _reinitialize_step_arrays_hook is a no-op."""
        self.solver._reinitialize_step_arrays_hook()

    def test_update_next_step_hook_default_is_noop(self) -> None:
        """Test that the default _update_next_step_hook is a no-op for all steps."""
        for step in [0, 1, self.solver._num_steps - 1]:
            with self.subTest(step=step):
                self.solver._update_next_step_hook(step)

    def test_models_body_rates_default_is_false(self) -> None:
        """Test that the base solver does not model body rates by default."""
        self.assertFalse(self.solver._models_body_rates)

    def test_current_omegas_default_is_zero(self) -> None:
        """Test that the default _currentOmegasRad_GP1__E returns a zero vector, so the
        base solver contributes no body-rotation velocity."""
        omegasRad_GP1__E = self.solver._currentOmegasRad_GP1__E()
        np.testing.assert_array_equal(omegasRad_GP1__E, np.zeros(3))

    def test_apply_body_rate_without_rotation_is_noop(self) -> None:
        """Test that _apply_body_rate returns the base velocities unchanged when the
        solver models no body rotation."""
        points = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])
        base_velocity = np.array([[7.0, 8.0, 9.0], [10.0, 11.0, 12.0]])
        self.assertIs(
            self.solver._apply_body_rate(points, base_velocity), base_velocity
        )


class TestUnsteadyRingVortexLatticeMethodSolverFinalizeLoads(unittest.TestCase):
    """Tests that _finalize_loads computes the mean loads and load coefficients of
    variable geometry cases with the trapezoidal rule, by feeding it load histories
    whose trapezoidal rule averages have closed form values."""

    # Each row names an Airplane attribute that holds a load quantity at each time step,
    # followed by the UnsteadyProblem tuple that receives its final mean value.
    _LOAD_NAMES = (
        ("forces_W", "finalMeanForces_W"),
        ("forceCoefficients_W", "finalMeanForceCoefficients_W"),
        ("forces_G", "finalMeanForces_G"),
        ("forceCoefficients_G", "finalMeanForceCoefficients_G"),
        ("moments_G_Cg", "finalMeanMoments_G_Cg"),
        ("momentCoefficients_G_Cg", "finalMeanMomentCoefficients_G_Cg"),
        ("moments_W_Cg", "finalMeanMoments_W_Cg"),
        ("momentCoefficients_W_Cg", "finalMeanMomentCoefficients_W_Cg"),
    )

    _LOGGER_NAME = "pterasoftware.unsteady_ring_vortex_lattice_method"

    def setUp(self) -> None:
        """Set up a fresh solver whose Movement has variable geometry, which is the case
        that averages the loads over the final cycle."""
        self.solver = solver_fixtures.make_unsteady_ring_solver_fixture()
        self.unsteady_problem = self.solver.unsteady_problem
        self.assertFalse(self.unsteady_problem.movement._static)

    def _finalize_with_histories(
        self, histories: np.ndarray, intervals_per_lcm_period: float | None = None
    ) -> None:
        """Runs _finalize_loads with an averaging window that holds the given load
        histories.

        Every load quantity of an Airplane gets that Airplane's history, scaled by one
        more than the quantity's row index in _LOAD_NAMES, so that a mix up between load
        quantities changes the results.

        :param histories: A (N, 3, M) ndarray of floats, where N is the number of
            Airplanes and M is the number of time steps in the averaging window. It
            holds each Airplane's load vector at each of those time steps.
        :param intervals_per_lcm_period: The number of time intervals that one LCM
            period spans, which need not be a whole number. It must be a positive float
            or None. If None, it is the window's number of intervals, so the window
            spans exactly one LCM period. A window that holds a single time step has no
            intervals, so this is then ignored. The default is None.
        :return: None
        """
        num_airplanes, _, num_steps = histories.shape

        # Set the solver's delta_time so that one LCM period spans the given number of
        # intervals.
        if intervals_per_lcm_period is None:
            intervals_per_lcm_period = num_steps - 1
        if num_steps > 1:
            self.solver._delta_time = (
                self.unsteady_problem.movement._lcm_period / intervals_per_lcm_period
            )

        steady_problems = [
            SimpleNamespace(
                airplanes=[
                    SimpleNamespace(
                        **{
                            name: (row + 1) * histories[airplane_id, :, step]
                            for row, (name, _) in enumerate(self._LOAD_NAMES)
                        }
                    )
                    for airplane_id in range(num_airplanes)
                ]
            )
            for step in range(num_steps)
        ]

        self.solver._num_steps = num_steps
        self.solver._num_airplanes = num_airplanes
        self.solver._first_averaging_step = 0

        with patch.object(
            type(self.solver),
            "_get_steady_problem_at",
            autospec=True,
            side_effect=lambda _solver, step: steady_problems[step],
        ):
            self.solver._finalize_loads()

    def _assert_averages(self, expected_means: np.ndarray) -> None:
        """Asserts that every mean load and load coefficient tuple holds the expected
        values, scaled the same way as in _finalize_with_histories.

        :param expected_means: A (N, 3) ndarray of floats with each Airplane's expected
            mean load vector, where N is the number of Airplanes.
        :return: None
        """
        num_airplanes = expected_means.shape[0]
        for row, (_, mean_name) in enumerate(self._LOAD_NAMES):
            means = getattr(self.unsteady_problem, mean_name)
            self.assertEqual(len(means), num_airplanes)
            for airplane_id in range(num_airplanes):
                with self.subTest(quantity=mean_name, airplane_id=airplane_id):
                    np.testing.assert_allclose(
                        means[airplane_id],
                        (row + 1) * expected_means[airplane_id],
                        rtol=1e-12,
                        atol=1e-12,
                    )

    def test_constant_history(self) -> None:
        """Test that a constant load history has its value as its mean."""
        values = np.array([2.0, -3.0, 0.0], dtype=float)
        histories = np.repeat(values[np.newaxis, :, np.newaxis], 5, axis=2)

        self._finalize_with_histories(histories)

        self._assert_averages(values[np.newaxis, :])

    def test_linear_history(self) -> None:
        """Test the mean of a linear load history against the trapezoidal rule's closed
        form value.

        For samples a + b * k, with k = 0, 1, ..., n, the trapezoidal rule integrates
        the samples exactly, so the mean is a + b * n / 2.
        """
        num_intervals = 8
        a = np.array([1.0, 0.0, -4.0], dtype=float)
        b = np.array([0.5, -2.0, 1.0], dtype=float)
        k = np.arange(num_intervals + 1, dtype=float)
        histories = (a[:, np.newaxis] + b[:, np.newaxis] * k)[np.newaxis]

        self._finalize_with_histories(histories)

        expected_means = a + b * num_intervals / 2
        self._assert_averages(expected_means[np.newaxis, :])

    def test_sinusoidal_history_over_one_cycle(self) -> None:
        """Test the mean of sinusoidal load histories sampled over exactly one cycle,
        for two Airplanes with different histories.

        For samples c + A * sin(2 * pi * k / n + phi), with k = 0, 1, ..., n and n >= 2,
        the trapezoidal rule integrates the sinusoid exactly, so the mean is c.
        """
        num_intervals = 12
        offsets = np.array([[3.0, -1.0, 0.0], [0.5, 0.0, -2.0]], dtype=float)
        amplitudes = np.array([[7.0, 2.0, 1.5], [1.0, 4.0, 0.25]], dtype=float)
        phases_rad = np.array([[0.0, 0.3, np.pi / 2], [1.0, -0.7, 2.5]], dtype=float)
        k = np.arange(num_intervals + 1, dtype=float)
        histories = offsets[:, :, np.newaxis] + amplitudes[:, :, np.newaxis] * np.sin(
            2 * np.pi * k / num_intervals + phases_rad[:, :, np.newaxis]
        )

        self._finalize_with_histories(histories)

        self._assert_averages(offsets)

    def test_constant_history_partial_first_interval(self) -> None:
        """Test that a constant load history has its value as its mean when the final
        cycle starts between the window's first two time steps."""
        values = np.array([2.0, -3.0, 0.0], dtype=float)
        histories = np.repeat(values[np.newaxis, :, np.newaxis], 9, axis=2)

        # The window has 8 intervals, and the final cycle spans the last 7.77 of them.
        self._finalize_with_histories(histories, intervals_per_lcm_period=7.77)

        self._assert_averages(values[np.newaxis, :])

    def test_linear_history_partial_first_interval(self) -> None:
        """Test the mean of a linear load history against its closed form value when the
        final cycle starts between the window's first two time steps.

        For samples a + b * k, with k = 0, 1, ..., n, linear interpolation and the
        trapezoidal rule are both exact. A final cycle that spans the last r intervals
        runs from k = n - r to k = n, so the mean is the value at the middle of that
        span, a + b * (n - r / 2).
        """
        num_intervals = 8
        intervals_per_lcm_period = 7.23
        a = np.array([1.0, 0.0, -4.0], dtype=float)
        b = np.array([0.5, -2.0, 1.0], dtype=float)
        k = np.arange(num_intervals + 1, dtype=float)
        histories = (a[:, np.newaxis] + b[:, np.newaxis] * k)[np.newaxis]

        self._finalize_with_histories(
            histories, intervals_per_lcm_period=intervals_per_lcm_period
        )

        expected_means = a + b * (num_intervals - intervals_per_lcm_period / 2)
        self._assert_averages(expected_means[np.newaxis, :])

    def test_single_step_window(self) -> None:
        """Test that an averaging window that holds a single time step has that time
        step's loads as its mean, instead of dividing by zero intervals."""
        values = np.array([-2.0, 0.0, 4.0], dtype=float)
        histories = values[np.newaxis, :, np.newaxis]

        # A single time step window logs a warning. It is expected here, so capture it
        # to keep it out of the test output.
        with self.assertLogs(self._LOGGER_NAME, level="WARNING"):
            self._finalize_with_histories(histories)

        self._assert_averages(values[np.newaxis, :])

    def test_single_step_window_warns(self) -> None:
        """Test that an averaging window that holds a single time step logs a warning
        that names the problem."""
        histories = np.ones((1, 3, 1), dtype=float)

        with self.assertLogs(self._LOGGER_NAME, level="WARNING") as caught:
            self._finalize_with_histories(histories)

        self.assertTrue(any("single time step" in message for message in caught.output))

    def test_multiple_step_window_does_not_warn(self) -> None:
        """Test that an averaging window that holds more than one time step and spans
        one LCM period does not log a warning."""
        histories = np.ones((1, 3, 2), dtype=float)

        with self.assertNoLogs(self._LOGGER_NAME, level="WARNING"):
            self._finalize_with_histories(histories)

    def test_window_shorter_than_lcm_period_warns(self) -> None:
        """Test that an averaging window with fewer intervals than one LCM period spans
        logs a warning that names the problem."""
        histories = np.ones((1, 3, 3), dtype=float)

        # The window has 2 intervals, but one LCM period spans 5.
        with self.assertLogs(self._LOGGER_NAME, level="WARNING") as caught:
            self._finalize_with_histories(histories, intervals_per_lcm_period=5)

        self.assertTrue(
            any("shorter than one LCM period" in message for message in caught.output)
        )


class TestUnsteadyRingVortexLatticeMethodSolverSingleStepAveragingWindow(
    unittest.TestCase
):
    """Tests that solving a variable geometry UnsteadyProblem whose averaging window
    holds a single time step gives finite mean loads."""

    def setUp(self) -> None:
        """Solve an UnsteadyProblem whose Movement has a single time step."""
        self.problem = (
            problem_fixtures.make_single_step_averaging_window_unsteady_problem_fixture()
        )
        self.solver = ps.UnsteadyRingVortexLatticeMethodSolver(
            unsteady_problem=self.problem
        )

        # A single time step window logs a warning. It is expected here, so capture it
        # to keep it out of the test output.
        with self.assertLogs(
            "pterasoftware.unsteady_ring_vortex_lattice_method", level="WARNING"
        ):
            self.solver.run(show_progress=False)

        final_airplane = self.problem.steady_problems[-1].airplanes[0]
        assert final_airplane.forces_W is not None
        assert final_airplane.moments_W_Cg is not None
        self.final_forces_W = final_airplane.forces_W
        self.final_moments_W_Cg = final_airplane.moments_W_Cg

    def test_fixture_window_holds_one_step(self) -> None:
        """Test that the fixture has variable geometry and an averaging window of one
        time step, so the other tests in this class exercise that case."""
        self.assertFalse(self.problem.movement._static)
        self.assertEqual(self.problem.first_averaging_step, self.solver._num_steps - 1)

    def test_mean_forces_are_final_step_forces(self) -> None:
        """Test that the mean forces and moments are the final time step's forces and
        moments."""
        np.testing.assert_array_equal(
            self.problem.finalMeanForces_W[0], self.final_forces_W
        )
        np.testing.assert_array_equal(
            self.problem.finalMeanMoments_W_Cg[0],
            self.final_moments_W_Cg,
        )


class _RecordingProgressBar:
    """A stand-in for tqdm that records the bar's total and every update."""

    def __init__(self, *args: Any, total: float, **kwargs: Any) -> None:
        self.total = total
        self.updates: list[float] = []

    def __enter__(self) -> "_RecordingProgressBar":
        return self

    def __exit__(self, *args: Any) -> None:
        return None

    def update(self, n: float = 1) -> None:
        self.updates.append(n)


class TestUnsteadyRingVortexLatticeMethodSolverProgressBar(unittest.TestCase):
    """Tests that the progress bar weights each time step by its own ring vortex count
    and reaches 100% only when the final time step finishes."""

    def setUp(self) -> None:
        """Solve an UnsteadyProblem while recording the progress bar's updates."""
        self.problem = (
            problem_fixtures.make_single_step_averaging_window_unsteady_problem_fixture()
        )
        self.solver = ps.UnsteadyRingVortexLatticeMethodSolver(
            unsteady_problem=self.problem
        )

        bars: list[_RecordingProgressBar] = []

        def make_bar(*args: Any, **kwargs: Any) -> _RecordingProgressBar:
            bar = _RecordingProgressBar(*args, **kwargs)
            bars.append(bar)
            return bar

        # A single time step window logs a warning. It is expected here, so capture it
        # to keep it out of the test output.
        with patch(
            "pterasoftware._unsteady_ring_vortex_lattice_method.tqdm", new=make_bar
        ):
            with self.assertLogs(
                "pterasoftware.unsteady_ring_vortex_lattice_method", level="WARNING"
            ):
                self.solver.run(show_progress=True)

        self.assertEqual(len(bars), 1)
        self.bar = bars[0]

    def test_one_update_for_initialization_and_each_step(self) -> None:
        """Test that the bar is updated once for initialization and once per step."""
        self.assertEqual(len(self.bar.updates), self.solver._num_steps + 1)

    def test_every_step_has_a_nonzero_weight(self) -> None:
        """Test that no time step, including the final one, is credited with zero."""
        for update in self.bar.updates:
            self.assertGreater(update, 0.0)

    def test_updates_sum_to_total(self) -> None:
        """Test that the bar reaches 100% only after the final update."""
        self.assertAlmostEqual(sum(self.bar.updates), self.bar.total)
        self.assertLess(sum(self.bar.updates[:-1]), self.bar.total)

    def test_step_weights_use_own_ring_vortex_counts(self) -> None:
        """Test that each time step's weight uses its own ring vortex count, with the
        empirical multipliers of 70 and 30 on time steps 0 and 1."""
        num_panels = self.solver._num_panels
        for step in range(self.solver._num_steps):
            num_ring_vortices = num_panels + self.solver._list_num_wake_vortices[step]
            if step == 0:
                expected = num_ring_vortices * 70
            elif step == 1:
                expected = num_ring_vortices * 30
            else:
                expected = num_ring_vortices * 3
            self.assertEqual(self.bar.updates[step + 1], expected)
