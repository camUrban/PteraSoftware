"""This module creates solver objects to be used as fixtures."""

import pterasoftware as ps
from tests.integration.fixtures import problem_fixtures


def make_xflr5_steady_horseshoe_vortex_lattice_method_validation_solver() -> (
    ps.SteadyHorseshoeVortexLatticeMethodSolver
):
    """This function creates a SteadyHorseshoeVortexLatticeMethodSolver with the XFLR5
    cases' flow conditions to be used as a fixture.

    :return xflr5_steady_horseshoe_vortex_lattice_method_validation_solver:
        SteadyHorseshoeVortexLatticeMethodSolver This is the
        SteadyHorseshoeVortexLatticeMethodSolver fixture.
    """
    xflr5_steady_validation_problem = (
        problem_fixtures.make_xflr5_steady_validation_problem()
    )

    xflr5_steady_horseshoe_vortex_lattice_method_validation_solver = (
        ps.SteadyHorseshoeVortexLatticeMethodSolver(
            steady_problem=xflr5_steady_validation_problem
        )
    )

    return xflr5_steady_horseshoe_vortex_lattice_method_validation_solver


def make_xflr5_steady_multiple_wing_horseshoe_vortex_lattice_method_validation_solver() -> (
    ps.SteadyHorseshoeVortexLatticeMethodSolver
):
    """This function creates a SteadyHorseshoeVortexLatticeMethodSolver with multi-wing
    geometry and the XFLR5 cases' flow conditions to be used as a fixture.

    :return xflr5_multiple_wing_validation_solver:
        SteadyHorseshoeVortexLatticeMethodSolver This is the
        SteadyHorseshoeVortexLatticeMethodSolver fixture.
    """
    xflr5_steady_multiple_wing_validation_problem = (
        problem_fixtures.make_xflr5_steady_multiple_wing_validation_problem()
    )

    xflr5_multiple_wing_validation_solver = ps.SteadyHorseshoeVortexLatticeMethodSolver(
        steady_problem=xflr5_steady_multiple_wing_validation_problem
    )

    return xflr5_multiple_wing_validation_solver


def make_steady_ring_vortex_lattice_method_validation_solver() -> (
    ps.SteadyRingVortexLatticeMethodSolver
):
    """This function creates a SteadyRingVortexLatticeMethodSolver to be used as a
    fixture.

    :return steady_ring_vortex_lattice_method_validation_solver:
        SteadyRingVortexLatticeMethodSolver This is the
        SteadyRingVortexLatticeMethodSolver fixture.
    """
    steady_validation_problem = problem_fixtures.make_steady_validation_problem()

    steady_ring_vortex_lattice_method_validation_solver = (
        ps.SteadyRingVortexLatticeMethodSolver(steady_problem=steady_validation_problem)
    )

    return steady_ring_vortex_lattice_method_validation_solver


def make_xflr5_steady_ring_vortex_lattice_method_validation_solver() -> (
    ps.SteadyRingVortexLatticeMethodSolver
):
    """This function creates a SteadyRingVortexLatticeMethodSolver with the XFLR5 cases'
    flow conditions to be used as a fixture.

    :return xflr5_steady_ring_vortex_lattice_method_validation_solver:
        SteadyRingVortexLatticeMethodSolver This is the
        SteadyRingVortexLatticeMethodSolver fixture.
    """
    xflr5_steady_validation_problem = (
        problem_fixtures.make_xflr5_steady_validation_problem()
    )

    xflr5_steady_ring_vortex_lattice_method_validation_solver = (
        ps.SteadyRingVortexLatticeMethodSolver(
            steady_problem=xflr5_steady_validation_problem
        )
    )

    return xflr5_steady_ring_vortex_lattice_method_validation_solver


def make_steady_ring_vortex_lattice_method_formation_solver() -> (
    ps.SteadyRingVortexLatticeMethodSolver
):
    """This function creates a SteadyRingVortexLatticeMethodSolver with two identical,
    widely separated Airplanes to be used as a fixture.

    :return steady_ring_vortex_lattice_method_formation_solver:
        SteadyRingVortexLatticeMethodSolver This is the
        SteadyRingVortexLatticeMethodSolver fixture.
    """
    steady_formation_validation_problem = (
        problem_fixtures.make_steady_formation_validation_problem()
    )

    steady_ring_vortex_lattice_method_formation_solver = (
        ps.SteadyRingVortexLatticeMethodSolver(
            steady_problem=steady_formation_validation_problem
        )
    )

    return steady_ring_vortex_lattice_method_formation_solver


def make_unsteady_ring_vortex_lattice_method_validation_solver_with_static_geometry() -> (
    ps.UnsteadyRingVortexLatticeMethodSolver
):
    """This function creates a UnsteadyRingVortexLatticeMethodSolver with static
    geometry to be used as a fixture.

    :return unsteady_ring_vortex_lattice_method_validation_solver:
        UnsteadyRingVortexLatticeMethodSolver This is the
        UnsteadyRingVortexLatticeMethodSolver fixture.
    """
    unsteady_validation_problem = (
        problem_fixtures.make_unsteady_validation_problem_with_static_geometry()
    )

    unsteady_ring_vortex_lattice_method_validation_solver = (
        ps.UnsteadyRingVortexLatticeMethodSolver(
            unsteady_problem=unsteady_validation_problem
        )
    )

    return unsteady_ring_vortex_lattice_method_validation_solver


def make_xflr5_unsteady_ring_vortex_lattice_method_validation_solver_with_static_geometry() -> (
    ps.UnsteadyRingVortexLatticeMethodSolver
):
    """This function creates a UnsteadyRingVortexLatticeMethodSolver with static
    geometry and the XFLR5 cases' flow conditions to be used as a fixture.

    :return xflr5_unsteady_ring_vortex_lattice_method_validation_solver:
        UnsteadyRingVortexLatticeMethodSolver This is the
        UnsteadyRingVortexLatticeMethodSolver fixture.
    """
    xflr5_unsteady_validation_problem = (
        problem_fixtures.make_xflr5_unsteady_validation_problem_with_static_geometry()
    )

    xflr5_unsteady_ring_vortex_lattice_method_validation_solver = (
        ps.UnsteadyRingVortexLatticeMethodSolver(
            unsteady_problem=xflr5_unsteady_validation_problem
        )
    )

    return xflr5_unsteady_ring_vortex_lattice_method_validation_solver


def make_unsteady_ring_vortex_lattice_method_validation_solver_with_variable_geometry(
    zero_speed: bool = False,
) -> ps.UnsteadyRingVortexLatticeMethodSolver:
    """This function creates a UnsteadyRingVortexLatticeMethodSolver with variable
    geometry to be used as a fixture.

    :param zero_speed: bool Whether the solver's OperatingPoints have zero speed, which
        models the Airplane moving its Wing while its CG is at rest. The default is
        False.
    :return unsteady_ring_vortex_lattice_method_validation_solver:
        UnsteadyRingVortexLatticeMethodSolver This is the
        UnsteadyRingVortexLatticeMethodSolver fixture.
    """
    unsteady_validation_problem = (
        problem_fixtures.make_unsteady_validation_problem_with_variable_geometry(
            zero_speed=zero_speed
        )
    )

    unsteady_ring_vortex_lattice_method_validation_solver = (
        ps.UnsteadyRingVortexLatticeMethodSolver(
            unsteady_problem=unsteady_validation_problem
        )
    )

    return unsteady_ring_vortex_lattice_method_validation_solver


def make_unsteady_ring_vortex_lattice_method_validation_solver_with_multiple_wing_static_geometry() -> (
    ps.UnsteadyRingVortexLatticeMethodSolver
):
    """This function creates a UnsteadyRingVortexLatticeMethodSolver with multi-wing,
    static geometry to be used as a fixture.

    :return unsteady_ring_vortex_lattice_method_validation_solver:
        UnsteadyRingVortexLatticeMethodSolver This is the
        UnsteadyRingVortexLatticeMethodSolver fixture.
    """
    unsteady_validation_problem = (
        problem_fixtures.make_unsteady_validation_problem_with_multiple_wing_static_geometry()
    )

    unsteady_ring_vortex_lattice_method_validation_solver = (
        ps.UnsteadyRingVortexLatticeMethodSolver(
            unsteady_problem=unsteady_validation_problem
        )
    )

    return unsteady_ring_vortex_lattice_method_validation_solver


def make_unsteady_ring_vortex_lattice_method_validation_solver_with_multiple_wing_variable_geometry() -> (
    ps.UnsteadyRingVortexLatticeMethodSolver
):
    """This function creates a UnsteadyRingVortexLatticeMethodSolver with multi-wing
    variable geometry to be used as a fixture.

    :return unsteady_ring_vortex_lattice_method_validation_solver:
        UnsteadyRingVortexLatticeMethodSolver This is the
        UnsteadyRingVortexLatticeMethodSolver fixture.
    """
    unsteady_validation_problem = (
        problem_fixtures.make_unsteady_validation_problem_with_multiple_wing_variable_geometry()
    )

    unsteady_ring_vortex_lattice_method_validation_solver = (
        ps.UnsteadyRingVortexLatticeMethodSolver(
            unsteady_problem=unsteady_validation_problem
        )
    )

    return unsteady_ring_vortex_lattice_method_validation_solver


def make_steady_horseshoe_vortex_lattice_method_surface_effect_solver() -> (
    ps.SteadyHorseshoeVortexLatticeMethodSolver
):
    """This function creates a SteadyHorseshoeVortexLatticeMethodSolver with an image
    surface for surface effect testing.

    :return solver: SteadyHorseshoeVortexLatticeMethodSolver This is the solver fixture.
    """
    problem = problem_fixtures.make_surface_effect_steady_problem()

    solver = ps.SteadyHorseshoeVortexLatticeMethodSolver(steady_problem=problem)

    return solver


def make_steady_horseshoe_vortex_lattice_method_free_air_solver() -> (
    ps.SteadyHorseshoeVortexLatticeMethodSolver
):
    """This function creates a SteadyHorseshoeVortexLatticeMethodSolver without an image
    surface, for use as a free-air baseline in surface effect validation tests.

    :return solver: SteadyHorseshoeVortexLatticeMethodSolver This is the solver fixture.
    """
    problem = problem_fixtures.make_surface_effect_free_air_steady_problem()

    solver = ps.SteadyHorseshoeVortexLatticeMethodSolver(steady_problem=problem)

    return solver


def make_steady_ring_vortex_lattice_method_surface_effect_solver() -> (
    ps.SteadyRingVortexLatticeMethodSolver
):
    """This function creates a SteadyRingVortexLatticeMethodSolver with an image surface
    for surface effect testing.

    :return solver: SteadyRingVortexLatticeMethodSolver This is the solver fixture.
    """
    problem = problem_fixtures.make_surface_effect_steady_problem()

    solver = ps.SteadyRingVortexLatticeMethodSolver(steady_problem=problem)

    return solver


def make_steady_ring_vortex_lattice_method_free_air_solver() -> (
    ps.SteadyRingVortexLatticeMethodSolver
):
    """This function creates a SteadyRingVortexLatticeMethodSolver without an image
    surface, for use as a free-air baseline in surface effect validation tests.

    :return solver: SteadyRingVortexLatticeMethodSolver This is the solver fixture.
    """
    problem = problem_fixtures.make_surface_effect_free_air_steady_problem()

    solver = ps.SteadyRingVortexLatticeMethodSolver(steady_problem=problem)

    return solver


def make_unsteady_ring_vortex_lattice_method_surface_effect_solver() -> (
    ps.UnsteadyRingVortexLatticeMethodSolver
):
    """This function creates an UnsteadyRingVortexLatticeMethodSolver with an image
    surface for surface effect testing.

    :return solver: UnsteadyRingVortexLatticeMethodSolver This is the solver fixture.
    """
    problem = problem_fixtures.make_surface_effect_unsteady_problem()

    solver = ps.UnsteadyRingVortexLatticeMethodSolver(unsteady_problem=problem)

    return solver


def make_unsteady_ring_vortex_lattice_method_free_air_solver() -> (
    ps.UnsteadyRingVortexLatticeMethodSolver
):
    """This function creates an UnsteadyRingVortexLatticeMethodSolver without an image
    surface, for use as a free-air baseline in surface effect validation tests.

    :return solver: UnsteadyRingVortexLatticeMethodSolver This is the solver fixture.
    """
    problem = problem_fixtures.make_surface_effect_free_air_unsteady_problem()

    solver = ps.UnsteadyRingVortexLatticeMethodSolver(unsteady_problem=problem)

    return solver


def make_simple_glider_free_flight_solver(
    extra_xml: dict[str, str] | None = None,
) -> ps.FreeFlightUnsteadyRingVortexLatticeMethodSolver:
    """This function creates the simple glider's free flight solver to be used as a
    fixture.

    :param extra_xml: dict or None A dict mapping injection point names to XML fragment
        strings to inject into the FreeFlightUnsteadyProblem's generated MuJoCo XML. If
        None, no extra XML is injected. The default is None.
    :return simple_glider_free_flight_solver:
        FreeFlightUnsteadyRingVortexLatticeMethodSolver This is the simple glider
        FreeFlightUnsteadyRingVortexLatticeMethodSolver fixture.
    """
    simple_glider_free_flight_problem = (
        problem_fixtures.make_simple_glider_free_flight_problem(extra_xml=extra_xml)
    )

    simple_glider_free_flight_solver = (
        ps.FreeFlightUnsteadyRingVortexLatticeMethodSolver(
            free_flight_unsteady_problem=simple_glider_free_flight_problem
        )
    )

    return simple_glider_free_flight_solver


def make_flapping_free_flight_solver(
    from_rest: bool = False,
) -> ps.FreeFlightUnsteadyRingVortexLatticeMethodSolver:
    """This function creates the flapping-wing free flight solver to be used as a
    fixture.

    :param from_rest: bool Whether the airplane starts level with zero speed instead of
        at its initial flight speed. The default is False.
    :return flapping_free_flight_solver: FreeFlightUnsteadyRingVortexLatticeMethodSolver
        This is the flapping-wing FreeFlightUnsteadyRingVortexLatticeMethodSolver
        fixture.
    """
    flapping_free_flight_problem = problem_fixtures.make_flapping_free_flight_problem(
        from_rest=from_rest
    )

    flapping_free_flight_solver = ps.FreeFlightUnsteadyRingVortexLatticeMethodSolver(
        free_flight_unsteady_problem=flapping_free_flight_problem
    )

    return flapping_free_flight_solver


def make_unsteady_ring_vortex_lattice_method_formation_solver() -> (
    ps.UnsteadyRingVortexLatticeMethodSolver
):
    """This function creates an UnsteadyRingVortexLatticeMethodSolver with two
    Airplanes, the second of which has a name carrying a path separator, to be used as a
    fixture.

    :return unsteady_ring_vortex_lattice_method_formation_solver:
        UnsteadyRingVortexLatticeMethodSolver This is the
        UnsteadyRingVortexLatticeMethodSolver fixture.
    """
    unsteady_formation_validation_problem = (
        problem_fixtures.make_unsteady_formation_validation_problem()
    )

    unsteady_ring_vortex_lattice_method_formation_solver = (
        ps.UnsteadyRingVortexLatticeMethodSolver(
            unsteady_problem=unsteady_formation_validation_problem
        )
    )

    return unsteady_ring_vortex_lattice_method_formation_solver
