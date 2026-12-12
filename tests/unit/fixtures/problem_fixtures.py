"""This module contains functions to create problem objects for use in tests."""

from collections.abc import Callable

import numpy as np

import pterasoftware as ps
from pterasoftware import _problems

from . import (
    airplane_movement_fixtures,
    core_movement_fixtures,
    geometry_fixtures,
    movement_fixtures,
    operating_point_fixtures,
)


def make_basic_aeroelastic_unsteady_problem_fixture() -> ps.AeroelasticUnsteadyProblem:
    """This method makes a fixture that is an AeroelasticUnsteadyProblem for testing.

    :return basic_aeroelastic_unsteady_problem_fixture: AeroelasticUnsteadyProblem This
        is the AeroelasticUnsteadyProblem configured for general testing.
    """
    # Create the AeroelasticMovement.
    aeroelastic_movement = movement_fixtures.make_basic_aeroelastic_movement_fixture()

    # Create and return the AeroelasticUnsteadyProblem.
    basic_aeroelastic_unsteady_problem_fixture = ps.AeroelasticUnsteadyProblem(
        movement=aeroelastic_movement,
        wing_density=0.01,
        spring_constant_rad=10.0,
        damping_constant_rad=0.5,
    )

    return basic_aeroelastic_unsteady_problem_fixture


def make_aeroelastic_unsteady_problem_with_standard_wing_fixture() -> (
    ps.AeroelasticUnsteadyProblem
):
    """This method makes a fixture that is an AeroelasticUnsteadyProblem whose Wing is
    backed by a standard WingMovement rather than an AeroelasticWingMovement.

    :return aeroelastic_unsteady_problem_with_standard_wing_fixture:
        AeroelasticUnsteadyProblem This is the AeroelasticUnsteadyProblem configured for
        testing the non-aeroelastic Wing code path.
    """
    # Create the AeroelasticMovement with a standard WingMovement child.
    movement = movement_fixtures.make_aeroelastic_movement_with_standard_wing_fixture()

    # Create and return the AeroelasticUnsteadyProblem.
    aeroelastic_unsteady_problem_with_standard_wing_fixture = (
        ps.AeroelasticUnsteadyProblem(
            movement=movement,
            wing_density=0.01,
            spring_constant_rad=10.0,
            damping_constant_rad=0.5,
        )
    )

    return aeroelastic_unsteady_problem_with_standard_wing_fixture


def make_basic_steady_problem_fixture() -> ps.SteadyProblem:
    """This method makes a fixture that is a SteadyProblem for general testing.

    :return basic_steady_problem_fixture: SteadyProblem This is the SteadyProblem
        configured for general testing.
    """
    # Create an Airplane.
    first_airplane = geometry_fixtures.make_first_airplane_fixture()

    # Create a basic OperatingPoint.
    basic_operating_point = (
        operating_point_fixtures.make_basic_operating_point_fixture()
    )

    # Create the SteadyProblem.
    basic_steady_problem_fixture = ps.SteadyProblem(
        airplanes=[first_airplane],
        operating_point=basic_operating_point,
    )

    return basic_steady_problem_fixture


def make_multi_airplane_steady_problem_fixture() -> ps.SteadyProblem:
    """This method makes a fixture that is a SteadyProblem with multiple Airplanes.

    :return multi_airplane_steady_problem_fixture: SteadyProblem This is the
        SteadyProblem with multiple Airplanes.
    """
    # Create multiple Airplanes.
    airplane1 = geometry_fixtures.make_first_airplane_fixture()
    airplane2 = geometry_fixtures.make_basic_airplane_fixture()

    # Create an OperatingPoint.
    operating_point = operating_point_fixtures.make_basic_operating_point_fixture()

    # Create the SteadyProblem with multiple Airplanes.
    multi_airplane_steady_problem_fixture = ps.SteadyProblem(
        airplanes=[airplane1, airplane2],
        operating_point=operating_point,
    )

    return multi_airplane_steady_problem_fixture


def make_basic_unsteady_problem_fixture() -> ps.UnsteadyProblem:
    """This method makes a fixture that is an UnsteadyProblem for general testing.

    :return basic_unsteady_problem_fixture: UnsteadyProblem This is the UnsteadyProblem
        configured for general testing.
    """
    # Create a basic Movement.
    basic_movement = movement_fixtures.make_basic_movement_fixture()

    # Create the UnsteadyProblem.
    basic_unsteady_problem_fixture = ps.UnsteadyProblem(
        movement=basic_movement,
        only_final_results=False,
    )

    return basic_unsteady_problem_fixture


def make_only_final_results_unsteady_problem_fixture() -> ps.UnsteadyProblem:
    """This method makes a fixture that is an UnsteadyProblem with only_final_results
    set to True.

    :return only_final_results_unsteady_problem_fixture: UnsteadyProblem This is the
        UnsteadyProblem with only_final_results set to True.
    """
    # Create a basic Movement.
    basic_movement = movement_fixtures.make_basic_movement_fixture()

    # Create the UnsteadyProblem with only_final_results=True.
    only_final_results_unsteady_problem_fixture = ps.UnsteadyProblem(
        movement=basic_movement,
        only_final_results=True,
    )

    return only_final_results_unsteady_problem_fixture


def make_multi_airplane_unsteady_problem_fixture() -> ps.UnsteadyProblem:
    """This method makes a fixture that is an UnsteadyProblem with multiple Airplanes.

    :return multi_airplane_unsteady_problem_fixture: UnsteadyProblem This is the
        UnsteadyProblem with multiple Airplanes.
    """
    # Create a Movement with multiple AirplaneMovements.
    multi_airplane_movement = (
        movement_fixtures.make_movement_with_multiple_airplanes_fixture()
    )

    # Create the UnsteadyProblem with multiple Airplanes.
    multi_airplane_unsteady_problem_fixture = ps.UnsteadyProblem(
        movement=multi_airplane_movement,
        only_final_results=False,
    )

    return multi_airplane_unsteady_problem_fixture


def make_pitching_tip_unsteady_problem_fixture() -> ps.UnsteadyProblem:
    """This method makes a fixture that is an UnsteadyProblem whose Wing's standard mean
    chord changes every time step, for testing that each wake ring vortex keeps the
    initial core radius it was shed with.

    The tip WingCrossSection pitches through a large amplitude, which changes the area
    the Wing projects onto its own xy plane while its span stays fixed. The time step is
    chosen so that no two steps share a pitch magnitude, and therefore no two steps
    share a standard mean chord.

    :return pitching_tip_unsteady_problem_fixture: UnsteadyProblem This is the
        UnsteadyProblem with a pitching tip, 4 time steps, and 2 x 2 Panels.
    """
    wing_cross_section_movement_root = ps.WingCrossSectionMovement(
        base_wing_cross_section=ps.WingCrossSection(
            airfoil=ps.Airfoil(name="naca0012"),
            num_spanwise_panels=2,
            chord=1.0,
        ),
    )
    wing_cross_section_movement_tip = ps.WingCrossSectionMovement(
        base_wing_cross_section=ps.WingCrossSection(
            airfoil=ps.Airfoil(name="naca0012"),
            num_spanwise_panels=None,
            chord=1.0,
            Lp_Wcsp_Lpp=(0.0, 5.0, 0.0),
        ),
        ampAngles_Wcsp_to_Wcs_ixyz=(0.0, 30.0, 0.0),
        periodAngles_Wcsp_to_Wcs_ixyz=(0.0, 1.0, 0.0),
    )
    wing_movement = ps.WingMovement(
        base_wing=ps.Wing(
            wing_cross_sections=[
                wing_cross_section_movement_root.base_wing_cross_section,
                wing_cross_section_movement_tip.base_wing_cross_section,
            ],
            num_chordwise_panels=2,
            chordwise_spacing="uniform",
        ),
        wing_cross_section_movements=[
            wing_cross_section_movement_root,
            wing_cross_section_movement_tip,
        ],
    )
    airplane_movement = ps.AirplaneMovement(
        base_airplane=ps.Airplane(wings=[wing_movement.base_wing]),
        wing_movements=[wing_movement],
    )
    operating_point_movement = ps.OperatingPointMovement(
        base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture(),
    )
    movement = ps.Movement(
        airplane_movements=[airplane_movement],
        operating_point_movement=operating_point_movement,
        num_steps=4,
        delta_time=0.15,
    )
    return ps.UnsteadyProblem(movement=movement)


def make_single_step_averaging_window_unsteady_problem_fixture() -> ps.UnsteadyProblem:
    """This method makes a fixture that is an UnsteadyProblem with variable geometry
    whose averaging window holds a single time step, for testing the mean loads in that
    limiting case.

    The averaging window holds more than one time step whenever the Movement does, so
    the Movement has a single time step.

    :return single_step_averaging_window_unsteady_problem_fixture: UnsteadyProblem This
        is the UnsteadyProblem with variable geometry, 1 time step, and an averaging
        window of 1 time step.
    """
    operating_point_movement = ps.OperatingPointMovement(
        base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture(),
    )
    movement = ps.Movement(
        airplane_movements=[
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ],
        operating_point_movement=operating_point_movement,
        num_steps=1,
        delta_time=3.0,
    )
    return ps.UnsteadyProblem(movement=movement)


def make_with_body_rates_steady_problem_fixture() -> ps.SteadyProblem:
    """This method makes a fixture that is a SteadyProblem with a non zero omegas_BP1__E
    for testing that the steady solvers reject body rotation.

    :return with_body_rates_steady_problem_fixture: SteadyProblem This is the
        SteadyProblem whose OperatingPoint has a non zero body angular velocity.
    """
    return ps.SteadyProblem(
        airplanes=[geometry_fixtures.make_first_airplane_fixture()],
        operating_point=operating_point_fixtures.make_with_body_rates_operating_point_fixture(),
    )


def make_with_body_rates_unsteady_problem_fixture() -> ps.UnsteadyProblem:
    """This method makes a fixture that is an UnsteadyProblem whose Movement carries a
    non zero omegas_BP1__E on its base OperatingPoint, for testing that the unsteady
    solver rejects body rotation.

    :return with_body_rates_unsteady_problem_fixture: UnsteadyProblem This is the
        UnsteadyProblem whose generated per-step OperatingPoints all carry a non zero
        body angular velocity.
    """
    airplane_movement = (
        airplane_movement_fixtures.make_basic_airplane_movement_fixture()
    )
    operating_point_movement = ps.OperatingPointMovement(
        base_operating_point=operating_point_fixtures.make_with_body_rates_operating_point_fixture()
    )
    movement = ps.Movement(
        airplane_movements=[airplane_movement],
        operating_point_movement=operating_point_movement,
        num_cycles=1,
    )
    return ps.UnsteadyProblem(
        movement=movement,
        only_final_results=False,
    )


def make_zero_speed_steady_problem_fixture() -> ps.SteadyProblem:
    """This method makes a fixture that is a SteadyProblem with a vCg__E of 0.0 for
    testing that the steady solvers reject zero speed.

    :return zero_speed_steady_problem_fixture: SteadyProblem This is the SteadyProblem
        whose OperatingPoint has zero speed.
    """
    return ps.SteadyProblem(
        airplanes=[geometry_fixtures.make_first_airplane_fixture()],
        operating_point=operating_point_fixtures.make_zero_speed_operating_point_fixture(),
    )


def make_zero_speed_unsteady_problem_fixture() -> ps.UnsteadyProblem:
    """This method makes a fixture that is an UnsteadyProblem whose Movement has a
    vCg__E of 0.0 on its base OperatingPoint, for testing the unsteady solver at zero
    speed.

    :return zero_speed_unsteady_problem_fixture: UnsteadyProblem This is the
        UnsteadyProblem with variable geometry, 4 time steps, and per-step
        OperatingPoints that all have zero speed.
    """
    airplane_movement = (
        airplane_movement_fixtures.make_basic_airplane_movement_fixture()
    )
    operating_point_movement = ps.OperatingPointMovement(
        base_operating_point=operating_point_fixtures.make_zero_speed_operating_point_fixture()
    )
    movement = ps.Movement(
        airplane_movements=[airplane_movement],
        operating_point_movement=operating_point_movement,
        delta_time=0.05,
        num_steps=4,
    )
    return ps.UnsteadyProblem(
        movement=movement,
        only_final_results=False,
    )


def make_basic_free_flight_unsteady_problem_fixture(
    base_operating_point: ps.OperatingPoint | None = None,
    external_loads_fn: (
        Callable[
            [
                ps.OperatingPoint,
                ps.Airplane,
            ],
            tuple[np.ndarray, np.ndarray],
        ]
        | None
    ) = None,
    mujoco_assets: dict[str, bytes] | None = None,
    extra_xml: dict[str, str] | None = None,
) -> ps.FreeFlightUnsteadyProblem:
    """This method makes a fixture that is a FreeFlightUnsteadyProblem for general
    testing.

    :param base_operating_point: OperatingPoint or None The base OperatingPoint for the
        FreeFlightOperatingPointMovement. If None, a basic OperatingPoint with no body
        rotation is used. The default is None.
    :param external_loads_fn: Callable or None A callable that computes additional
        forces and moments to apply to the Airplane during the simulation. If None, no
        additional loads are applied. The default is None.
    :param mujoco_assets: dict or None A dict mapping virtual filenames to their binary
        contents for the MuJoCo model. If None, no extra assets are provided. The
        default is None.
    :param extra_xml: dict or None A dict mapping injection point names to XML fragment
        strings to inject into the generated MuJoCo XML. If None, no extra XML is
        injected. The default is None.
    :return basic_free_flight_unsteady_problem_fixture: FreeFlightUnsteadyProblem This
        is the FreeFlightUnsteadyProblem configured for general testing.
    """
    # Build the FreeFlightMovement using a static motion configuration.
    base_airplane = geometry_fixtures.make_first_airplane_fixture()
    base_wing = base_airplane.wings[0]

    # Create WingCrossSectionMovements (one per WingCrossSection in the Wing).
    wing_cross_section_movements = []
    for wing_cross_section in base_wing.wing_cross_sections:
        wing_cross_section_movements.append(
            ps.WingCrossSectionMovement(
                base_wing_cross_section=wing_cross_section,
            )
        )

    # Create the WingMovement.
    wing_movement = ps.WingMovement(
        base_wing=base_wing,
        wing_cross_section_movements=wing_cross_section_movements,
    )

    # Create the AirplaneMovement.
    airplane_movement = ps.AirplaneMovement(
        base_airplane=base_airplane,
        wing_movements=[wing_movement],
    )

    # Create the FreeFlightOperatingPointMovement. Free flight requires the Airplane's
    # weight, the mass, and the gravitational field to agree (weight == mass * |g_E|).
    # The shared OperatingPoint fixtures default to no gravity, so rebuild the
    # OperatingPoint with standard gravity here (preserving every other field) and
    # derive the matching mass from the Airplane's weight.
    if base_operating_point is None:
        base_operating_point = (
            operating_point_fixtures.make_basic_operating_point_fixture()
        )
    base_operating_point = ps.OperatingPoint(
        rho=base_operating_point.rho,
        vCg__E=base_operating_point.vCg__E,
        alpha=base_operating_point.alpha,
        beta=base_operating_point.beta,
        angles_E_to_BP1_izyx=base_operating_point.angles_E_to_BP1_izyx,
        CgP1_E_Eo=base_operating_point.CgP1_E_Eo,
        surfaceNormal_E=base_operating_point.surfaceNormal_E,
        surfacePoint_E_Eo=base_operating_point.surfacePoint_E_Eo,
        externalFX_W=base_operating_point.externalFX_W,
        nu=base_operating_point.nu,
        g_E=(0.0, 0.0, 9.80665),
        omegas_BP1__E=base_operating_point.omegas_BP1__E,
    )
    mass = base_airplane.weight / 9.80665
    op_movement = ps.FreeFlightOperatingPointMovement(
        base_operating_point=base_operating_point,
    )

    # Create the FreeFlightMovement.
    movement = ps.FreeFlightMovement(
        airplane_movements=[airplane_movement],
        operating_point_movement=op_movement,
        delta_time=0.01,
        prescribed_num_steps=3,
        free_num_steps=2,
    )

    # Create the FreeFlightUnsteadyProblem. The initial geometry and operating point are
    # derived from the movement at the first time step.
    basic_free_flight_unsteady_problem_fixture = ps.FreeFlightUnsteadyProblem(
        movement=movement,
        mass=mass,
        I_BP1_CgP1=np.diag([1.0, 1.0, 1.0]),
        external_loads_fn=external_loads_fn,
        mujoco_assets=mujoco_assets,
        extra_xml=extra_xml,
    )

    return basic_free_flight_unsteady_problem_fixture


def make_with_body_rates_free_flight_unsteady_problem_fixture() -> (
    ps.FreeFlightUnsteadyProblem
):
    """This method makes a fixture that is a FreeFlightUnsteadyProblem whose base
    OperatingPoint carries a non zero omegas_BP1__E, for testing that the free-flight
    solver permits body rotation.

    :return with_body_rates_free_flight_unsteady_problem_fixture:
        FreeFlightUnsteadyProblem This is the FreeFlightUnsteadyProblem whose initial
        OperatingPoint carries a non zero body angular velocity.
    """
    return make_basic_free_flight_unsteady_problem_fixture(
        base_operating_point=operating_point_fixtures.make_with_body_rates_operating_point_fixture()
    )


def make_basic_coupled_unsteady_problem_fixture() -> _problems.CoupledUnsteadyProblem:
    """This method makes a fixture that is a CoupledUnsteadyProblem for general testing.

    :return basic_coupled_unsteady_problem_fixture: CoupledUnsteadyProblem This is the
        CoupledUnsteadyProblem configured for general testing.
    """
    # SteadyProblem sets GP1_CgP1 attributes on each Panel exactly once, so a fresh
    # Airplane is required for every CoupledUnsteadyProblem instance.
    basic_coupled_unsteady_problem_fixture = _problems.CoupledUnsteadyProblem(
        movement=core_movement_fixtures.make_static_core_movement_fixture(),
        initial_airplanes=[geometry_fixtures.make_first_airplane_fixture()],
        initial_operating_point=operating_point_fixtures.make_basic_operating_point_fixture(),
    )

    return basic_coupled_unsteady_problem_fixture
