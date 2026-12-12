"""Contains shared utility functions."""

from __future__ import annotations

import logging
import os
import sys
import threading
from collections.abc import Iterator
from contextlib import contextmanager
from typing import TYPE_CHECKING

import numba
import numpy as np
import threadpoolctl
from numba import njit

from . import (
    _logging,
    _panel,
    _transformations,
)

if TYPE_CHECKING:
    from . import (
        _steady_horseshoe_vortex_lattice_method,
        _steady_ring_vortex_lattice_method,
        _unsteady_ring_vortex_lattice_method,
    )

logger = _logging.get_logger("_functions")

SINGULARITY_NAMES: tuple[str, ...] = (
    "degenerate filament",
    "point on start vertex",
    "point on end vertex",
)

# The width to which format_duration left-pads its results when requested: the length of
# the widest possible form, "-999 hr, 59 min, and 1.23E-305 s", built from the widest
# possible components (a negative sign, three-digit hours, and a seconds portion whose
# three-significant-figure form needs a three-digit exponent, the widest a float can
# produce).
DURATION_PAD_WIDTH: int = 32

# The Panel count at or above which letting the BLAS library multi-thread the linear
# solves wins whole runs. Below it, a multi-threaded solve's post-work spin window taxes
# the parallel kernel launches that follow it by more than the threaded solve itself
# saves, so the solve runs single-threaded instead. Derived by timing whole solver runs
# with the kernel thread dispatch in place, rather than the solve in isolation, because
# an isolated timing cannot see the spin window's effect on the launches around it and
# so puts the crossover well below its in-solver value. One threshold serves both solver
# families.
SOLVE_THREAD_THRESHOLD = 3_000


def log_unexpected_singularity_counts(
    target_logger: logging.Logger,
    level: int,
    context: str,
    singularity_counts: np.ndarray,
) -> None:
    """Logs a summary of unexpected singularity events if any occurred.

    :param target_logger: The logger instance to use.
    :param level: The logging level (e.g., logging.ERROR, logging.INFO).
    :param context: A string describing the call site context (e.g.,
        "_calculate_wing_wing_influences").
    :param singularity_counts: A (3,) ndarray of int64 representing the cumulative
        counts of singularity events. Index mapping: [0] degenerate filament, [1] point
        on start vertex, [2] point on end vertex.
    :return: None
    """
    total = singularity_counts.sum()
    if total == 0:
        return

    parts = []
    for i in range(3):
        count = singularity_counts[i]
        if count > 0:
            parts.append(f"{SINGULARITY_NAMES[i]}={count}")

    target_logger.log(
        level,
        "%s: %d singularity skip(s) (%s)",
        context,
        total,
        ", ".join(parts),
    )


def cosspace(
    minimum: float, maximum: float, n_points: int = 50, endpoint: bool = True
) -> np.ndarray:
    """Creates a ndarray containing a specified number of values between a minimum and
    maximum value, spaced via a cosine function.

    **Citation:**

    Adapted from: geometry.cosspace in AeroSandbox

    Author: Peter Sharpe

    Date of retrieval: 04/28/2020

    :param minimum: The minimum value of the range of numbers you would like spaced.
    :param maximum: The maximum value of the range of numbers you would like spaced.
    :param n_points: The number of points to space. The default is 50.
    :param endpoint: Determines if the maximum value will be included in the output. The
        default is True.
    :return: A (N,) ndarray of floats ranging from the minimum to the maximum value
        (inclusive), spaced via a cosine function.
    """
    # Find the mean and the amplitude of the cosine function.
    mean = (maximum + minimum) / 2
    amp = (maximum - minimum) / 2

    # Space the points by applying cosine to the output of linspace and return them.
    return mean + amp * np.cos(np.linspace(np.pi, 0, n_points, endpoint=endpoint))


@njit(cache=True, fastmath=False)
def numba_centroid_of_quadrilateral(
    frontLeftPoint_A_a: np.ndarray,
    frontRightPoint_A_a: np.ndarray,
    backLeftPoint_A_a: np.ndarray,
    backRightPoint_A_a: np.ndarray,
) -> np.ndarray:
    """Finds the centroid of a quadrilateral.

    This function has been optimized for JIT compilation using Numba.

    :param frontLeftPoint_A_a: A (3,) ndarray of floats containing the x, y, and z
        components of the front left point of the quadrilateral (in A axes, relative to
        point a).
    :param frontRightPoint_A_a: A (3,) ndarray of floats containing the x, y, and z
        components of the front right point of the quadrilateral (in A axes, relative to
        point a).
    :param backLeftPoint_A_a: A (3,) ndarray of floats containing the x, y, and z
        components of the back left point of the quadrilateral (in A axes, relative to
        point a).
    :param backRightPoint_A_a: A (3,) ndarray of floats containing the x, y, and z
        components of the back right point of the quadrilateral (in A axes, relative to
        point a).
    :return: A (3,) ndarray of floats containing the x, y, and z components of the
        centroid of the quadrilateral (in A axes, relative to point a).
    """
    x_average = (
        frontLeftPoint_A_a[0]
        + frontRightPoint_A_a[0]
        + backLeftPoint_A_a[0]
        + backRightPoint_A_a[0]
    ) / 4
    y_average = (
        frontLeftPoint_A_a[1]
        + frontRightPoint_A_a[1]
        + backLeftPoint_A_a[1]
        + backRightPoint_A_a[1]
    ) / 4
    z_average = (
        frontLeftPoint_A_a[2]
        + frontRightPoint_A_a[2]
        + backLeftPoint_A_a[2]
        + backRightPoint_A_a[2]
    ) / 4

    return np.array([x_average, y_average, z_average])


def calculate_streamlines(
    solver: (
        _steady_horseshoe_vortex_lattice_method.SteadyHorseshoeVortexLatticeMethodSolver
        | _steady_ring_vortex_lattice_method.SteadyRingVortexLatticeMethodSolver
        | _unsteady_ring_vortex_lattice_method.UnsteadyRingVortexLatticeMethodSolver
    ),
    num_steps: int = 25,
    delta_time: float = 0.02,
) -> None:
    """Calculates the location of the streamlines coming off the back of the Wings in a
    solver.

    :param solver: The solver for which to calculate the streamlines.
    :param num_steps: The number of points along each streamline (not including the
        initial points). It can be increased for higher fidelity visuals. The default is
        25.
    :param delta_time: The time in seconds between each time step It can be decreased
        for higher fidelity visuals or to make the streamlines shorter. Its default is
        0.02 seconds.
    :return: None
    """
    # Initialize a ndarray to hold this solver's grid of streamline points (in the first
    # Airplane's geometry axes, relative to the first Airplane's CG).
    assert solver._stackSeedPoints_GP1_CgP1 is not None
    solver._gridStreamlinePoints_GP1_CgP1 = np.expand_dims(
        solver._stackSeedPoints_GP1_CgP1, axis=0
    )

    bound_singularity_counts = np.zeros(3, dtype=np.int64)

    # Iterate through the streamline time steps.
    for step in range(num_steps):
        # Get the previous row of streamline points (in the first Airplane's geometry
        # axes, relative to the first Airplane's CG).
        lastRowStackStreamlinePoints_GP1_CgP1 = solver._gridStreamlinePoints_GP1_CgP1[
            -1, :, :
        ]

        # Finds the fluid velocity (in the first Airplane's geometry axes, observed from
        # the Earth frame) at each streamline point in the previous row due to the
        # freestream velocity and the induced velocity from the vortices.
        stackVLastRowStreamlinePoints_GP1__E = solver._calculate_solution_velocity(
            stackP_GP1_CgP1=lastRowStackStreamlinePoints_GP1_CgP1,
            bound_singularity_counts=bound_singularity_counts,
        )

        # Interpolate to find the new row of streamline points (in the first Airplane's
        # geometry axes, relative to the first Airplane's CG).
        newRowStackStreamlinePoints_GP1_CgP1 = (
            lastRowStackStreamlinePoints_GP1_CgP1
            + stackVLastRowStreamlinePoints_GP1__E * delta_time
        )

        # Stack the new row of streamline points to the bottom of the ndarray of
        # streamline points.
        solver._gridStreamlinePoints_GP1_CgP1 = np.vstack(
            (
                solver._gridStreamlinePoints_GP1_CgP1,
                np.expand_dims(newRowStackStreamlinePoints_GP1_CgP1, axis=0),
            )
        )

    unexpected_bound_singularity_counts = np.copy(bound_singularity_counts)

    log_unexpected_singularity_counts(
        logger,
        logging.WARNING,
        "calculate_streamlines",
        unexpected_bound_singularity_counts,
    )


def process_solver_loads(
    solver: (
        _steady_horseshoe_vortex_lattice_method.SteadyHorseshoeVortexLatticeMethodSolver
        | _steady_ring_vortex_lattice_method.SteadyRingVortexLatticeMethodSolver
        | _unsteady_ring_vortex_lattice_method.UnsteadyRingVortexLatticeMethodSolver
    ),
    stackPanelForces_GP1: np.ndarray,
    stackPanelMoments_GP1_CgP1: np.ndarray,
) -> None:
    """Uses the loads a solver has found on its Panels to find and set the net loads and
    associated coefficients for each Airplane.

    Each Airplane receives two sets of loads, which it stores through its _record_loads
    method, so this function never writes an Airplane's load attributes directly. The
    first set holds the total force (in wind axes), the total moment (in wind axes,
    relative to the first Airplane's CG), and their coefficients. The second set holds
    the total force (in the Airplane's geometry axes), the total moment (in the
    Airplane's geometry axes, relative to the Airplane's CG), the total moment (in wind
    axes, relative to the Airplane's CG), and their coefficients.

    When the OperatingPoint's speed is 0.0, the freestream dynamic pressure is 0.0 and
    the coefficients are undefined, so every coefficient is recorded as NaN.

    :param solver: The solver whose loads will be processed.
    :param stackPanelForces_GP1: A (N,3) ndarray of floats representing the forces (in
        the first Airplane's geometry axes) on each of the solver's Panels. The units
        are in newtons.
    :param stackPanelMoments_GP1_CgP1: A (N,3) ndarray of floats representing the
        moments (in the first Airplane's geometry axes, relative to the first Airplane's
        CG) on each of the solver's Panels. The units are in newton meters.
    :return: None
    """
    # Local imports for isinstance() checks (avoids loading all solvers at module
    # level).
    from . import (
        _steady_horseshoe_vortex_lattice_method,
        _steady_ring_vortex_lattice_method,
        _unsteady_ring_vortex_lattice_method,
    )

    if isinstance(
        solver,
        (
            _steady_horseshoe_vortex_lattice_method.SteadyHorseshoeVortexLatticeMethodSolver,
            _steady_ring_vortex_lattice_method.SteadyRingVortexLatticeMethodSolver,
        ),
    ):
        assert solver._airplanes is not None
        these_airplanes = solver._airplanes
        assert solver._operating_point is not None
        this_operating_point = solver._operating_point
    elif isinstance(
        solver,
        _unsteady_ring_vortex_lattice_method.UnsteadyRingVortexLatticeMethodSolver,
    ):
        assert solver._current_airplanes is not None
        these_airplanes = solver._current_airplanes
        assert solver._current_operating_point is not None
        this_operating_point = solver._current_operating_point
    else:
        raise ValueError(
            f"solver must be a SteadyHorseshoeVortexLatticeMethodSolver, "
            f"a SteadyRingVortexLatticeMethodSolver, or an "
            f"UnsteadyRingVortexLatticeMethodSolver."
        )

    if stackPanelForces_GP1.shape[0] != solver._num_panels:
        raise ValueError(
            f"The first dimension of stackPanelForces_GP1 must equal "
            f"solver._num_panels ({solver._num_panels}), "
            f"got {stackPanelForces_GP1.shape[0]}."
        )

    if stackPanelMoments_GP1_CgP1.shape[0] != solver._num_panels:
        raise ValueError(
            f"The first dimension of stackPanelMoments_GP1_CgP1 must equal "
            f"solver._num_panels ({solver._num_panels}), "
            f"got {stackPanelMoments_GP1_CgP1.shape[0]}."
        )

    # At zero speed, the freestream dynamic pressure is 0.0 and the load coefficients
    # are undefined. Dividing by NaN there makes every coefficient NaN, whether its load
    # is zero or not, without the inf values and RuntimeWarnings that dividing by 0.0
    # would produce.
    qInf__E = this_operating_point.qInf__E
    if qInf__E == 0.0:
        qInf__E = float("nan")
    T_pas_GP1_CgP1_to_W_CgP1 = this_operating_point.T_pas_GP1_CgP1_to_W_CgP1

    # Iterate through this solver's Panels.
    assert solver._panels is not None
    for panel_num, panel in enumerate(solver._panels):
        theseForces_GP1 = stackPanelForces_GP1[panel_num, :]
        theseMoments_GP1_CgP1 = stackPanelMoments_GP1_CgP1[panel_num, :]

        theseForces_W = _transformations.apply_T_to_vectors(
            T_pas_GP1_CgP1_to_W_CgP1, theseForces_GP1, is_position=False
        )
        theseMoments_W_CgP1 = _transformations.apply_T_to_vectors(
            T_pas_GP1_CgP1_to_W_CgP1, theseMoments_GP1_CgP1, is_position=False
        )

        # Update this Panel's loads.
        panel.forces_GP1 = theseForces_GP1
        panel.moments_GP1_CgP1 = theseMoments_GP1_CgP1
        panel.forces_W = theseForces_W
        panel.moments_W_CgP1 = theseMoments_W_CgP1

    # Initialize ndarrays to hold each Airplane's loads.
    stackAirplaneForces_GP1 = np.zeros((solver._num_airplanes, 3), dtype=float)
    stackAirplaneMoments_GP1_CgP1 = np.zeros((solver._num_airplanes, 3), dtype=float)

    # Iterate through each Airplane and find the total loads on each by summing up the
    # contributions from its Panels.
    for airplane_num, airplane in enumerate(these_airplanes):
        for wing in airplane.wings:
            assert wing._panels is not None
            for panel in np.ravel(wing._panels):
                stackAirplaneForces_GP1[airplane_num, :] += panel.forces_GP1
                stackAirplaneMoments_GP1_CgP1[airplane_num, :] += panel.moments_GP1_CgP1

    # Iterate through the Airplanes, find each one's total loads and load coefficients,
    # and record them.
    for airplane_num, airplane in enumerate(these_airplanes):
        theseAirplaneForces_GP1 = stackAirplaneForces_GP1[airplane_num]
        theseAirplaneMoments_GP1_CgP1 = stackAirplaneMoments_GP1_CgP1[airplane_num]

        theseAirplaneForces_W = _transformations.apply_T_to_vectors(
            T_pas_GP1_CgP1_to_W_CgP1,
            theseAirplaneForces_GP1,
            is_position=False,
        )
        theseAirplaneMoments_W_CgP1 = _transformations.apply_T_to_vectors(
            T_pas_GP1_CgP1_to_W_CgP1,
            theseAirplaneMoments_GP1_CgP1,
            is_position=False,
        )

        # Because every Airplane's geometry axes are parallel to the first Airplane's
        # geometry axes, the total force's components are identical in both, so the
        # total force (in this Airplane's geometry axes) is a relabeling of the total
        # force (in the first Airplane's geometry axes).
        theseAirplaneForces_G = theseAirplaneForces_GP1

        # Find the total moment (in this Airplane's geometry axes, relative to this
        # Airplane's CG). Changing a moment's reference point is a physical operation,
        # not a coordinate transformation: M_Cg = M_CgP1 - Cg_GP1_CgP1 x F_total, where
        # the cross product term is the moment of the total force applied at the first
        # Airplane's CG, taken relative to this Airplane's CG. The axes relabeling from
        # the first Airplane's geometry axes to this Airplane's geometry axes is free
        # because the axes are parallel. For the first Airplane, Cg_GP1_CgP1 is zero, so
        # the two moment variants coincide.
        theseAirplaneMoments_G_Cg = theseAirplaneMoments_GP1_CgP1 - np.cross(
            airplane.Cg_GP1_CgP1, theseAirplaneForces_GP1
        )

        # Find the total moment (in wind axes, relative to this Airplane's CG).
        # T_pas_GP1_CgP1_to_W_CgP1 preserves its reference point, so it is a pure
        # rotation, and because this Airplane's geometry axes are parallel to the first
        # Airplane's geometry axes, it is numerically identical to the matrix mapping in
        # homogeneous coordinates from this Airplane's geometry axes, relative to this
        # Airplane's CG to wind axes, relative to this Airplane's CG.
        theseAirplaneMoments_W_Cg = _transformations.apply_T_to_vectors(
            T_pas_GP1_CgP1_to_W_CgP1,
            theseAirplaneMoments_G_Cg,
            is_position=False,
        )

        # Calculate this Airplane's load coefficients.
        cFX_W = theseAirplaneForces_W[0] / qInf__E / airplane.s_ref
        cFY_W = theseAirplaneForces_W[1] / qInf__E / airplane.s_ref
        cFZ_W = theseAirplaneForces_W[2] / qInf__E / airplane.s_ref

        cMX_W_CgP1 = (
            theseAirplaneMoments_W_CgP1[0] / qInf__E / airplane.s_ref / airplane.b_ref
        )
        cMY_W_CgP1 = (
            theseAirplaneMoments_W_CgP1[1] / qInf__E / airplane.s_ref / airplane.c_ref
        )
        cMZ_W_CgP1 = (
            theseAirplaneMoments_W_CgP1[2] / qInf__E / airplane.s_ref / airplane.b_ref
        )

        cFX_G = theseAirplaneForces_G[0] / qInf__E / airplane.s_ref
        cFY_G = theseAirplaneForces_G[1] / qInf__E / airplane.s_ref
        cFZ_G = theseAirplaneForces_G[2] / qInf__E / airplane.s_ref

        cMX_G_Cg = (
            theseAirplaneMoments_G_Cg[0] / qInf__E / airplane.s_ref / airplane.b_ref
        )
        cMY_G_Cg = (
            theseAirplaneMoments_G_Cg[1] / qInf__E / airplane.s_ref / airplane.c_ref
        )
        cMZ_G_Cg = (
            theseAirplaneMoments_G_Cg[2] / qInf__E / airplane.s_ref / airplane.b_ref
        )

        cMX_W_Cg = (
            theseAirplaneMoments_W_Cg[0] / qInf__E / airplane.s_ref / airplane.b_ref
        )
        cMY_W_Cg = (
            theseAirplaneMoments_W_Cg[1] / qInf__E / airplane.s_ref / airplane.c_ref
        )
        cMZ_W_Cg = (
            theseAirplaneMoments_W_Cg[2] / qInf__E / airplane.s_ref / airplane.b_ref
        )

        # Record this Airplane's loads and load coefficients. The Airplane copies each
        # ndarray it is given.
        airplane._record_loads(
            forces_W=theseAirplaneForces_W,
            forceCoefficients_W=np.array([cFX_W, cFY_W, cFZ_W]),
            moments_W_CgP1=theseAirplaneMoments_W_CgP1,
            momentCoefficients_W_CgP1=np.array([cMX_W_CgP1, cMY_W_CgP1, cMZ_W_CgP1]),
            forces_G=theseAirplaneForces_G,
            forceCoefficients_G=np.array([cFX_G, cFY_G, cFZ_G]),
            moments_G_Cg=theseAirplaneMoments_G_Cg,
            momentCoefficients_G_Cg=np.array([cMX_G_Cg, cMY_G_Cg, cMZ_G_Cg]),
            moments_W_Cg=theseAirplaneMoments_W_Cg,
            momentCoefficients_W_Cg=np.array([cMX_W_Cg, cMY_W_Cg, cMZ_W_Cg]),
        )


def update_ring_vortex_solvers_panel_attributes(
    ring_vortex_solver: (
        _steady_ring_vortex_lattice_method.SteadyRingVortexLatticeMethodSolver
        | _unsteady_ring_vortex_lattice_method.UnsteadyRingVortexLatticeMethodSolver
    ),
    global_panel_position: int,
    panel: _panel.Panel,
    Frrvp_GP1_CgP1: np.ndarray,
    Flrvp_GP1_CgP1: np.ndarray,
    Blrvp_GP1_CgP1: np.ndarray,
    Brrvp_GP1_CgP1: np.ndarray,
) -> None:
    """Populates a ring vortex solver's attributes with the attributes of a given Panel.

    The four bound ring vortex corner points are passed in directly because, in general,
    they cannot be derived from the Panel alone. The caller is expected to have already
    resolved them (using neighboring Panels for non trailing edge Panels and a quarter
    chord projection for trailing edge Panels).

    :param ring_vortex_solver: The solver whose attributes are to be updated.
    :param global_panel_position: The position of the Panel with respect to the global
        array of Panels.
    :param panel: The Panel whose attributes will be used to update the solver's
        attributes.
    :param Frrvp_GP1_CgP1: A (3,) ndarray of floats representing the position of this
        Panel's bound ring vortex's front right point (in the first Airplane's geometry
        axes, relative to the first Airplane's CG). The units are in meters.
    :param Flrvp_GP1_CgP1: A (3,) ndarray of floats representing the position of this
        Panel's bound ring vortex's front left point (in the first Airplane's geometry
        axes, relative to the first Airplane's CG). The units are in meters.
    :param Blrvp_GP1_CgP1: A (3,) ndarray of floats representing the position of this
        Panel's bound ring vortex's back left point (in the first Airplane's geometry
        axes, relative to the first Airplane's CG). The units are in meters.
    :param Brrvp_GP1_CgP1: A (3,) ndarray of floats representing the position of this
        Panel's bound ring vortex's back right point (in the first Airplane's geometry
        axes, relative to the first Airplane's CG). The units are in meters.
    :return: None
    """
    assert ring_vortex_solver._panels is not None
    ring_vortex_solver._panels[global_panel_position] = panel
    assert ring_vortex_solver._stackUnitNormals_GP1 is not None
    ring_vortex_solver._stackUnitNormals_GP1[global_panel_position, :] = (
        panel.unitNormal_GP1
    )
    assert ring_vortex_solver._panel_areas is not None
    ring_vortex_solver._panel_areas[global_panel_position] = panel.area
    assert ring_vortex_solver._stackCpp_GP1_CgP1 is not None
    ring_vortex_solver._stackCpp_GP1_CgP1[global_panel_position, :] = panel.Cpp_GP1_CgP1

    # Bound ring vortex corner points. The right leg goes from the back right corner to
    # the front right corner, the front leg from front right to front left, the left leg
    # from front left to back left, and the back leg from back left to back right.
    assert ring_vortex_solver._stackBrbrvp_GP1_CgP1 is not None
    ring_vortex_solver._stackBrbrvp_GP1_CgP1[global_panel_position, :] = Brrvp_GP1_CgP1
    assert ring_vortex_solver._stackFrbrvp_GP1_CgP1 is not None
    ring_vortex_solver._stackFrbrvp_GP1_CgP1[global_panel_position, :] = Frrvp_GP1_CgP1
    assert ring_vortex_solver._stackFlbrvp_GP1_CgP1 is not None
    ring_vortex_solver._stackFlbrvp_GP1_CgP1[global_panel_position, :] = Flrvp_GP1_CgP1
    assert ring_vortex_solver._stackBlbrvp_GP1_CgP1 is not None
    ring_vortex_solver._stackBlbrvp_GP1_CgP1[global_panel_position, :] = Blrvp_GP1_CgP1

    # Bound line vortex leg center points and direction vectors, derived from the corner
    # points.
    assert ring_vortex_solver._stackCblvpr_GP1_CgP1 is not None
    ring_vortex_solver._stackCblvpr_GP1_CgP1[global_panel_position, :] = 0.5 * (
        Brrvp_GP1_CgP1 + Frrvp_GP1_CgP1
    )
    assert ring_vortex_solver._stackRbrv_GP1 is not None
    ring_vortex_solver._stackRbrv_GP1[global_panel_position, :] = (
        Frrvp_GP1_CgP1 - Brrvp_GP1_CgP1
    )
    assert ring_vortex_solver._stackCblvpf_GP1_CgP1 is not None
    ring_vortex_solver._stackCblvpf_GP1_CgP1[global_panel_position, :] = 0.5 * (
        Frrvp_GP1_CgP1 + Flrvp_GP1_CgP1
    )
    assert ring_vortex_solver._stackFbrv_GP1 is not None
    ring_vortex_solver._stackFbrv_GP1[global_panel_position, :] = (
        Flrvp_GP1_CgP1 - Frrvp_GP1_CgP1
    )
    assert ring_vortex_solver._stackCblvpl_GP1_CgP1 is not None
    ring_vortex_solver._stackCblvpl_GP1_CgP1[global_panel_position, :] = 0.5 * (
        Flrvp_GP1_CgP1 + Blrvp_GP1_CgP1
    )
    assert ring_vortex_solver._stackLbrv_GP1 is not None
    ring_vortex_solver._stackLbrv_GP1[global_panel_position, :] = (
        Blrvp_GP1_CgP1 - Flrvp_GP1_CgP1
    )
    assert ring_vortex_solver._stackCblvpb_GP1_CgP1 is not None
    ring_vortex_solver._stackCblvpb_GP1_CgP1[global_panel_position, :] = 0.5 * (
        Blrvp_GP1_CgP1 + Brrvp_GP1_CgP1
    )
    assert ring_vortex_solver._stackBbrv_GP1 is not None
    ring_vortex_solver._stackBbrv_GP1[global_panel_position, :] = (
        Brrvp_GP1_CgP1 - Blrvp_GP1_CgP1
    )

    assert ring_vortex_solver._panel_is_trailing_edge is not None
    ring_vortex_solver._panel_is_trailing_edge[global_panel_position] = (
        panel.is_trailing_edge
    )
    assert ring_vortex_solver._panel_is_leading_edge is not None
    ring_vortex_solver._panel_is_leading_edge[global_panel_position] = (
        panel.is_leading_edge
    )
    assert ring_vortex_solver._panel_is_right_edge is not None
    ring_vortex_solver._panel_is_right_edge[global_panel_position] = panel.is_right_edge
    assert ring_vortex_solver._panel_is_left_edge is not None
    ring_vortex_solver._panel_is_left_edge[global_panel_position] = panel.is_left_edge

    # Check if this Panel is on the trailing edge. If so, calculate its streamline seed
    # point (in the first Airplane's geometry axes, relative to the first Airplane's CG)
    # and add it to the solver's ndarray of streamline seed points.
    if panel.is_trailing_edge:
        assert ring_vortex_solver._stackSeedPoints_GP1_CgP1 is not None
        assert panel.Brpp_GP1_CgP1 is not None
        assert panel.Blpp_GP1_CgP1 is not None
        ring_vortex_solver._stackSeedPoints_GP1_CgP1 = np.vstack(
            (
                ring_vortex_solver._stackSeedPoints_GP1_CgP1,
                panel.Blpp_GP1_CgP1 + 0.5 * (panel.Brpp_GP1_CgP1 - panel.Blpp_GP1_CgP1),
            )
        )


def calculate_steady_freestream_wing_influences(
    steady_solver: (
        _steady_horseshoe_vortex_lattice_method.SteadyHorseshoeVortexLatticeMethodSolver
        | _steady_ring_vortex_lattice_method.SteadyRingVortexLatticeMethodSolver
    ),
) -> None:
    """Finds and sets the vector of freestream Wing influence coefficients associated
    with a steady solver. These coefficients are the normal velocity (in the first
    Airplane's geometry axes, observed from the Earth frame) at every collocation point
    due solely to the freestream.

    :param steady_solver: The steady solver for which to calculate the freestream Wing
        influences.
    :return: None
    """
    # Take the batch dot product of the freestream velocity (in the first Airplane's
    # geometry axes, observed from the Earth frame) with each of the N Panel's unit
    # normal vectors (in the first Airplane's geometry axes). This is now the solver's
    # (N,) ndarray of freestream Wing influence coefficients.
    steady_solver._stackFreestreamWingInfluences__E = np.einsum(
        "ij,j->i",
        steady_solver._stackUnitNormals_GP1,
        steady_solver._vInf_GP1__E,
    )


@njit(cache=True, fastmath=False)
def numba_1d_explicit_cross(
    stackVectors1_A: np.ndarray, stackVectors2_A: np.ndarray
) -> np.ndarray:
    """Takes in two ndarrays, each of which contain N (3,) vectors and returns the cross
    products of the two vectors at each of the N positions.

    This function has been optimized for JIT compilation using Numba.

    **Citation:**

    Adapted from:
    https://stackoverflow.com/a/66757029/13240504

    Author: Jerome Richard

    Date of retrieval: 03/23/2021

    :param stackVectors1_A: The (N,3) ndarray of floats representing the first N vectors
        (in A axes).
    :param stackVectors2_A: The (N,3) ndarray of floats representing the second N
        vectors (in A axes).
    :return: The (N,3) ndarray of floats representing the cross products (in A axes) of
        the two vectors at each of the N positions.
    """
    num_vectors = stackVectors1_A.shape[0]
    stackCrossProducts = np.zeros((num_vectors, 3), dtype=float)
    for i in range(num_vectors):
        stackCrossProducts[i, 0] = (
            stackVectors1_A[i, 1] * stackVectors2_A[i, 2]
            - stackVectors1_A[i, 2] * stackVectors2_A[i, 1]
        )
        stackCrossProducts[i, 1] = (
            stackVectors1_A[i, 2] * stackVectors2_A[i, 0]
            - stackVectors1_A[i, 0] * stackVectors2_A[i, 2]
        )
        stackCrossProducts[i, 2] = (
            stackVectors1_A[i, 0] * stackVectors2_A[i, 1]
            - stackVectors1_A[i, 1] * stackVectors2_A[i, 0]
        )
    return stackCrossProducts


@njit(cache=True, fastmath=False)
def interp_between_points(
    stackStartPoints_A_a: np.ndarray,
    stackEndPoints_A_a: np.ndarray,
    norm_spacings: np.ndarray,
) -> np.ndarray:
    """Returns the (M,N,3) grid of points between M pairs of (3,) points given a ndarray
    of N normalized spacings.

    :param stackStartPoints_A_a: The (M,3) ndarray of floats representing the positions
        of the M start points (in A axes, relative to point a). The units are in meters.
    :param stackEndPoints_A_a: The (M,3) ndarray of floats representing the positions of
        the M end points (in A axes, relative to point a). The units are in meters.
    :param norm_spacings: The (N,) ndarray of floats representing the N normalized
        spacing values between the start and end points. The values are unitless and
        must be normalized to lie in the range from 0.0 to 1.0.
    :return: The (M,N,3) ndarray of floats representing the positions of the MxN
        interpolated points (in A axes, relative to point a). The units are in meters.
    """
    m = stackStartPoints_A_a.shape[0]
    n = norm_spacings.size

    gridInterpolatedPoints_A_a = np.zeros((m, n, 3), dtype=float)

    for i in range(m):
        startPoint_A_a = stackStartPoints_A_a[i, :]
        endPoint_A_a = stackEndPoints_A_a[i, :]

        vector_A = endPoint_A_a - startPoint_A_a

        for j in range(n):
            norm_spacing = norm_spacings[j]

            scaledVector_A = norm_spacing * vector_A

            gridInterpolatedPoints_A_a[i, j, :] = startPoint_A_a + scaledVector_A

    return gridInterpolatedPoints_A_a


def format_duration(total_seconds: float, left_pad: bool = False) -> str:
    """Formats a duration as an hours, minutes, and seconds string.

    The seconds portion is always less than 60 and is formatted with three significant
    figures. The hours and minutes portions are dropped if the duration's magnitude is
    less than one minute, and the hours portion is dropped if the magnitude is less than
    one hour (which also drops the comma before the "and"). A magnitude of at least 1000
    hours is formatted as hours alone with three significant figures. A negative
    duration is formatted as its magnitude with a negative sign on the largest unit. A
    seconds remainder that rounds to 60 at three significant figures is carried into the
    minutes place, and a resulting 60 minutes is carried into the hours place.

    :param total_seconds: The duration to format. The units are in seconds.
    :param left_pad: Determines whether the result is left-padded with spaces to a
        constant width, so the durations on successive log lines align. The default is
        False.
    :return: The formatted duration.
    """
    seconds_per_minute = 60.0
    seconds_per_hour = 3600.0
    max_whole_hours = 1000

    sign = "-" if total_seconds < 0.0 else ""
    magnitude_seconds = abs(total_seconds)

    if magnitude_seconds >= max_whole_hours * seconds_per_hour:
        formatted_duration = sign + f"{magnitude_seconds / seconds_per_hour:#.3G} hr"
    else:
        num_hours = int(magnitude_seconds // seconds_per_hour)
        num_minutes = int(magnitude_seconds % seconds_per_hour // seconds_per_minute)
        seconds_str = f"{magnitude_seconds % seconds_per_minute:#.3G}"

        # Carry a seconds remainder that rounds to 60 at three significant figures into
        # the minutes place, and a resulting 60 minutes into the hours place.
        if float(seconds_str) >= seconds_per_minute:
            seconds_str = f"{0.0:#.3G}"
            num_minutes += 1
            if num_minutes == 60:
                num_minutes = 0
                num_hours += 1

        if num_hours >= max_whole_hours:
            formatted_duration = sign + f"{float(num_hours):#.3G} hr"
        elif num_hours > 0:
            formatted_duration = (
                sign + f"{num_hours} hr, {num_minutes} min, and {seconds_str} s"
            )
        elif num_minutes > 0:
            formatted_duration = sign + f"{num_minutes} min and {seconds_str} s"
        else:
            formatted_duration = sign + f"{seconds_str} s"

    if left_pad:
        return formatted_duration.rjust(DURATION_PAD_WIDTH)
    return formatted_duration


# Guards the process-wide BLAS thread limit that a solve loop installs. A BLAS library
# has one thread count per process, and threadpoolctl neither locks nor reference
# counts, so two overlapping limits each record the other's width as the original to
# restore. An out of order unwind then leaves the process pinned to a single BLAS thread
# for the rest of its life, which is silent and slows everything that follows.
# Concurrent runs also want conflicting widths, since a small run wants 1 thread and a
# large one wants the full pool, and one process cannot hold both. Rather than corrupt
# the process quietly, or serialize every run to accommodate a case that cannot pay off
# anyway (the compiled kernels hold the GIL, so threads never speed the solvers up), a
# second concurrent solve loop raises.
#
# Forking after a solve that has initialized Numba's GNU OpenMP layer would abort at the
# child kernel launch (omppool.cpp parallel_for, GCC off-Windows only). The child
# survives fork, so the parent cannot veto via before-fork hooks. Instead, an
# after_in_child hook flags children that inherited a live "omp" layer, and the solve
# guard raises on entry in that child. Plain fork work and subprocess stay unaffected.
# The hook is registered only on Linux, the one platform whose Numba wheels build the
# layer with GCC. The macOS wheels build it with clang against LLVM's libomp, which
# resets itself in the child, and Windows has no fork.
solve_loop_lock = threading.Lock()
solve_loop_owner: str | None = None
solve_loop_limiter: threadpoolctl.threadpool_limits | None = None
forked_from_omp_process = False


def flag_forked_child() -> None:
    global forked_from_omp_process
    try:
        threading_layer = numba.threading_layer()
    except ValueError:
        return
    if threading_layer == "omp":
        forked_from_omp_process = True


if sys.platform.startswith("linux"):
    os.register_at_fork(after_in_child=flag_forked_child)


@contextmanager
def solve_loop_thread_limits(num_panels: int) -> Iterator[None]:
    """Sets the BLAS threading for a solver run's solve loop, for the duration of a with
    block.

    Below the threshold Panel count, the BLAS libraries are limited to 1 thread, because
    a multi-threaded solve's post-work spin window would otherwise tax the parallel
    kernel launches between solves. At or above the threshold, they are left at full
    width.

    Enter this once around a run's entire solve loop, not per solve: entering scans the
    process's loaded libraries, which is too slow to repeat every time step, and the
    wider scope silences any stray BLAS activity between solves.

    Only one solve loop may be active per process. A second one entered while the first
    is still running raises, rather than silently corrupting the process-wide BLAS
    thread count that both would be saving and restoring. Run simulations in parallel
    with separate processes using the "spawn" or "forkserver" start method (for example,
    mp_context=multiprocessing.get_context("spawn") for ProcessPoolExecutor) rather than
    with separate threads or with fork-method multiprocessing after a solve has run.
    Forking after a solve that has initialized Numba's GNU OpenMP layer would abort at
    the child kernel launch on GCC Linux builds, so a forked child that inherited a live
    "omp" layer raises here instead.

    threadpoolctl cannot control Apple's Accelerate BLAS, so the limit is a silent no-op
    there. This is acceptable because Accelerate parks idle threads quickly instead of
    spin-waiting, so it doesn't exhibit the pathology the limit exists to prevent.

    :param num_panels: A positive int representing the run's total Panel count, which is
        also the size of the linear system being solved (the system has one row per
        Panel).
    :raises RuntimeError: If a solver run is already in progress in this process, or if
        the process is a forked child that inherited a live GNU OpenMP layer.
    :return: None
    """
    global solve_loop_owner, solve_loop_limiter

    this_thread = threading.current_thread().name

    with solve_loop_lock:
        if forked_from_omp_process:
            raise RuntimeError(
                "This process is a forked child that inherited a live GNU OpenMP "
                "layer from its parent after a solver run. Fork-method "
                "multiprocessing cannot be used after a solve has run in the "
                "parent process, because the child would abort at its first "
                'parallel kernel launch on GCC Linux builds. Use the "spawn" or '
                '"forkserver" start method instead, for example '
                'mp_context=multiprocessing.get_context("spawn") for '
                "ProcessPoolExecutor, or create worker processes before the first "
                "solve."
            )
        if solve_loop_owner is not None:
            raise RuntimeError(
                f"A solver run is already in progress in thread "
                f'"{solve_loop_owner}", and thread "{this_thread}" tried to start '
                f"another. Ptera Software's solvers cannot run concurrently within one "
                f"process, because limiting the BLAS thread pool around a run's linear "
                f"solves changes process-wide state that concurrent runs would corrupt, "
                f"silently capping the process at a single BLAS thread. Run simulations "
                f'in parallel with separate processes using the "spawn" or '
                f'"forkserver" start method, for example '
                f'mp_context=multiprocessing.get_context("spawn") for '
                f"ProcessPoolExecutor, rather than with separate threads or with "
                f"fork-method multiprocessing after a solve has run. Threads "
                f"would not speed the solvers up in any case, because the compiled "
                f"Biot-Savart kernels hold the global interpreter lock."
            )

        solve_loop_owner = this_thread
        if num_panels < SOLVE_THREAD_THRESHOLD:
            solve_loop_limiter = threadpoolctl.threadpool_limits(
                limits=1, user_api="blas"
            )

    try:
        yield
    finally:
        with solve_loop_lock:
            if solve_loop_limiter is not None:
                solve_loop_limiter.restore_original_limits()
                solve_loop_limiter = None
            solve_loop_owner = None
