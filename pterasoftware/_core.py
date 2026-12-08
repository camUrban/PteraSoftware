"""Contains the core classes for the movement and problem hierarchies."""

from __future__ import annotations

import copy
import math
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from . import _geometry, _logging
from . import _operating_point as operating_point_mod
from . import _oscillation, _parameter_validation, _transformations

if TYPE_CHECKING:
    from . import _problems

logger = _logging.get_logger("core")

# The relative tolerance within which a ratio of two float quantities counts as a whole
# number, such as the number of cycles of a period in the LCM period or the number of
# time steps in a span of time. It sits four orders of magnitude above float64 epsilon
# (1e-16), so it absorbs the rounding in quantities computed through a few arithmetic
# operations. A mismatch this small cannot come from quantities that truly differ, so
# they are otherwise taken exactly as given.
WHOLE_NUMBER_RELATIVE_TOLERANCE: float = 1e-12

# The maximum number of cycles that any one motion may complete in one LCM period.
# Periods whose only common multiples lie beyond this are treated as incommensurate.
MAX_CYCLES_PER_LCM_PERIOD: int = 1000


def ceil_within_tolerance(ratio: float) -> int:
    """Rounds a ratio up to a whole number, unless float rounding alone separates it
    from one.

    A ratio that is a whole number in exact arithmetic can land just above that number
    in floats, and math.ceil then returns the next whole number. This function instead
    returns the nearest whole number if the ratio differs from it by at most
    WHOLE_NUMBER_RELATIVE_TOLERANCE times that whole number. Otherwise, it rounds up.

    :param ratio: The ratio to round. It must be a non negative float.
    :return: The smallest whole number that is at least the ratio, to within the
        tolerance.
    """
    nearest_whole_number = round(ratio)
    if (
        abs(ratio - nearest_whole_number)
        <= WHOLE_NUMBER_RELATIVE_TOLERANCE * nearest_whole_number
    ):
        return nearest_whole_number
    return math.ceil(ratio)


def lcm_multiple(periods: list[float]) -> float:
    """Calculates the least common multiple of multiple periods.

    The LCM period is the smallest whole multiple of the longest period that holds a
    whole number of cycles of every other period. A span holds a whole number of cycles
    of a period if their ratio differs from a whole number by at most
    WHOLE_NUMBER_RELATIVE_TOLERANCE times that whole number, which itself is at most
    MAX_CYCLES_PER_LCM_PERIOD. The tolerance only absorbs float rounding, so equal
    periods return that period unchanged. Periods with no such multiple are
    incommensurate, and raise a ValueError.

    :param periods: A list of periods in seconds. Periods of 0.0 are ignored.
    :return: The LCM of all the non zero periods in seconds. Returns 0.0 if there are no
        non zero periods.
    """
    unique_periods = sorted({period for period in periods if period != 0.0})
    if not unique_periods:
        return 0.0

    # The LCM period is a whole multiple of every period, including the longest one, so
    # test each whole multiple of the longest period in ascending order.
    max_period = unique_periods[-1]
    for multiple in range(1, MAX_CYCLES_PER_LCM_PERIOD + 1):
        candidate_period = multiple * max_period

        is_lcm_period = True
        for period in unique_periods:
            num_cycles = candidate_period / period
            nearest_num_cycles = round(num_cycles)
            if (
                nearest_num_cycles > MAX_CYCLES_PER_LCM_PERIOD
                or abs(num_cycles - nearest_num_cycles)
                > WHOLE_NUMBER_RELATIVE_TOLERANCE * nearest_num_cycles
            ):
                is_lcm_period = False
                break

        if is_lcm_period:
            return candidate_period

    raise ValueError(
        f"The motion periods {unique_periods} (in seconds) are incommensurate. No "
        "span of time holds a whole number of cycles of every period, with at most "
        f"{MAX_CYCLES_PER_LCM_PERIOD} cycles of any one period, so the motion never "
        "repeats and has no cycle to average over. Check for periods that are rounded "
        "approximations of each other's multiples (for example, 0.333333 and 0.666667 "
        "in place of 1 / 3 and 2 / 3)."
    )


class CoreOperatingPointMovement:
    """A core class used to contain the shared foundation of OperatingPointMovement and
    its feature variant siblings.

    See OperatingPointMovement for full documentation of the shared interface.

    CoreOperatingPointMovement holds the base OperatingPoint and oscillation parameters,
    and provides _generate_operating_point_at_time_step() for creating OperatingPoints
    one step at a time.
    """

    __slots__ = (
        "_base_operating_point",
        "_ampVCg__E",
        "_periodVCg__E",
        "_spacingVCg__E",
        "_phaseVCg__E",
        "_max_period_cache",
    )

    def __init__(
        self,
        base_operating_point: operating_point_mod.OperatingPoint,
        ampVCg__E: float | int = 0.0,
        periodVCg__E: float | int = 0.0,
        spacingVCg__E: str | Callable[[float], float] = "sine",
        phaseVCg__E: float | int = 0.0,
    ) -> None:
        """The initialization method.

        See OperatingPointMovement's initialization method for full parameter
        descriptions.

        :param base_operating_point: The base OperatingPoint.
        :param ampVCg__E: The amplitude of vCg__E oscillation in meters per second.
        :param periodVCg__E: The period of vCg__E oscillation in seconds.
        :param spacingVCg__E: The spacing type: "sine", "uniform", or a callable.
        :param phaseVCg__E: The phase offset in degrees.
        :return: None
        """
        # Validate and store immutable attributes.
        if not isinstance(base_operating_point, operating_point_mod.OperatingPoint):
            raise TypeError("base_operating_point must be an OperatingPoint")
        self._base_operating_point = base_operating_point

        self._ampVCg__E = _parameter_validation.number_in_range_return_float(
            ampVCg__E, "ampVCg__E", min_val=0.0, min_inclusive=True
        )

        periodVCg__E = _parameter_validation.number_in_range_return_float(
            periodVCg__E, "periodVCg__E", min_val=0.0, min_inclusive=True
        )
        if self._ampVCg__E == 0 and periodVCg__E != 0:
            raise ValueError("If ampVCg__E is 0.0, then periodVCg__E must also be 0.0.")
        self._periodVCg__E = periodVCg__E

        if isinstance(spacingVCg__E, str):
            if spacingVCg__E not in ["sine", "uniform"]:
                raise ValueError(
                    f'spacingVCg__E must be "sine", "uniform", or a callable, '
                    f'got string "{spacingVCg__E}".'
                )
        elif not callable(spacingVCg__E):
            raise TypeError(
                f'spacingVCg__E must be "sine", "uniform", or a callable, got '
                f"{type(spacingVCg__E).__name__}."
            )
        self._spacingVCg__E = spacingVCg__E

        phaseVCg__E = _parameter_validation.number_in_range_return_float(
            phaseVCg__E, "phaseVCg__E", -180.0, False, 180.0, True
        )
        if self._ampVCg__E == 0 and phaseVCg__E != 0:
            raise ValueError("If ampVCg__E is 0.0, then phaseVCg__E must also be 0.0.")
        self._phaseVCg__E = phaseVCg__E

        # Initialize the cache for the property derived from the immutable attributes.
        self._max_period_cache: float | None = None

    # --- Immutable: read only properties ---
    @property
    def base_operating_point(self) -> operating_point_mod.OperatingPoint:
        return self._base_operating_point

    @property
    def ampVCg__E(self) -> float:
        return self._ampVCg__E

    @property
    def periodVCg__E(self) -> float:
        return self._periodVCg__E

    @property
    def spacingVCg__E(self) -> str | Callable[[float], float]:
        return self._spacingVCg__E

    @property
    def phaseVCg__E(self) -> float:
        return self._phaseVCg__E

    # --- Immutable derived: manual lazy caching ---
    @property
    def _max_period(self) -> float:
        """The longest period of this OperatingPoint's motion.

        :return: The longest period in seconds. If the motion is static, this will be
            0.0.
        """
        if self._max_period_cache is None:
            self._max_period_cache = self._periodVCg__E
        return self._max_period_cache

    # --- Other methods ---
    def _generate_operating_point_at_time_step(
        self, step: int, delta_time: float | int
    ) -> operating_point_mod.OperatingPoint:
        """Creates the OperatingPoint at a single time step.

        :param step: The time step index. Must be a non negative int.
        :param delta_time: The time between each time step in seconds. Must be a
            positive number (int or float).
        :return: The OperatingPoint at this time step.
        """
        time = step * delta_time

        # Evaluate the oscillating function for VCg__E.
        if self._spacingVCg__E == "sine":
            this_vCg__E = _oscillation.oscillating_sin_at_time(
                amp=self._ampVCg__E,
                period=self._periodVCg__E,
                phase=self._phaseVCg__E,
                base=self._base_operating_point.vCg__E,
                time=time,
            )
        elif self._spacingVCg__E == "uniform":
            this_vCg__E = _oscillation.oscillating_lin_at_time(
                amp=self._ampVCg__E,
                period=self._periodVCg__E,
                phase=self._phaseVCg__E,
                base=self._base_operating_point.vCg__E,
                time=time,
            )
        elif callable(self._spacingVCg__E):
            this_vCg__E = _oscillation.oscillating_custom_at_time(
                amp=self._ampVCg__E,
                period=self._periodVCg__E,
                phase=self._phaseVCg__E,
                base=self._base_operating_point.vCg__E,
                time=time,
                custom_function=self._spacingVCg__E,
            )
        else:
            raise ValueError(f"Invalid spacing value: {self._spacingVCg__E}")

        return operating_point_mod.OperatingPoint(
            rho=self._base_operating_point.rho,
            vCg__E=this_vCg__E,
            alpha=self._base_operating_point.alpha,
            beta=self._base_operating_point.beta,
            externalFX_W=self._base_operating_point.externalFX_W,
            nu=self._base_operating_point.nu,
            angles_E_to_BP1_izyx=self._base_operating_point.angles_E_to_BP1_izyx,
            CgP1_E_Eo=self._base_operating_point.CgP1_E_Eo,
            surfaceNormal_E=self._base_operating_point.surfaceNormal_E,
            surfacePoint_E_Eo=self._base_operating_point.surfacePoint_E_Eo,
            g_E=self._base_operating_point.g_E,
            omegas_BP1__E=self._base_operating_point.omegas_BP1__E,
        )

    def _generate_operating_points(
        self, num_steps: int, delta_time: float | int
    ) -> list[operating_point_mod.OperatingPoint]:
        """Creates the OperatingPoint at each time step, and returns them in a list.

        :param num_steps: The number of time steps in this movement. It must be a
            positive int.
        :param delta_time: The time between each time step. It must be a positive number
            (int or float), and will be converted internally to a float. The units are
            in seconds.
        :return: The list of OperatingPoints associated with this movement.
        """
        num_steps = _parameter_validation.int_in_range_return_int(
            num_steps,
            "num_steps",
            min_val=1,
            min_inclusive=True,
        )
        delta_time = _parameter_validation.number_in_range_return_float(
            delta_time, "delta_time", min_val=0.0, min_inclusive=False
        )

        operating_points = []
        for step in range(num_steps):
            operating_points.append(
                self._generate_operating_point_at_time_step(step, delta_time)
            )

        return operating_points


class CoreWingCrossSectionMovement:
    """A core class used to contain the shared foundation of WingCrossSectionMovement
    and its feature variant siblings.

    See WingCrossSectionMovement for full documentation of the shared interface.

    CoreWingCrossSectionMovement holds the base WingCrossSection and oscillation
    parameters, and provides _generate_wing_cross_section_at_time_step() for creating
    WingCrossSections one step at a time.
    """

    __slots__ = (
        "_base_wing_cross_section",
        "_ampLp_Wcsp_Lpp",
        "_periodLp_Wcsp_Lpp",
        "_spacingLp_Wcsp_Lpp",
        "_phaseLp_Wcsp_Lpp",
        "_ampAngles_Wcsp_to_Wcs_ixyz",
        "_periodAngles_Wcsp_to_Wcs_ixyz",
        "_spacingAngles_Wcsp_to_Wcs_ixyz",
        "_phaseAngles_Wcsp_to_Wcs_ixyz",
        "_all_periods_cache",
        "_max_period_cache",
    )

    def __init__(
        self,
        base_wing_cross_section: _geometry.wing_cross_section.WingCrossSection,
        ampLp_Wcsp_Lpp: np.ndarray | Sequence[float | int] = (0.0, 0.0, 0.0),
        periodLp_Wcsp_Lpp: np.ndarray | Sequence[float | int] = (0.0, 0.0, 0.0),
        spacingLp_Wcsp_Lpp: np.ndarray | Sequence[str | Callable[[float], float]] = (
            "sine",
            "sine",
            "sine",
        ),
        phaseLp_Wcsp_Lpp: np.ndarray | Sequence[float | int] = (0.0, 0.0, 0.0),
        ampAngles_Wcsp_to_Wcs_ixyz: np.ndarray | Sequence[float | int] = (
            0.0,
            0.0,
            0.0,
        ),
        periodAngles_Wcsp_to_Wcs_ixyz: np.ndarray | Sequence[float | int] = (
            0.0,
            0.0,
            0.0,
        ),
        spacingAngles_Wcsp_to_Wcs_ixyz: (
            np.ndarray | Sequence[str | Callable[[float], float]]
        ) = (
            "sine",
            "sine",
            "sine",
        ),
        phaseAngles_Wcsp_to_Wcs_ixyz: np.ndarray | Sequence[float | int] = (
            0.0,
            0.0,
            0.0,
        ),
    ) -> None:
        """The initialization method.

        See WingCrossSectionMovement's initialization method for full parameter
        descriptions.

        :param base_wing_cross_section: The base WingCrossSection.
        :param ampLp_Wcsp_Lpp: The amplitudes of Lp_Wcsp_Lpp oscillation in meters.
        :param periodLp_Wcsp_Lpp: The periods of Lp_Wcsp_Lpp oscillation in seconds.
        :param spacingLp_Wcsp_Lpp: The spacing types for Lp_Wcsp_Lpp oscillation.
        :param phaseLp_Wcsp_Lpp: The phase offsets of Lp_Wcsp_Lpp oscillation in
            degrees.
        :param ampAngles_Wcsp_to_Wcs_ixyz: The amplitudes of angles_Wcsp_to_Wcs_ixyz
            oscillation in degrees.
        :param periodAngles_Wcsp_to_Wcs_ixyz: The periods of angles_Wcsp_to_Wcs_ixyz
            oscillation in seconds.
        :param spacingAngles_Wcsp_to_Wcs_ixyz: The spacing types for
            angles_Wcsp_to_Wcs_ixyz oscillation.
        :param phaseAngles_Wcsp_to_Wcs_ixyz: The phase offsets of
            angles_Wcsp_to_Wcs_ixyz oscillation in degrees.
        :return: None
        """
        # Validate and store immutable attributes. Set those that are numpy arrays to be
        # read only.
        if not isinstance(
            base_wing_cross_section,
            _geometry.wing_cross_section.WingCrossSection,
        ):
            raise TypeError("base_wing_cross_section must be a WingCrossSection.")
        self._base_wing_cross_section = base_wing_cross_section

        ampLp_Wcsp_Lpp = _parameter_validation.threeD_number_vectorLike_return_float(
            ampLp_Wcsp_Lpp, "ampLp_Wcsp_Lpp"
        )
        if not np.all(ampLp_Wcsp_Lpp >= 0.0):
            raise ValueError("All elements in ampLp_Wcsp_Lpp must be non negative.")
        self._ampLp_Wcsp_Lpp = ampLp_Wcsp_Lpp
        self._ampLp_Wcsp_Lpp.flags.writeable = False

        periodLp_Wcsp_Lpp = _parameter_validation.threeD_number_vectorLike_return_float(
            periodLp_Wcsp_Lpp, "periodLp_Wcsp_Lpp"
        )
        if not np.all(periodLp_Wcsp_Lpp >= 0.0):
            raise ValueError("All elements in periodLp_Wcsp_Lpp must be non negative.")
        for period_index, period in enumerate(periodLp_Wcsp_Lpp):
            amp = self._ampLp_Wcsp_Lpp[period_index]
            if amp == 0 and period != 0:
                raise ValueError(
                    "If an element in ampLp_Wcsp_Lpp is 0.0, the "
                    "corresponding element in periodLp_Wcsp_Lpp must be "
                    "also be 0.0."
                )
        self._periodLp_Wcsp_Lpp = periodLp_Wcsp_Lpp
        self._periodLp_Wcsp_Lpp.flags.writeable = False

        # Store as tuple to prevent external mutation.
        self._spacingLp_Wcsp_Lpp = (
            _parameter_validation.threeD_spacing_vectorLike_return_tuple(
                spacingLp_Wcsp_Lpp, "spacingLp_Wcsp_Lpp"
            )
        )

        phaseLp_Wcsp_Lpp = _parameter_validation.threeD_number_vectorLike_return_float(
            phaseLp_Wcsp_Lpp, "phaseLp_Wcsp_Lpp"
        )
        if not (
            np.all(phaseLp_Wcsp_Lpp > -180.0) and np.all(phaseLp_Wcsp_Lpp <= 180.0)
        ):
            raise ValueError(
                "All elements in phaseLp_Wcsp_Lpp must be in the range "
                "(-180.0, 180.0]."
            )
        for phase_index, phase in enumerate(phaseLp_Wcsp_Lpp):
            amp = self._ampLp_Wcsp_Lpp[phase_index]
            if amp == 0 and phase != 0:
                raise ValueError(
                    "If an element in ampLp_Wcsp_Lpp is 0.0, the "
                    "corresponding element in phaseLp_Wcsp_Lpp must be "
                    "also be 0.0."
                )
        self._phaseLp_Wcsp_Lpp = phaseLp_Wcsp_Lpp
        self._phaseLp_Wcsp_Lpp.flags.writeable = False

        ampAngles_Wcsp_to_Wcs_ixyz = (
            _parameter_validation.threeD_number_vectorLike_return_float(
                ampAngles_Wcsp_to_Wcs_ixyz, "ampAngles_Wcsp_to_Wcs_ixyz"
            )
        )
        if not (
            np.all(ampAngles_Wcsp_to_Wcs_ixyz >= 0.0)
            and np.all(ampAngles_Wcsp_to_Wcs_ixyz <= 180.0)
        ):
            raise ValueError(
                "All elements in ampAngles_Wcsp_to_Wcs_ixyz must be in "
                "the range [0.0, 180.0]."
            )
        self._ampAngles_Wcsp_to_Wcs_ixyz = ampAngles_Wcsp_to_Wcs_ixyz
        self._ampAngles_Wcsp_to_Wcs_ixyz.flags.writeable = False

        periodAngles_Wcsp_to_Wcs_ixyz = (
            _parameter_validation.threeD_number_vectorLike_return_float(
                periodAngles_Wcsp_to_Wcs_ixyz,
                "periodAngles_Wcsp_to_Wcs_ixyz",
            )
        )
        if not np.all(periodAngles_Wcsp_to_Wcs_ixyz >= 0.0):
            raise ValueError(
                "All elements in periodAngles_Wcsp_to_Wcs_ixyz must be non negative."
            )
        for period_index, period in enumerate(periodAngles_Wcsp_to_Wcs_ixyz):
            amp = self._ampAngles_Wcsp_to_Wcs_ixyz[period_index]
            if amp == 0 and period != 0:
                raise ValueError(
                    "If an element in ampAngles_Wcsp_to_Wcs_ixyz is 0.0, "
                    "the corresponding element in "
                    "periodAngles_Wcsp_to_Wcs_ixyz must be also be 0.0."
                )
        self._periodAngles_Wcsp_to_Wcs_ixyz = periodAngles_Wcsp_to_Wcs_ixyz
        self._periodAngles_Wcsp_to_Wcs_ixyz.flags.writeable = False

        # Store as tuple to prevent external mutation.
        self._spacingAngles_Wcsp_to_Wcs_ixyz = (
            _parameter_validation.threeD_spacing_vectorLike_return_tuple(
                spacingAngles_Wcsp_to_Wcs_ixyz,
                "spacingAngles_Wcsp_to_Wcs_ixyz",
            )
        )

        phaseAngles_Wcsp_to_Wcs_ixyz = (
            _parameter_validation.threeD_number_vectorLike_return_float(
                phaseAngles_Wcsp_to_Wcs_ixyz,
                "phaseAngles_Wcsp_to_Wcs_ixyz",
            )
        )
        if not (
            np.all(phaseAngles_Wcsp_to_Wcs_ixyz > -180.0)
            and np.all(phaseAngles_Wcsp_to_Wcs_ixyz <= 180.0)
        ):
            raise ValueError(
                "All elements in phaseAngles_Wcsp_to_Wcs_ixyz must be in "
                "the range (-180.0, 180.0]."
            )
        for phase_index, phase in enumerate(phaseAngles_Wcsp_to_Wcs_ixyz):
            amp = self._ampAngles_Wcsp_to_Wcs_ixyz[phase_index]
            if amp == 0 and phase != 0:
                raise ValueError(
                    "If an element in ampAngles_Wcsp_to_Wcs_ixyz is 0.0, "
                    "the corresponding element in "
                    "phaseAngles_Wcsp_to_Wcs_ixyz must be also be 0.0."
                )
        self._phaseAngles_Wcsp_to_Wcs_ixyz = phaseAngles_Wcsp_to_Wcs_ixyz
        self._phaseAngles_Wcsp_to_Wcs_ixyz.flags.writeable = False

        # Initialize the caches for the properties derived from the immutable
        # attributes.
        self._all_periods_cache: tuple[float, ...] | None = None
        self._max_period_cache: float | None = None

    # --- Deep copy method ---
    def __deepcopy__(self, memo: dict) -> CoreWingCrossSectionMovement:
        """Creates a deep copy of this CoreWingCrossSectionMovement.

        See WingCrossSectionMovement for full documentation.

        :param memo: A dict used by the copy module to track already copied objects and
            avoid infinite recursion.
        :return: A new instance with copied attributes.
        """
        # Create a new instance without calling __init__ to avoid redundant validation.
        # Use type(self) so subclasses get the correct type.
        new_movement = object.__new__(type(self))

        # Store this instance in memo to handle potential circular references.
        memo[id(self)] = new_movement

        # Deep copy the base WingCrossSection to ensure independence (immutable).
        new_movement._base_wing_cross_section = copy.deepcopy(
            self._base_wing_cross_section, memo
        )

        # Copy numpy arrays and make them read only.
        new_movement._ampLp_Wcsp_Lpp = self._ampLp_Wcsp_Lpp.copy()
        new_movement._ampLp_Wcsp_Lpp.flags.writeable = False

        new_movement._periodLp_Wcsp_Lpp = self._periodLp_Wcsp_Lpp.copy()
        new_movement._periodLp_Wcsp_Lpp.flags.writeable = False

        new_movement._phaseLp_Wcsp_Lpp = self._phaseLp_Wcsp_Lpp.copy()
        new_movement._phaseLp_Wcsp_Lpp.flags.writeable = False

        new_movement._ampAngles_Wcsp_to_Wcs_ixyz = (
            self._ampAngles_Wcsp_to_Wcs_ixyz.copy()
        )
        new_movement._ampAngles_Wcsp_to_Wcs_ixyz.flags.writeable = False

        new_movement._periodAngles_Wcsp_to_Wcs_ixyz = (
            self._periodAngles_Wcsp_to_Wcs_ixyz.copy()
        )
        new_movement._periodAngles_Wcsp_to_Wcs_ixyz.flags.writeable = False

        new_movement._phaseAngles_Wcsp_to_Wcs_ixyz = (
            self._phaseAngles_Wcsp_to_Wcs_ixyz.copy()
        )
        new_movement._phaseAngles_Wcsp_to_Wcs_ixyz.flags.writeable = False

        # Copy tuples directly (they are immutable).
        new_movement._spacingLp_Wcsp_Lpp = self._spacingLp_Wcsp_Lpp
        new_movement._spacingAngles_Wcsp_to_Wcs_ixyz = (
            self._spacingAngles_Wcsp_to_Wcs_ixyz
        )

        # Initialize cache variables to None (caches will be recomputed on access).
        new_movement._all_periods_cache = None
        new_movement._max_period_cache = None

        return new_movement

    # --- Immutable: read only properties ---
    @property
    def base_wing_cross_section(
        self,
    ) -> _geometry.wing_cross_section.WingCrossSection:
        return self._base_wing_cross_section

    @property
    def ampLp_Wcsp_Lpp(self) -> np.ndarray:
        return self._ampLp_Wcsp_Lpp

    @property
    def periodLp_Wcsp_Lpp(self) -> np.ndarray:
        return self._periodLp_Wcsp_Lpp

    @property
    def spacingLp_Wcsp_Lpp(
        self,
    ) -> tuple[str | Callable[[float], float], ...]:
        return self._spacingLp_Wcsp_Lpp

    @property
    def phaseLp_Wcsp_Lpp(self) -> np.ndarray:
        return self._phaseLp_Wcsp_Lpp

    @property
    def ampAngles_Wcsp_to_Wcs_ixyz(self) -> np.ndarray:
        return self._ampAngles_Wcsp_to_Wcs_ixyz

    @property
    def periodAngles_Wcsp_to_Wcs_ixyz(self) -> np.ndarray:
        return self._periodAngles_Wcsp_to_Wcs_ixyz

    @property
    def spacingAngles_Wcsp_to_Wcs_ixyz(
        self,
    ) -> tuple[str | Callable[[float], float], ...]:
        return self._spacingAngles_Wcsp_to_Wcs_ixyz

    @property
    def phaseAngles_Wcsp_to_Wcs_ixyz(self) -> np.ndarray:
        return self._phaseAngles_Wcsp_to_Wcs_ixyz

    # --- Immutable derived: manual lazy caching ---
    @property
    def _all_periods(self) -> tuple[float, ...]:
        """All unique non zero periods of this WingCrossSection's motion.

        :return: A tuple of all unique non zero periods in seconds. If the motion is
            static, this will be an empty tuple.
        """
        if self._all_periods_cache is None:
            periods = []

            # Collect all periods from positional motion.
            for period in self._periodLp_Wcsp_Lpp:
                if period > 0.0:
                    periods.append(float(period))

            # Collect all periods from angular motion.
            for period in self._periodAngles_Wcsp_to_Wcs_ixyz:
                if period > 0.0:
                    periods.append(float(period))

            self._all_periods_cache = tuple(periods)
        return self._all_periods_cache

    @property
    def _max_period(self) -> float:
        """The longest period of this WingCrossSection's motion.

        :return: The longest period in seconds. If the motion is static, this will be
            0.0.
        """
        if self._max_period_cache is None:
            self._max_period_cache = float(
                max(
                    np.max(self._periodLp_Wcsp_Lpp),
                    np.max(self._periodAngles_Wcsp_to_Wcs_ixyz),
                )
            )
        return self._max_period_cache

    # --- Other methods ---
    def _generate_wing_cross_section_at_time_step(
        self, step: int, delta_time: float | int
    ) -> _geometry.wing_cross_section.WingCrossSection:
        """Creates the WingCrossSection at a single time step.

        :param step: The time step index. Must be a non negative int.
        :param delta_time: The time between each time step in seconds. Must be a
            positive number (int or float).
        :return: The WingCrossSection at this time step.
        """
        time = step * delta_time

        # Evaluate the oscillating value for each dimension of Lp_Wcsp_Lpp.
        thisLp_Wcsp_Lpp = np.zeros(3, dtype=float)
        for dim in range(3):
            this_spacing = self._spacingLp_Wcsp_Lpp[dim]
            this_amp = self._ampLp_Wcsp_Lpp[dim]
            this_period = self._periodLp_Wcsp_Lpp[dim]
            this_phase = self._phaseLp_Wcsp_Lpp[dim]
            this_base = self._base_wing_cross_section.Lp_Wcsp_Lpp[dim]

            if this_spacing == "sine":
                thisLp_Wcsp_Lpp[dim] = _oscillation.oscillating_sin_at_time(
                    amp=this_amp,
                    period=this_period,
                    phase=this_phase,
                    base=this_base,
                    time=time,
                )
            elif this_spacing == "uniform":
                thisLp_Wcsp_Lpp[dim] = _oscillation.oscillating_lin_at_time(
                    amp=this_amp,
                    period=this_period,
                    phase=this_phase,
                    base=this_base,
                    time=time,
                )
            elif callable(this_spacing):
                thisLp_Wcsp_Lpp[dim] = _oscillation.oscillating_custom_at_time(
                    amp=this_amp,
                    period=this_period,
                    phase=this_phase,
                    base=this_base,
                    time=time,
                    custom_function=this_spacing,
                )
            else:
                raise ValueError(f"Invalid spacing value: {this_spacing}")

        # Evaluate the oscillating value for each dimension of angles_Wcsp_to_Wcs_ixyz.
        theseAngles_Wcsp_to_Wcs_ixyz = np.zeros(3, dtype=float)
        for dim in range(3):
            this_spacing = self._spacingAngles_Wcsp_to_Wcs_ixyz[dim]
            this_amp = self._ampAngles_Wcsp_to_Wcs_ixyz[dim]
            this_period = self._periodAngles_Wcsp_to_Wcs_ixyz[dim]
            this_phase = self._phaseAngles_Wcsp_to_Wcs_ixyz[dim]
            this_base = self._base_wing_cross_section.angles_Wcsp_to_Wcs_ixyz[dim]

            if this_spacing == "sine":
                theseAngles_Wcsp_to_Wcs_ixyz[dim] = (
                    _oscillation.oscillating_sin_at_time(
                        amp=this_amp,
                        period=this_period,
                        phase=this_phase,
                        base=this_base,
                        time=time,
                    )
                )
            elif this_spacing == "uniform":
                theseAngles_Wcsp_to_Wcs_ixyz[dim] = (
                    _oscillation.oscillating_lin_at_time(
                        amp=this_amp,
                        period=this_period,
                        phase=this_phase,
                        base=this_base,
                        time=time,
                    )
                )
            elif callable(this_spacing):
                theseAngles_Wcsp_to_Wcs_ixyz[dim] = (
                    _oscillation.oscillating_custom_at_time(
                        amp=this_amp,
                        period=this_period,
                        phase=this_phase,
                        base=this_base,
                        time=time,
                        custom_function=this_spacing,
                    )
                )
            else:
                raise ValueError(f"Invalid spacing value: {this_spacing}")

        return _geometry.wing_cross_section.WingCrossSection(
            airfoil=self._base_wing_cross_section.airfoil,
            num_spanwise_panels=self._base_wing_cross_section.num_spanwise_panels,
            chord=self._base_wing_cross_section.chord,
            Lp_Wcsp_Lpp=thisLp_Wcsp_Lpp,
            angles_Wcsp_to_Wcs_ixyz=theseAngles_Wcsp_to_Wcs_ixyz,
            control_surface_symmetry_type=(
                self._base_wing_cross_section.control_surface_symmetry_type
            ),
            control_surface_hinge_point=(
                self._base_wing_cross_section.control_surface_hinge_point
            ),
            control_surface_deflection=(
                self._base_wing_cross_section.control_surface_deflection
            ),
            spanwise_spacing=self._base_wing_cross_section.spanwise_spacing,
        )

    def _generate_wing_cross_sections(
        self,
        num_steps: int,
        delta_time: float | int,
    ) -> list[_geometry.wing_cross_section.WingCrossSection]:
        """Creates the WingCrossSection at each time step, and returns them in a list.

        :param num_steps: The number of time steps in this movement. It must be a
            positive int.
        :param delta_time: The time between each time step. It must be a positive number
            (int or float), and will be converted internally to a float. The units are
            in seconds.
        :return: The list of WingCrossSections associated with this movement.
        """
        num_steps = _parameter_validation.int_in_range_return_int(
            num_steps,
            "num_steps",
            min_val=1,
            min_inclusive=True,
        )
        delta_time = _parameter_validation.number_in_range_return_float(
            delta_time, "delta_time", min_val=0.0, min_inclusive=False
        )

        wing_cross_sections = []
        for step in range(num_steps):
            wing_cross_sections.append(
                self._generate_wing_cross_section_at_time_step(step, delta_time)
            )

        return wing_cross_sections


class CoreWingMovement:
    """A core class used to contain the shared foundation of WingMovement and its
    feature variant siblings.

    See WingMovement for full documentation of the shared interface.

    CoreWingMovement holds the base Wing, WingCrossSectionMovements, and oscillation
    parameters, and provides _generate_wing_at_time_step() for creating Wings one step
    at a time.
    """

    __slots__ = (
        "_base_wing",
        "_wing_cross_section_movements",
        "_ampLer_Gs_Cgs",
        "_periodLer_Gs_Cgs",
        "_spacingLer_Gs_Cgs",
        "_phaseLer_Gs_Cgs",
        "_ampAngles_Gs_to_Wn_ixyz",
        "_periodAngles_Gs_to_Wn_ixyz",
        "_spacingAngles_Gs_to_Wn_ixyz",
        "_phaseAngles_Gs_to_Wn_ixyz",
        "_rotationPointOffset_Gs_Ler",
        "_all_periods_cache",
        "_max_period_cache",
    )

    def __init__(
        self,
        base_wing: _geometry.wing.Wing,
        wing_cross_section_movements: Sequence[CoreWingCrossSectionMovement],
        ampLer_Gs_Cgs: np.ndarray | Sequence[float | int] = (0.0, 0.0, 0.0),
        periodLer_Gs_Cgs: np.ndarray | Sequence[float | int] = (0.0, 0.0, 0.0),
        spacingLer_Gs_Cgs: np.ndarray | Sequence[str | Callable[[float], float]] = (
            "sine",
            "sine",
            "sine",
        ),
        phaseLer_Gs_Cgs: np.ndarray | Sequence[float | int] = (0.0, 0.0, 0.0),
        ampAngles_Gs_to_Wn_ixyz: np.ndarray | Sequence[float | int] = (
            0.0,
            0.0,
            0.0,
        ),
        periodAngles_Gs_to_Wn_ixyz: np.ndarray | Sequence[float | int] = (
            0.0,
            0.0,
            0.0,
        ),
        spacingAngles_Gs_to_Wn_ixyz: (
            np.ndarray | Sequence[str | Callable[[float], float]]
        ) = (
            "sine",
            "sine",
            "sine",
        ),
        phaseAngles_Gs_to_Wn_ixyz: np.ndarray | Sequence[float | int] = (
            0.0,
            0.0,
            0.0,
        ),
        rotationPointOffset_Gs_Ler: np.ndarray | Sequence[float | int] = (
            0.0,
            0.0,
            0.0,
        ),
    ) -> None:
        """The initialization method.

        See WingMovement's initialization method for full parameter descriptions.

        :param base_wing: The base Wing.
        :param wing_cross_section_movements: The CoreWingCrossSectionMovements for each
            WingCrossSection. Element i's base WingCrossSection must be
            base_wing.wing_cross_sections[i] itself.
        :param ampLer_Gs_Cgs: The amplitudes of Ler_Gs_Cgs oscillation in meters.
        :param periodLer_Gs_Cgs: The periods of Ler_Gs_Cgs oscillation in seconds.
        :param spacingLer_Gs_Cgs: The spacing types for Ler_Gs_Cgs oscillation.
        :param phaseLer_Gs_Cgs: The phase offsets of Ler_Gs_Cgs oscillation in degrees.
        :param ampAngles_Gs_to_Wn_ixyz: The amplitudes of angles_Gs_to_Wn_ixyz
            oscillation in degrees.
        :param periodAngles_Gs_to_Wn_ixyz: The periods of angles_Gs_to_Wn_ixyz
            oscillation in seconds.
        :param spacingAngles_Gs_to_Wn_ixyz: The spacing types for angles_Gs_to_Wn_ixyz
            oscillation.
        :param phaseAngles_Gs_to_Wn_ixyz: The phase offsets of angles_Gs_to_Wn_ixyz
            oscillation in degrees.
        :param rotationPointOffset_Gs_Ler: The position of the rotation point for
            angular motion in meters.
        :return: None
        """
        # Validate and store immutable attributes. Set those that are numpy arrays to be
        # read only.
        if not isinstance(base_wing, _geometry.wing.Wing):
            raise TypeError("base_wing must be a Wing.")
        self._base_wing = base_wing

        if not isinstance(wing_cross_section_movements, list):
            raise TypeError("wing_cross_section_movements must be a list.")
        if len(wing_cross_section_movements) != len(
            self._base_wing.wing_cross_sections
        ):
            raise ValueError(
                "wing_cross_section_movements must have the same length "
                "as base_wing.wing_cross_sections."
            )
        for wing_cross_section_movement in wing_cross_section_movements:
            if not isinstance(
                wing_cross_section_movement,
                CoreWingCrossSectionMovement,
            ):
                raise TypeError(
                    "Every element in wing_cross_section_movements must "
                    "be a CoreWingCrossSectionMovement."
                )
        # The base WingCrossSections are reachable through both the base Wing and the
        # CoreWingCrossSectionMovements, so require that both paths lead to the same
        # objects. Meshing the base Wing sets state on its WingCrossSections in place,
        # which a CoreWingCrossSectionMovement built around a copy would never see.
        for i, wing_cross_section_movement in enumerate(wing_cross_section_movements):
            if (
                wing_cross_section_movement.base_wing_cross_section
                is not self._base_wing.wing_cross_sections[i]
            ):
                raise ValueError(
                    f"The base WingCrossSection of wing_cross_section_movements[{i}] "
                    f"must be base_wing.wing_cross_sections[{i}] itself (the same "
                    "object, not just an equal one). Build each "
                    "wing_cross_section_movement around the corresponding element "
                    "of base_wing.wing_cross_sections."
                )
        # Store as tuple to prevent external mutation.
        self._wing_cross_section_movements: tuple[CoreWingCrossSectionMovement, ...] = (
            tuple(wing_cross_section_movements)
        )

        ampLer_Gs_Cgs = _parameter_validation.threeD_number_vectorLike_return_float(
            ampLer_Gs_Cgs, "ampLer_Gs_Cgs"
        )
        if not np.all(ampLer_Gs_Cgs >= 0.0):
            raise ValueError("All elements in ampLer_Gs_Cgs must be non negative.")
        self._ampLer_Gs_Cgs = ampLer_Gs_Cgs
        self._ampLer_Gs_Cgs.flags.writeable = False

        periodLer_Gs_Cgs = _parameter_validation.threeD_number_vectorLike_return_float(
            periodLer_Gs_Cgs, "periodLer_Gs_Cgs"
        )
        if not np.all(periodLer_Gs_Cgs >= 0.0):
            raise ValueError("All elements in periodLer_Gs_Cgs must be non negative.")
        for period_index, period in enumerate(periodLer_Gs_Cgs):
            amp = self._ampLer_Gs_Cgs[period_index]
            if amp == 0 and period != 0:
                raise ValueError(
                    "If an element in ampLer_Gs_Cgs is 0.0, the "
                    "corresponding element in periodLer_Gs_Cgs must be "
                    "also be 0.0."
                )
        self._periodLer_Gs_Cgs = periodLer_Gs_Cgs
        self._periodLer_Gs_Cgs.flags.writeable = False

        # Store as tuple to prevent external mutation.
        self._spacingLer_Gs_Cgs = (
            _parameter_validation.threeD_spacing_vectorLike_return_tuple(
                spacingLer_Gs_Cgs, "spacingLer_Gs_Cgs"
            )
        )

        phaseLer_Gs_Cgs = _parameter_validation.threeD_number_vectorLike_return_float(
            phaseLer_Gs_Cgs, "phaseLer_Gs_Cgs"
        )
        if not (np.all(phaseLer_Gs_Cgs > -180.0) and np.all(phaseLer_Gs_Cgs <= 180.0)):
            raise ValueError(
                "All elements in phaseLer_Gs_Cgs must be in the range "
                "(-180.0, 180.0]."
            )
        for phase_index, phase in enumerate(phaseLer_Gs_Cgs):
            amp = self._ampLer_Gs_Cgs[phase_index]
            if amp == 0 and phase != 0:
                raise ValueError(
                    "If an element in ampLer_Gs_Cgs is 0.0, the "
                    "corresponding element in phaseLer_Gs_Cgs must be "
                    "also be 0.0."
                )
        self._phaseLer_Gs_Cgs = phaseLer_Gs_Cgs
        self._phaseLer_Gs_Cgs.flags.writeable = False

        ampAngles_Gs_to_Wn_ixyz = (
            _parameter_validation.threeD_number_vectorLike_return_float(
                ampAngles_Gs_to_Wn_ixyz, "ampAngles_Gs_to_Wn_ixyz"
            )
        )
        if not (
            np.all(ampAngles_Gs_to_Wn_ixyz >= 0.0)
            and np.all(ampAngles_Gs_to_Wn_ixyz <= 180.0)
        ):
            raise ValueError(
                "All elements in ampAngles_Gs_to_Wn_ixyz must be in "
                "the range [0.0, 180.0]."
            )
        self._ampAngles_Gs_to_Wn_ixyz = ampAngles_Gs_to_Wn_ixyz
        self._ampAngles_Gs_to_Wn_ixyz.flags.writeable = False

        periodAngles_Gs_to_Wn_ixyz = (
            _parameter_validation.threeD_number_vectorLike_return_float(
                periodAngles_Gs_to_Wn_ixyz,
                "periodAngles_Gs_to_Wn_ixyz",
            )
        )
        if not np.all(periodAngles_Gs_to_Wn_ixyz >= 0.0):
            raise ValueError(
                "All elements in periodAngles_Gs_to_Wn_ixyz must be non negative."
            )
        for period_index, period in enumerate(periodAngles_Gs_to_Wn_ixyz):
            amp = self._ampAngles_Gs_to_Wn_ixyz[period_index]
            if amp == 0 and period != 0:
                raise ValueError(
                    "If an element in ampAngles_Gs_to_Wn_ixyz is 0.0, "
                    "the corresponding element in "
                    "periodAngles_Gs_to_Wn_ixyz must be also be 0.0."
                )
        self._periodAngles_Gs_to_Wn_ixyz = periodAngles_Gs_to_Wn_ixyz
        self._periodAngles_Gs_to_Wn_ixyz.flags.writeable = False

        # Store as tuple to prevent external mutation.
        self._spacingAngles_Gs_to_Wn_ixyz = (
            _parameter_validation.threeD_spacing_vectorLike_return_tuple(
                spacingAngles_Gs_to_Wn_ixyz,
                "spacingAngles_Gs_to_Wn_ixyz",
            )
        )

        phaseAngles_Gs_to_Wn_ixyz = (
            _parameter_validation.threeD_number_vectorLike_return_float(
                phaseAngles_Gs_to_Wn_ixyz,
                "phaseAngles_Gs_to_Wn_ixyz",
            )
        )
        if not (
            np.all(phaseAngles_Gs_to_Wn_ixyz > -180.0)
            and np.all(phaseAngles_Gs_to_Wn_ixyz <= 180.0)
        ):
            raise ValueError(
                "All elements in phaseAngles_Gs_to_Wn_ixyz must be in "
                "the range (-180.0, 180.0]."
            )
        for phase_index, phase in enumerate(phaseAngles_Gs_to_Wn_ixyz):
            amp = self._ampAngles_Gs_to_Wn_ixyz[phase_index]
            if amp == 0 and phase != 0:
                raise ValueError(
                    "If an element in ampAngles_Gs_to_Wn_ixyz is 0.0, "
                    "the corresponding element in "
                    "phaseAngles_Gs_to_Wn_ixyz must be also be 0.0."
                )
        self._phaseAngles_Gs_to_Wn_ixyz = phaseAngles_Gs_to_Wn_ixyz
        self._phaseAngles_Gs_to_Wn_ixyz.flags.writeable = False

        rotationPointOffset_Gs_Ler = (
            _parameter_validation.threeD_number_vectorLike_return_float(
                rotationPointOffset_Gs_Ler,
                "rotationPointOffset_Gs_Ler",
            )
        )
        self._rotationPointOffset_Gs_Ler = rotationPointOffset_Gs_Ler
        self._rotationPointOffset_Gs_Ler.flags.writeable = False

        # Initialize the caches for the properties derived from the immutable
        # attributes.
        self._all_periods_cache: tuple[float, ...] | None = None
        self._max_period_cache: float | None = None

    # --- Deep copy method ---
    def __deepcopy__(self, memo: dict) -> CoreWingMovement:
        """Creates a deep copy of this CoreWingMovement.

        See WingMovement for full documentation.

        :param memo: A dict used by the copy module to track already copied objects and
            avoid infinite recursion.
        :return: A new instance with copied attributes.
        """
        # Create a new instance without calling __init__ to avoid redundant validation.
        # Use type(self) so subclasses get the correct type.
        new_movement = object.__new__(type(self))

        # Store this instance in memo to handle potential circular references.
        memo[id(self)] = new_movement

        # Deep copy the base Wing to ensure independence (immutable).
        new_movement._base_wing = copy.deepcopy(self._base_wing, memo)

        # Deep copy the WingCrossSectionMovements and store as tuple.
        new_movement._wing_cross_section_movements = tuple(
            copy.deepcopy(wing_cross_section_movement, memo)
            for wing_cross_section_movement in self._wing_cross_section_movements
        )

        # Copy numpy arrays and make them read only.
        new_movement._ampLer_Gs_Cgs = self._ampLer_Gs_Cgs.copy()
        new_movement._ampLer_Gs_Cgs.flags.writeable = False

        new_movement._periodLer_Gs_Cgs = self._periodLer_Gs_Cgs.copy()
        new_movement._periodLer_Gs_Cgs.flags.writeable = False

        new_movement._phaseLer_Gs_Cgs = self._phaseLer_Gs_Cgs.copy()
        new_movement._phaseLer_Gs_Cgs.flags.writeable = False

        new_movement._ampAngles_Gs_to_Wn_ixyz = self._ampAngles_Gs_to_Wn_ixyz.copy()
        new_movement._ampAngles_Gs_to_Wn_ixyz.flags.writeable = False

        new_movement._periodAngles_Gs_to_Wn_ixyz = (
            self._periodAngles_Gs_to_Wn_ixyz.copy()
        )
        new_movement._periodAngles_Gs_to_Wn_ixyz.flags.writeable = False

        new_movement._phaseAngles_Gs_to_Wn_ixyz = self._phaseAngles_Gs_to_Wn_ixyz.copy()
        new_movement._phaseAngles_Gs_to_Wn_ixyz.flags.writeable = False

        new_movement._rotationPointOffset_Gs_Ler = (
            self._rotationPointOffset_Gs_Ler.copy()
        )
        new_movement._rotationPointOffset_Gs_Ler.flags.writeable = False

        # Copy tuples directly (they are immutable).
        new_movement._spacingLer_Gs_Cgs = self._spacingLer_Gs_Cgs
        new_movement._spacingAngles_Gs_to_Wn_ixyz = self._spacingAngles_Gs_to_Wn_ixyz

        # Initialize cache variables to None (caches will be recomputed on access).
        new_movement._all_periods_cache = None
        new_movement._max_period_cache = None

        return new_movement

    # --- Immutable: read only properties ---
    @property
    def base_wing(self) -> _geometry.wing.Wing:
        return self._base_wing

    @property
    def wing_cross_section_movements(
        self,
    ) -> tuple[CoreWingCrossSectionMovement, ...]:
        return self._wing_cross_section_movements

    @property
    def ampLer_Gs_Cgs(self) -> np.ndarray:
        return self._ampLer_Gs_Cgs

    @property
    def periodLer_Gs_Cgs(self) -> np.ndarray:
        return self._periodLer_Gs_Cgs

    @property
    def spacingLer_Gs_Cgs(
        self,
    ) -> tuple[str | Callable[[float], float], ...]:
        return self._spacingLer_Gs_Cgs

    @property
    def phaseLer_Gs_Cgs(self) -> np.ndarray:
        return self._phaseLer_Gs_Cgs

    @property
    def ampAngles_Gs_to_Wn_ixyz(self) -> np.ndarray:
        return self._ampAngles_Gs_to_Wn_ixyz

    @property
    def periodAngles_Gs_to_Wn_ixyz(self) -> np.ndarray:
        return self._periodAngles_Gs_to_Wn_ixyz

    @property
    def spacingAngles_Gs_to_Wn_ixyz(
        self,
    ) -> tuple[str | Callable[[float], float], ...]:
        return self._spacingAngles_Gs_to_Wn_ixyz

    @property
    def phaseAngles_Gs_to_Wn_ixyz(self) -> np.ndarray:
        return self._phaseAngles_Gs_to_Wn_ixyz

    @property
    def rotationPointOffset_Gs_Ler(self) -> np.ndarray:
        return self._rotationPointOffset_Gs_Ler

    # --- Immutable derived: manual lazy caching ---
    @property
    def _all_periods(self) -> tuple[float, ...]:
        """All unique non zero periods of motion from this Wing and each
        WingCrossSection's movement class.

        :return: A tuple of all unique non zero periods in seconds. If all motion is
            static, this will be an empty tuple.
        """
        if self._all_periods_cache is None:
            periods: list[float] = []

            # Collect all periods from WingCrossSectionMovements.
            for wing_cross_section_movement in self._wing_cross_section_movements:
                periods.extend(wing_cross_section_movement._all_periods)

            # Collect all periods from CoreWingMovement's own motion.
            for period in self._periodLer_Gs_Cgs:
                if period > 0.0:
                    periods.append(float(period))
            for period in self._periodAngles_Gs_to_Wn_ixyz:
                if period > 0.0:
                    periods.append(float(period))

            self._all_periods_cache = tuple(periods)
        return self._all_periods_cache

    @property
    def _max_period(self) -> float:
        """The longest period of motion across this Wing and each WingCrossSection's
        movement class.

        :return: The longest period in seconds. If all the motion is static, this will
            be 0.0.
        """
        if self._max_period_cache is None:
            wing_cross_section_movement_max_periods = []
            for wing_cross_section_movement in self._wing_cross_section_movements:
                wing_cross_section_movement_max_periods.append(
                    wing_cross_section_movement._max_period
                )
            max_wing_cross_section_movement_period = max(
                wing_cross_section_movement_max_periods
            )

            self._max_period_cache = float(
                max(
                    max_wing_cross_section_movement_period,
                    np.max(self._periodLer_Gs_Cgs),
                    np.max(self._periodAngles_Gs_to_Wn_ixyz),
                )
            )
        return self._max_period_cache

    # --- Other methods ---
    def _generate_wing_at_time_step(
        self, step: int, delta_time: float | int
    ) -> _geometry.wing.Wing:
        """Creates the Wing at a single time step.

        :param step: The time step index. Must be a non negative int.
        :param delta_time: The time between each time step in seconds. Must be a
            positive number (int or float).
        :return: The Wing at this time step.
        """
        time = step * delta_time

        # Evaluate the oscillating value for each dimension of Ler_Gs_Cgs.
        thisLer_Gs_Cgs = np.zeros(3, dtype=float)
        for dim in range(3):
            this_spacing = self._spacingLer_Gs_Cgs[dim]
            this_amp = self._ampLer_Gs_Cgs[dim]
            this_period = self._periodLer_Gs_Cgs[dim]
            this_phase = self._phaseLer_Gs_Cgs[dim]
            this_base = self._base_wing.Ler_Gs_Cgs[dim]

            if this_spacing == "sine":
                thisLer_Gs_Cgs[dim] = _oscillation.oscillating_sin_at_time(
                    amp=this_amp,
                    period=this_period,
                    phase=this_phase,
                    base=this_base,
                    time=time,
                )
            elif this_spacing == "uniform":
                thisLer_Gs_Cgs[dim] = _oscillation.oscillating_lin_at_time(
                    amp=this_amp,
                    period=this_period,
                    phase=this_phase,
                    base=this_base,
                    time=time,
                )
            elif callable(this_spacing):
                thisLer_Gs_Cgs[dim] = _oscillation.oscillating_custom_at_time(
                    amp=this_amp,
                    period=this_period,
                    phase=this_phase,
                    base=this_base,
                    time=time,
                    custom_function=this_spacing,
                )
            else:
                raise ValueError(f"Invalid spacing value: {this_spacing}")

        # Evaluate the oscillating value for each dimension of angles_Gs_to_Wn_ixyz.
        theseAngles_Gs_to_Wn_ixyz = np.zeros(3, dtype=float)
        for dim in range(3):
            this_spacing = self._spacingAngles_Gs_to_Wn_ixyz[dim]
            this_amp = self._ampAngles_Gs_to_Wn_ixyz[dim]
            this_period = self._periodAngles_Gs_to_Wn_ixyz[dim]
            this_phase = self._phaseAngles_Gs_to_Wn_ixyz[dim]
            this_base = self._base_wing.angles_Gs_to_Wn_ixyz[dim]

            if this_spacing == "sine":
                theseAngles_Gs_to_Wn_ixyz[dim] = _oscillation.oscillating_sin_at_time(
                    amp=this_amp,
                    period=this_period,
                    phase=this_phase,
                    base=this_base,
                    time=time,
                )
            elif this_spacing == "uniform":
                theseAngles_Gs_to_Wn_ixyz[dim] = _oscillation.oscillating_lin_at_time(
                    amp=this_amp,
                    period=this_period,
                    phase=this_phase,
                    base=this_base,
                    time=time,
                )
            elif callable(this_spacing):
                theseAngles_Gs_to_Wn_ixyz[dim] = (
                    _oscillation.oscillating_custom_at_time(
                        amp=this_amp,
                        period=this_period,
                        phase=this_phase,
                        base=this_base,
                        time=time,
                        custom_function=this_spacing,
                    )
                )
            else:
                raise ValueError(f"Invalid spacing value: {this_spacing}")

        # Generate the WingCrossSections for this time step.
        these_wing_cross_sections = []
        for wing_cross_section_movement in self._wing_cross_section_movements:
            these_wing_cross_sections.append(
                wing_cross_section_movement._generate_wing_cross_section_at_time_step(
                    step, delta_time
                )
            )

        # If there is a non zero rotation point offset, adjust the position to account
        # for rotation about the offset point instead of the leading edge root.
        if not np.allclose(self._rotationPointOffset_Gs_Ler, np.zeros(3, dtype=float)):
            # Get the active rotation matrix for this step's angles.
            rot_T_act = _transformations.generate_rot_T(
                theseAngles_Gs_to_Wn_ixyz,
                passive=False,
                intrinsic=True,
                order="xyz",
            )
            rot_R_act = rot_T_act[:3, :3]

            # Compute the position adjustment due to the offset rotation point.
            offsetRotationPointAdjustment_Gs = (
                _transformations.compute_offset_rotation_adjustment(
                    rotation_matrix=rot_R_act,
                    offset=self._rotationPointOffset_Gs_Ler,
                )
            )

            # Apply the position adjustment to the leading edge root.
            thisLer_Gs_Cgs = thisLer_Gs_Cgs + offsetRotationPointAdjustment_Gs

        return _geometry.wing.Wing(
            wing_cross_sections=these_wing_cross_sections,
            name=self._base_wing.name,
            Ler_Gs_Cgs=thisLer_Gs_Cgs,
            angles_Gs_to_Wn_ixyz=theseAngles_Gs_to_Wn_ixyz,
            symmetric=self._base_wing.symmetric,
            mirror_only=self._base_wing.mirror_only,
            symmetryNormal_G=self._base_wing.symmetryNormal_G,
            symmetryPoint_G_Cg=self._base_wing.symmetryPoint_G_Cg,
            num_chordwise_panels=self._base_wing.num_chordwise_panels,
            chordwise_spacing=self._base_wing.chordwise_spacing,
        )

    def _generate_wings(
        self, num_steps: int, delta_time: float | int
    ) -> list[_geometry.wing.Wing]:
        """Creates the Wing at each time step, and returns them in a list.

        :param num_steps: The number of time steps in this movement. It must be a
            positive int.
        :param delta_time: The time between each time step. It must be a positive number
            (int or float), and will be converted internally to a float. The units are
            in seconds.
        :return: The list of Wings associated with this movement.
        """
        num_steps = _parameter_validation.int_in_range_return_int(
            num_steps,
            "num_steps",
            min_val=1,
            min_inclusive=True,
        )
        delta_time = _parameter_validation.number_in_range_return_float(
            delta_time, "delta_time", min_val=0.0, min_inclusive=False
        )

        wings = []
        for step in range(num_steps):
            wings.append(self._generate_wing_at_time_step(step, delta_time))

        return wings


class CoreAirplaneMovement:
    """A core class used to contain the shared foundation of AirplaneMovement and its
    feature variant siblings.

    See AirplaneMovement for full documentation of the shared interface.

    CoreAirplaneMovement holds the base Airplane, WingMovements, and oscillation
    parameters, and provides _generate_airplane_at_time_step() for creating Airplanes
    one step at a time.
    """

    __slots__ = (
        "_base_airplane",
        "_wing_movements",
        "_ampCg_GP1_CgP1",
        "_periodCg_GP1_CgP1",
        "_spacingCg_GP1_CgP1",
        "_phaseCg_GP1_CgP1",
        "_all_periods_cache",
        "_max_period_cache",
    )

    def __init__(
        self,
        base_airplane: _geometry.airplane.Airplane,
        wing_movements: Sequence[CoreWingMovement],
        ampCg_GP1_CgP1: np.ndarray | Sequence[float | int] = (0.0, 0.0, 0.0),
        periodCg_GP1_CgP1: np.ndarray | Sequence[float | int] = (
            0.0,
            0.0,
            0.0,
        ),
        spacingCg_GP1_CgP1: np.ndarray | Sequence[str | Callable[[float], float]] = (
            "sine",
            "sine",
            "sine",
        ),
        phaseCg_GP1_CgP1: np.ndarray | Sequence[float | int] = (
            0.0,
            0.0,
            0.0,
        ),
    ) -> None:
        """The initialization method.

        See AirplaneMovement's initialization method for full parameter descriptions.

        :param base_airplane: The base Airplane.
        :param wing_movements: The CoreWingMovements for each Wing. Element i's base
            Wing must be base_airplane.wings[i] itself.
        :param ampCg_GP1_CgP1: The amplitudes of Cg_GP1_CgP1 oscillation in meters.
        :param periodCg_GP1_CgP1: The periods of Cg_GP1_CgP1 oscillation in seconds.
        :param spacingCg_GP1_CgP1: The spacing types for Cg_GP1_CgP1 oscillation.
        :param phaseCg_GP1_CgP1: The phase offsets of Cg_GP1_CgP1 oscillation in
            degrees.
        :return: None
        """
        # Validate and store immutable attributes. Set those that are numpy arrays to be
        # read only.
        if not isinstance(base_airplane, _geometry.airplane.Airplane):
            raise TypeError("base_airplane must be an Airplane.")
        self._base_airplane = base_airplane

        if not isinstance(wing_movements, list):
            raise TypeError("wing_movements must be a list.")
        if len(wing_movements) != len(self._base_airplane.wings):
            raise ValueError(
                "wing_movements must have the same length as base_airplane.wings."
            )
        for wing_movement in wing_movements:
            if not isinstance(wing_movement, CoreWingMovement):
                raise TypeError(
                    "Every element in wing_movements must be a CoreWingMovement."
                )
        # The base Wings are reachable through both the base Airplane and the
        # CoreWingMovements, so require that both paths lead to the same objects. The
        # base Airplane's constructor meshes its Wings in place and may reshape a
        # symmetric Wing's definition, which a CoreWingMovement built around a copy
        # would never see.
        for i, wing_movement in enumerate(wing_movements):
            if wing_movement.base_wing is not self._base_airplane.wings[i]:
                raise ValueError(
                    f"The base Wing of wing_movements[{i}] must be "
                    f"base_airplane.wings[{i}] itself (the same object, not just an "
                    "equal one). Build each wing_movement around the corresponding "
                    "element of base_airplane.wings."
                )
        # Store as tuple to prevent external mutation.
        self._wing_movements: tuple[CoreWingMovement, ...] = tuple(wing_movements)

        ampCg_GP1_CgP1 = _parameter_validation.threeD_number_vectorLike_return_float(
            ampCg_GP1_CgP1, "ampCg_GP1_CgP1"
        )
        if not np.all(ampCg_GP1_CgP1 >= 0.0):
            raise ValueError("All elements in ampCg_GP1_CgP1 must be non negative.")
        self._ampCg_GP1_CgP1 = ampCg_GP1_CgP1
        self._ampCg_GP1_CgP1.flags.writeable = False

        periodCg_GP1_CgP1 = _parameter_validation.threeD_number_vectorLike_return_float(
            periodCg_GP1_CgP1, "periodCg_GP1_CgP1"
        )
        if not np.all(periodCg_GP1_CgP1 >= 0.0):
            raise ValueError("All elements in periodCg_GP1_CgP1 must be non negative.")
        for period_index, period in enumerate(periodCg_GP1_CgP1):
            amp = self._ampCg_GP1_CgP1[period_index]
            if amp == 0 and period != 0:
                raise ValueError(
                    "If an element in ampCg_GP1_CgP1 is 0.0, the "
                    "corresponding element in periodCg_GP1_CgP1 must "
                    "be also be 0.0."
                )
        self._periodCg_GP1_CgP1 = periodCg_GP1_CgP1
        self._periodCg_GP1_CgP1.flags.writeable = False

        # Store as tuple to prevent external mutation.
        self._spacingCg_GP1_CgP1 = (
            _parameter_validation.threeD_spacing_vectorLike_return_tuple(
                spacingCg_GP1_CgP1, "spacingCg_GP1_CgP1"
            )
        )

        phaseCg_GP1_CgP1 = _parameter_validation.threeD_number_vectorLike_return_float(
            phaseCg_GP1_CgP1, "phaseCg_GP1_CgP1"
        )
        if not (
            np.all(phaseCg_GP1_CgP1 > -180.0) and np.all(phaseCg_GP1_CgP1 <= 180.0)
        ):
            raise ValueError(
                "All elements in phaseCg_GP1_CgP1 must be in the range "
                "(-180.0, 180.0]."
            )
        for phase_index, phase in enumerate(phaseCg_GP1_CgP1):
            amp = self._ampCg_GP1_CgP1[phase_index]
            if amp == 0 and phase != 0:
                raise ValueError(
                    "If an element in ampCg_GP1_CgP1 is 0.0, the "
                    "corresponding element in phaseCg_GP1_CgP1 must "
                    "be also be 0.0."
                )
        self._phaseCg_GP1_CgP1 = phaseCg_GP1_CgP1
        self._phaseCg_GP1_CgP1.flags.writeable = False

        # Initialize the caches for the properties derived from the immutable
        # attributes.
        self._all_periods_cache: tuple[float, ...] | None = None
        self._max_period_cache: float | None = None

    # --- Deep copy method ---
    def __deepcopy__(self, memo: dict) -> CoreAirplaneMovement:
        """Creates a deep copy of this CoreAirplaneMovement.

        See AirplaneMovement for full documentation.

        :param memo: A dict used by the copy module to track already copied objects and
            avoid infinite recursion.
        :return: A new instance with copied attributes.
        """
        # Create a new instance without calling __init__ to avoid redundant validation.
        # Use type(self) so subclasses get the correct type.
        new_movement = object.__new__(type(self))

        # Store this instance in memo to handle potential circular references.
        memo[id(self)] = new_movement

        # Deep copy the base Airplane to ensure independence (immutable).
        new_movement._base_airplane = copy.deepcopy(self._base_airplane, memo)

        # Deep copy WingMovements and store as tuple.
        new_movement._wing_movements = tuple(
            copy.deepcopy(wing_movement, memo) for wing_movement in self._wing_movements
        )

        # Copy numpy arrays and make them read only.
        new_movement._ampCg_GP1_CgP1 = self._ampCg_GP1_CgP1.copy()
        new_movement._ampCg_GP1_CgP1.flags.writeable = False

        new_movement._periodCg_GP1_CgP1 = self._periodCg_GP1_CgP1.copy()
        new_movement._periodCg_GP1_CgP1.flags.writeable = False

        new_movement._phaseCg_GP1_CgP1 = self._phaseCg_GP1_CgP1.copy()
        new_movement._phaseCg_GP1_CgP1.flags.writeable = False

        # Copy tuple directly (it is immutable).
        new_movement._spacingCg_GP1_CgP1 = self._spacingCg_GP1_CgP1

        # Initialize cache variables to None (caches will be recomputed on access).
        new_movement._all_periods_cache = None
        new_movement._max_period_cache = None

        return new_movement

    # --- Immutable: read only properties ---
    @property
    def base_airplane(self) -> _geometry.airplane.Airplane:
        return self._base_airplane

    @property
    def wing_movements(self) -> tuple[CoreWingMovement, ...]:
        return self._wing_movements

    @property
    def ampCg_GP1_CgP1(self) -> np.ndarray:
        return self._ampCg_GP1_CgP1

    @property
    def periodCg_GP1_CgP1(self) -> np.ndarray:
        return self._periodCg_GP1_CgP1

    @property
    def spacingCg_GP1_CgP1(
        self,
    ) -> tuple[str | Callable[[float], float], ...]:
        return self._spacingCg_GP1_CgP1

    @property
    def phaseCg_GP1_CgP1(self) -> np.ndarray:
        return self._phaseCg_GP1_CgP1

    # --- Immutable derived: manual lazy caching ---
    @property
    def _all_periods(self) -> tuple[float, ...]:
        """All unique non zero periods of motion from this Airplane, each Wing's
        movement class, and each WingCrossSection's movement class.

        :return: A tuple of all unique non zero periods in seconds. If all motion is
            static, this will be an empty tuple.
        """
        if self._all_periods_cache is None:
            periods: list[float] = []

            # Collect all periods from WingMovement(s).
            for wing_movement in self._wing_movements:
                periods.extend(wing_movement._all_periods)

            # Collect all periods from CoreAirplaneMovement's own motion.
            for period in self._periodCg_GP1_CgP1:
                if period > 0.0:
                    periods.append(float(period))

            self._all_periods_cache = tuple(periods)
        return self._all_periods_cache

    @property
    def _max_period(self) -> float:
        """The longest period of motion across this Airplane, each Wing's movement
        class, and each WingCrossSection's movement class.

        :return: The longest period in seconds. If all the motion is static, this will
            be 0.0.
        """
        if self._max_period_cache is None:
            wing_movement_max_periods = []
            for wing_movement in self._wing_movements:
                wing_movement_max_periods.append(wing_movement._max_period)
            max_wing_movement_period = max(wing_movement_max_periods)

            self._max_period_cache = float(
                max(
                    max_wing_movement_period,
                    np.max(self._periodCg_GP1_CgP1),
                )
            )
        return self._max_period_cache

    # --- Other methods ---
    def _generate_airplane_at_time_step(
        self, step: int, delta_time: float | int
    ) -> _geometry.airplane.Airplane:
        """Creates the Airplane at a single time step.

        :param step: The time step index. Must be a non negative int.
        :param delta_time: The time between each time step in seconds. Must be a
            positive number (int or float).
        :return: The Airplane at this time step.
        """
        time = step * delta_time

        # Evaluate the oscillating value for each dimension of Cg_GP1_CgP1.
        thisCg_GP1_CgP1 = np.zeros(3, dtype=float)
        for dim in range(3):
            this_spacing = self._spacingCg_GP1_CgP1[dim]
            this_amp = self._ampCg_GP1_CgP1[dim]
            this_period = self._periodCg_GP1_CgP1[dim]
            this_phase = self._phaseCg_GP1_CgP1[dim]
            this_base = self._base_airplane.Cg_GP1_CgP1[dim]

            if this_spacing == "sine":
                thisCg_GP1_CgP1[dim] = _oscillation.oscillating_sin_at_time(
                    amp=this_amp,
                    period=this_period,
                    phase=this_phase,
                    base=this_base,
                    time=time,
                )
            elif this_spacing == "uniform":
                thisCg_GP1_CgP1[dim] = _oscillation.oscillating_lin_at_time(
                    amp=this_amp,
                    period=this_period,
                    phase=this_phase,
                    base=this_base,
                    time=time,
                )
            elif callable(this_spacing):
                thisCg_GP1_CgP1[dim] = _oscillation.oscillating_custom_at_time(
                    amp=this_amp,
                    period=this_period,
                    phase=this_phase,
                    base=this_base,
                    time=time,
                    custom_function=this_spacing,
                )
            else:
                raise ValueError(f"Invalid spacing value: {this_spacing}")

        # Generate the Wings for this time step.
        these_wings = []
        for wing_movement in self._wing_movements:
            these_wings.append(
                wing_movement._generate_wing_at_time_step(step, delta_time)
            )

        # The reference dimensions are inherited from the base Airplane rather than
        # recomputed from this time step's Wings, so every time step's load coefficients
        # share one normalization.
        return _geometry.airplane.Airplane(
            wings=these_wings,
            name=self._base_airplane.name,
            Cg_GP1_CgP1=thisCg_GP1_CgP1,
            weight=self._base_airplane.weight,
            s_ref=self._base_airplane.s_ref,
            c_ref=self._base_airplane.c_ref,
            b_ref=self._base_airplane.b_ref,
        )

    def _generate_airplanes(
        self, num_steps: int, delta_time: float | int
    ) -> list[_geometry.airplane.Airplane]:
        """Creates the Airplane at each time step, and returns them in a list.

        For static geometry (no periodic motion), this method optimizes performance by
        creating the first Airplane with full mesh generation, then using deepcopy for
        subsequent time steps. This avoids redundant mesh generation when the geometry
        is identical across all steps.

        :param num_steps: The number of time steps in this movement. It must be a
            positive int.
        :param delta_time: The time between each time step. It must be a positive number
            (float or int), and will be converted internally to a float. The units are
            in seconds.
        :return: The list of Airplanes associated with this movement.
        """
        num_steps = _parameter_validation.int_in_range_return_int(
            num_steps,
            "num_steps",
            min_val=1,
            min_inclusive=True,
        )
        delta_time = _parameter_validation.number_in_range_return_float(
            delta_time, "delta_time", min_val=0.0, min_inclusive=False
        )

        # Check if geometry is static (no periodic motion).
        is_static_geometry = self._max_period == 0.0

        if is_static_geometry:
            # Optimization for static geometry: create first Airplane with full mesh
            # generation, then deepcopy for subsequent steps.
            return self._generate_airplanes_static(num_steps, delta_time)
        else:
            # For variable geometry, use the standard approach.
            return self._generate_airplanes_variable(num_steps, delta_time)

    def _generate_airplanes_static(
        self, num_steps: int, delta_time: float
    ) -> list[_geometry.airplane.Airplane]:
        """Generates Airplanes for static geometry using deepcopy optimization.

        Creates the first Airplane with full mesh generation, then uses deepcopy for
        subsequent time steps to avoid redundant mesh generation.

        :param num_steps: The number of time steps.
        :param delta_time: The time between each time step in seconds.
        :return: The list of Airplanes.
        """
        # Create the first Airplane (triggers full mesh generation).
        first_airplane = self._generate_airplane_at_time_step(0, delta_time)

        # Create list with first Airplane.
        airplanes = [first_airplane]

        # Create copies for remaining steps with different Cg_GP1_CgP1 positions.
        for step in range(1, num_steps):
            time = step * delta_time

            # Evaluate Cg_GP1_CgP1 at this step.
            thisCg_GP1_CgP1 = np.zeros(3, dtype=float)
            for dim in range(3):
                this_spacing = self._spacingCg_GP1_CgP1[dim]
                this_amp = self._ampCg_GP1_CgP1[dim]
                this_period = self._periodCg_GP1_CgP1[dim]
                this_phase = self._phaseCg_GP1_CgP1[dim]
                this_base = self._base_airplane.Cg_GP1_CgP1[dim]

                if this_spacing == "sine":
                    thisCg_GP1_CgP1[dim] = _oscillation.oscillating_sin_at_time(
                        amp=this_amp,
                        period=this_period,
                        phase=this_phase,
                        base=this_base,
                        time=time,
                    )
                elif this_spacing == "uniform":
                    thisCg_GP1_CgP1[dim] = _oscillation.oscillating_lin_at_time(
                        amp=this_amp,
                        period=this_period,
                        phase=this_phase,
                        base=this_base,
                        time=time,
                    )
                elif callable(this_spacing):
                    thisCg_GP1_CgP1[dim] = _oscillation.oscillating_custom_at_time(
                        amp=this_amp,
                        period=this_period,
                        phase=this_phase,
                        base=this_base,
                        time=time,
                        custom_function=this_spacing,
                    )
                else:
                    raise ValueError(f"Invalid spacing value: {this_spacing}")

            copied_airplane = first_airplane._deep_copy_with_Cg_GP1_CgP1(
                thisCg_GP1_CgP1
            )
            airplanes.append(copied_airplane)

        return airplanes

    def _generate_airplanes_variable(
        self, num_steps: int, delta_time: float
    ) -> list[_geometry.airplane.Airplane]:
        """Generates Airplanes for variable (periodic) geometry.

        Uses a conservative optimization approach that validates periodicity before
        applying deepcopy optimization. If validation fails, falls back to standard
        generation.

        :param num_steps: The number of time steps.
        :param delta_time: The time between each time step in seconds.
        :return: The list of Airplanes.
        """
        # Step 1: Calculate geometry LCM period.
        geometry_lcm = self._geometry_lcm_period()

        # Step 2: Pre-validation checks. Check if period aligns cleanly with delta_time.
        intervals_per_period_float = geometry_lcm / delta_time
        intervals_per_period = int(round(intervals_per_period_float))

        alignment_error = abs(intervals_per_period_float - intervals_per_period)
        if alignment_error > 1e-6:
            # Period doesn't align with time steps. Fall back to standard generation.
            return self._generate_airplanes_variable_standard(num_steps, delta_time)

        # Check if there's meaningful benefit.
        if num_steps <= intervals_per_period:
            # No repetition occurs. No benefit from optimization.
            return self._generate_airplanes_variable_standard(num_steps, delta_time)

        # Step 3: Generate first period + one validation step.
        validation_num_steps = intervals_per_period + 1

        # Create an empty 2D ndarray to hold Wings for validation steps.
        wings = np.empty(
            (len(self._wing_movements), validation_num_steps), dtype=object
        )

        # Iterate through the CoreWingMovements.
        for wing_movement_id, wing_movement in enumerate(self._wing_movements):
            this_wings_list_of_wings = np.array(
                wing_movement._generate_wings(
                    num_steps=validation_num_steps, delta_time=delta_time
                )
            )
            wings[wing_movement_id, :] = this_wings_list_of_wings

        # Step 4: Validate periodicity. Compare step 0 geometry to step
        # intervals_per_period.
        if not self._geometry_matches(
            wings_step_a=wings[:, 0],
            wings_step_b=wings[:, intervals_per_period],
            tolerance=1e-9,
        ):
            # Geometry doesn't repeat as expected. Fall back to standard generation.
            return self._generate_airplanes_variable_standard(num_steps, delta_time)

        # Step 5: Create Airplanes for first period.
        first_period_airplanes = []
        for step in range(intervals_per_period):
            this_airplane = self._generate_airplane_at_time_step(step, delta_time)
            first_period_airplanes.append(this_airplane)

        # Step 6: Create copies for remaining steps with different Cg_GP1_CgP1.
        airplanes = list(first_period_airplanes)
        for step in range(intervals_per_period, num_steps):
            source_step = step % intervals_per_period

            # Evaluate Cg_GP1_CgP1 at this step.
            time = step * delta_time
            thisCg_GP1_CgP1 = np.zeros(3, dtype=float)
            for dim in range(3):
                this_spacing = self._spacingCg_GP1_CgP1[dim]
                this_amp = self._ampCg_GP1_CgP1[dim]
                this_period = self._periodCg_GP1_CgP1[dim]
                this_phase = self._phaseCg_GP1_CgP1[dim]
                this_base = self._base_airplane.Cg_GP1_CgP1[dim]

                if this_spacing == "sine":
                    thisCg_GP1_CgP1[dim] = _oscillation.oscillating_sin_at_time(
                        amp=this_amp,
                        period=this_period,
                        phase=this_phase,
                        base=this_base,
                        time=time,
                    )
                elif this_spacing == "uniform":
                    thisCg_GP1_CgP1[dim] = _oscillation.oscillating_lin_at_time(
                        amp=this_amp,
                        period=this_period,
                        phase=this_phase,
                        base=this_base,
                        time=time,
                    )
                elif callable(this_spacing):
                    thisCg_GP1_CgP1[dim] = _oscillation.oscillating_custom_at_time(
                        amp=this_amp,
                        period=this_period,
                        phase=this_phase,
                        base=this_base,
                        time=time,
                        custom_function=this_spacing,
                    )
                else:
                    raise ValueError(f"Invalid spacing value: {this_spacing}")

            copied_airplane = first_period_airplanes[
                source_step
            ]._deep_copy_with_Cg_GP1_CgP1(thisCg_GP1_CgP1)
            airplanes.append(copied_airplane)

        return airplanes

    def _generate_airplanes_variable_standard(
        self, num_steps: int, delta_time: float
    ) -> list[_geometry.airplane.Airplane]:
        """Generates Airplanes for variable geometry using standard approach.

        Creates new Airplanes for each time step without optimization.

        :param num_steps: The number of time steps.
        :param delta_time: The time between each time step in seconds.
        :return: The list of Airplanes.
        """
        airplanes = []
        for step in range(num_steps):
            airplanes.append(self._generate_airplane_at_time_step(step, delta_time))

        return airplanes

    def _geometry_lcm_period(self) -> float:
        """Calculates the LCM of all geometry related periods.

        Excludes OperatingPoint periods since those don't affect geometry. Uses the
        _all_periods property which already collects only geometry related periods.

        :return: The LCM of all geometry related periods in seconds. Returns 0.0 if all
            geometry is static.
        """
        return lcm_multiple(list(self._all_periods))

    @staticmethod
    def _geometry_matches(
        wings_step_a: np.ndarray,
        wings_step_b: np.ndarray,
        tolerance: float = 1e-9,
    ) -> bool:
        """Compares two sets of Wings to verify their geometry matches within tolerance.

        Checks Wing position (Ler_Gs_Cgs), Wing angles (angles_Gs_to_Wn_ixyz), and Panel
        corner positions (Frpp_G_Cg, Flpp_G_Cg, Blpp_G_Cg, Brpp_G_Cg).

        :param wings_step_a: A (num_wings,) ndarray of Wings from the first time step.
        :param wings_step_b: A (num_wings,) ndarray of Wings from the second time step.
        :param tolerance: The tolerance for floating point comparison. The default is
            1e-9.
        :return: True if all geometry attributes match within tolerance, False
            otherwise.
        """
        if len(wings_step_a) != len(wings_step_b):
            return False

        for wing_a, wing_b in zip(wings_step_a, wings_step_b):
            # Check Wing position.
            if not np.allclose(
                wing_a.Ler_Gs_Cgs, wing_b.Ler_Gs_Cgs, atol=tolerance, rtol=0.0
            ):
                return False

            # Check Wing angles.
            if not np.allclose(
                wing_a.angles_Gs_to_Wn_ixyz,
                wing_b.angles_Gs_to_Wn_ixyz,
                atol=tolerance,
                rtol=0.0,
            ):
                return False

            # Check Panel corner positions if Wings are meshed.
            if wing_a._panels is not None and wing_b._panels is not None:
                if wing_a._panels.shape != wing_b._panels.shape:
                    return False

                for i in range(wing_a._panels.shape[0]):
                    for j in range(wing_a._panels.shape[1]):
                        panel_a = wing_a._panels[i, j]
                        panel_b = wing_b._panels[i, j]

                        # Check all four corner positions.
                        if not np.allclose(
                            panel_a.Frpp_G_Cg,
                            panel_b.Frpp_G_Cg,
                            atol=tolerance,
                            rtol=0.0,
                        ):
                            return False
                        if not np.allclose(
                            panel_a.Flpp_G_Cg,
                            panel_b.Flpp_G_Cg,
                            atol=tolerance,
                            rtol=0.0,
                        ):
                            return False
                        if not np.allclose(
                            panel_a.Blpp_G_Cg,
                            panel_b.Blpp_G_Cg,
                            atol=tolerance,
                            rtol=0.0,
                        ):
                            return False
                        if not np.allclose(
                            panel_a.Brpp_G_Cg,
                            panel_b.Brpp_G_Cg,
                            atol=tolerance,
                            rtol=0.0,
                        ):
                            return False

        return True


class CoreMovement:
    """A core class used to contain the shared foundation of Movement and its feature
    variant siblings.

    See Movement for full documentation of the shared interface.

    CoreMovement holds the fundamental parameters and shared derived properties that all
    Movement variants need. Unlike Movement, CoreMovement requires delta_time and
    num_steps to be provided directly and does not perform automatic estimation or batch
    generation.
    """

    __slots__ = (
        "_airplane_movements",
        "_operating_point_movement",
        "_delta_time",
        "_num_steps",
        "_max_wake_rows",
        "_lcm_period_cache",
        "_max_period_cache",
        "_min_period_cache",
        "_static_cache",
    )

    def __init__(
        self,
        airplane_movements: Sequence[CoreAirplaneMovement],
        operating_point_movement: CoreOperatingPointMovement,
        delta_time: float | int,
        num_steps: int,
        max_wake_rows: int | None = None,
    ) -> None:
        """The initialization method.

        See Movement's initialization method for full parameter descriptions.

        :param airplane_movements: The CoreAirplaneMovements for each Airplane.
        :param operating_point_movement: The CoreOperatingPointMovement for operating
            conditions.
        :param delta_time: The time step size in seconds. Must be positive.
        :param num_steps: The number of time steps. Must be a positive int.
        :param max_wake_rows: The maximum chordwise wake rows per Wing. The default is
            None (no truncation).
        :return: None
        """
        # Validate and store the CoreAirplaneMovements.
        if not isinstance(airplane_movements, list):
            raise TypeError("airplane_movements must be a list.")
        if len(airplane_movements) < 1:
            raise ValueError("airplane_movements must have at least one element.")
        for airplane_movement in airplane_movements:
            if not isinstance(airplane_movement, CoreAirplaneMovement):
                raise TypeError(
                    "Every element in airplane_movements must be a "
                    "CoreAirplaneMovement."
                )
        # Store as tuple to prevent external mutation.
        self._airplane_movements: tuple[CoreAirplaneMovement, ...] = tuple(
            airplane_movements
        )

        # Validate and store the CoreOperatingPointMovement.
        if not isinstance(
            operating_point_movement,
            CoreOperatingPointMovement,
        ):
            raise TypeError(
                "operating_point_movement must be a CoreOperatingPointMovement."
            )
        self._operating_point_movement = operating_point_movement

        # Initialize the caches for the properties derived from the immutable
        # attributes. These are initialized early because static is accessed below
        # during __init__ to validate max_wake_rows.
        self._lcm_period_cache: float | None = None
        self._max_period_cache: float | None = None
        self._min_period_cache: float | None = None
        self._static_cache: bool | None = None

        # Validate and store delta_time.
        delta_time = _parameter_validation.number_in_range_return_float(
            delta_time, "delta_time", min_val=0.0, min_inclusive=False
        )
        self._delta_time: float = delta_time

        # Validate and store num_steps.
        num_steps = _parameter_validation.int_in_range_return_int(
            num_steps,
            "num_steps",
            min_val=1,
            min_inclusive=True,
        )
        self._num_steps: int = num_steps

        # Validate and store max_wake_rows.
        if max_wake_rows is not None:
            max_wake_rows = _parameter_validation.int_in_range_return_int(
                max_wake_rows,
                "max_wake_rows",
                min_val=1,
                min_inclusive=True,
            )
        self._max_wake_rows = max_wake_rows

    # --- Immutable: read only properties ---
    @property
    def airplane_movements(
        self,
    ) -> tuple[CoreAirplaneMovement, ...]:
        return self._airplane_movements

    @property
    def operating_point_movement(
        self,
    ) -> CoreOperatingPointMovement:
        return self._operating_point_movement

    @property
    def delta_time(self) -> float:
        return self._delta_time

    @property
    def num_steps(self) -> int:
        return self._num_steps

    @property
    def max_wake_rows(self) -> int | None:
        return self._max_wake_rows

    # --- Immutable derived: manual lazy caching ---
    @property
    def _lcm_period(self) -> float:
        """The least common multiple of all motion periods, ensuring all motions
        complete an integer number of cycles when cycle averaging forces and moments.

        Using the LCM ensures that when cycle averaging forces and moments, we capture a
        complete cycle of all motions, not just the longest one. For example, if one
        motion has a period of 2.0 s and another has a period of 3.0 s, the LCM is 6.0,
        which contains exactly 3 cycles of the first motion and 2 cycles of the second.

        :return: The LCM period in seconds. If all the motion is static, this will be
            0.0.
        """
        if self._lcm_period_cache is None:
            # Collect all periods from AirplaneMovements.
            all_periods: list[float] = []
            for airplane_movement in self._airplane_movements:
                all_periods.extend(airplane_movement._all_periods)

            # Add the OperatingPointMovement period.
            all_periods.append(self._operating_point_movement._max_period)

            self._lcm_period_cache = lcm_multiple(all_periods)
        return self._lcm_period_cache

    @property
    def _max_period(self) -> float:
        """The longest period of motion across each Airplane's movement class, each
        Wing's movement class, each WingCrossSection's movement class, and the
        OperatingPoint's movement class.

        For cycle averaging calculations, _lcm_period should be used instead of
        _max_period to ensure all motions complete an integer number of cycles.

        :return: The longest period in seconds. If all the motion is static, this will
            be 0.0.
        """
        if self._max_period_cache is None:
            # Iterate through the AirplaneMovements and find the one with the largest
            # max period.
            airplane_movement_max_periods = []
            for airplane_movement in self._airplane_movements:
                airplane_movement_max_periods.append(airplane_movement._max_period)
            max_airplane_period = max(airplane_movement_max_periods)

            # The global max period is the maximum of the max AirplaneMovement period
            # and the OperatingPointMovement max period.
            self._max_period_cache = max(
                max_airplane_period,
                self._operating_point_movement._max_period,
            )
        return self._max_period_cache

    @property
    def _min_period(self) -> float:
        """The shortest non zero period of motion across each Airplane's movement class,
        each Wing's movement class, each WingCrossSection's movement class, and the
        OperatingPoint's movement class.

        :return: The shortest non zero period in seconds. If all the motion is static,
            this will be 0.0.
        """
        if self._min_period_cache is None:
            # Collect all periods from AirplaneMovements.
            all_periods: list[float] = []
            for airplane_movement in self._airplane_movements:
                all_periods.extend(airplane_movement._all_periods)

            # Add the OperatingPointMovement period.
            op_period = self._operating_point_movement._max_period
            if op_period != 0.0:
                all_periods.append(op_period)

            # Filter out zero periods and find the minimum.
            non_zero_periods = [p for p in all_periods if p != 0.0]
            if not non_zero_periods:
                self._min_period_cache = 0.0
            else:
                self._min_period_cache = min(non_zero_periods)
        return self._min_period_cache

    @property
    def _static(self) -> bool:
        """Flags if all motion across each Airplane's movement class, each Wing's
        movement class, each WingCrossSection's movement class, and the OperatingPoint's
        movement class is static.

        :return: True if all motion is static. False otherwise.
        """
        if self._static_cache is None:
            self._static_cache = self._max_period == 0
        return self._static_cache


class CoreUnsteadyProblem:
    """A core class used to contain the shared foundation of UnsteadyProblem and its
    feature variant siblings.

    See UnsteadyProblem for full documentation of the shared interface.

    CoreUnsteadyProblem holds the time stepping parameters, wake truncation setting,
    result storage mode, and the load result tuples that the solver populates through
    _record_final_loads, along with read only properties that expose those tuples and
    that derive the named load quantities from the wind axes tuples. Unlike
    UnsteadyProblem, it does not take a Movement or pre create SteadyProblems. Feature
    variants (FreeFlightUnsteadyProblem, AeroelasticUnsteadyProblem) extend this class
    and provide SteadyProblems dynamically at each time step.
    """

    __slots__ = (
        "_only_final_results",
        "_num_steps",
        "_delta_time",
        "_max_wake_rows",
        "_first_averaging_step",
        "_first_results_step",
        "_finalForces_W",
        "_finalForceCoefficients_W",
        "_finalForces_G",
        "_finalForceCoefficients_G",
        "_finalMoments_G_Cg",
        "_finalMomentCoefficients_G_Cg",
        "_finalMoments_W_Cg",
        "_finalMomentCoefficients_W_Cg",
        "_finalMeanForces_W",
        "_finalMeanForceCoefficients_W",
        "_finalMeanForces_G",
        "_finalMeanForceCoefficients_G",
        "_finalMeanMoments_G_Cg",
        "_finalMeanMomentCoefficients_G_Cg",
        "_finalMeanMoments_W_Cg",
        "_finalMeanMomentCoefficients_W_Cg",
    )

    def __init__(
        self,
        only_final_results: bool | np.bool,
        delta_time: float | int,
        num_steps: int,
        max_wake_rows: int | None,
        lcm_period: float | int,
    ) -> None:
        """The initialization method.

        See UnsteadyProblem's initialization method for full parameter descriptions.

        :param only_final_results: Determines whether the solver will only calculate
            loads for the final time step or final cycle.
        :param delta_time: The time step size in seconds. Must be positive.
        :param num_steps: The number of time steps. Must be a positive int.
        :param max_wake_rows: The maximum chordwise wake rows per Wing. None means no
            truncation.
        :param lcm_period: The least common multiple of all motion periods in seconds.
            Used to compute the first averaging step. Must be non negative. A value of
            0.0 indicates static motion.
        :return: None
        """
        # Validate and store immutable attributes.
        self._only_final_results: bool = _parameter_validation.boolLike_return_bool(
            only_final_results, "only_final_results"
        )

        self._delta_time: float = _parameter_validation.number_in_range_return_float(
            delta_time, "delta_time", min_val=0.0, min_inclusive=False
        )

        self._num_steps: int = _parameter_validation.int_in_range_return_int(
            num_steps, "num_steps", min_val=1, min_inclusive=True
        )

        if max_wake_rows is not None:
            max_wake_rows = _parameter_validation.int_in_range_return_int(
                max_wake_rows,
                "max_wake_rows",
                min_val=1,
                min_inclusive=True,
            )
        self._max_wake_rows: int | None = max_wake_rows

        lcm_period = _parameter_validation.number_in_range_return_float(
            lcm_period, "lcm_period", min_val=0.0, min_inclusive=True
        )

        # For CoreUnsteadyProblems with a static CoreMovement, we are typically
        # interested in the final time step's forces and moments, which, assuming
        # convergence, will be the most accurate. For CoreUnsteadyProblems with cyclic
        # movement (e.g., flapping wings), we are typically interested in the forces and
        # moments averaged over the last cycle simulated. Use the LCM of all motion
        # periods to ensure we average over a complete cycle of all motions. The final
        # time step is num_steps - 1, and a cycle spans lcm_period / delta_time
        # intervals, so the averaging window starts that many time steps before it.
        # Round the interval count up within a tolerance so that float rounding can't
        # add an interval to the window.
        self._first_averaging_step: int
        if lcm_period == 0:
            self._first_averaging_step = self._num_steps - 1
        else:
            num_averaging_intervals = ceil_within_tolerance(
                lcm_period / self._delta_time
            )
            self._first_averaging_step = max(
                0, self._num_steps - 1 - num_averaging_intervals
            )

        # If we only want to calculate forces and moments for the final cycle (for
        # cyclic motion) or for the final time step (for static motion), set the first
        # step to calculate results to the first averaging step. Otherwise, set it to
        # zero, which is the first time step.
        self._first_results_step: int
        if self._only_final_results:
            self._first_results_step = self._first_averaging_step
        else:
            self._first_results_step = 0

        # Initialize empty tuples to hold the final loads and load coefficients each
        # Airplane experiences. These will only be populated if this
        # CoreUnsteadyProblem's motion is static. The solver populates them through
        # _record_final_loads. In these per-Airplane tuples, the G and Cg IDs are used
        # without an Airplane index to implicitly mean "in the entry's own Airplane's
        # geometry axes" and "relative to the entry's own Airplane's CG".
        self._finalForces_W: tuple[np.ndarray, ...] = ()
        self._finalForceCoefficients_W: tuple[np.ndarray, ...] = ()
        self._finalForces_G: tuple[np.ndarray, ...] = ()
        self._finalForceCoefficients_G: tuple[np.ndarray, ...] = ()
        self._finalMoments_G_Cg: tuple[np.ndarray, ...] = ()
        self._finalMomentCoefficients_G_Cg: tuple[np.ndarray, ...] = ()
        self._finalMoments_W_Cg: tuple[np.ndarray, ...] = ()
        self._finalMomentCoefficients_W_Cg: tuple[np.ndarray, ...] = ()

        # Initialize empty tuples to hold the final cycle averaged loads and load
        # coefficients each Airplane experiences. These will only be populated if this
        # CoreUnsteadyProblem's motion is cyclic. The solver populates them through
        # _record_final_loads. In these per-Airplane tuples, the G and Cg IDs are used
        # without an Airplane index to implicitly mean "in the entry's own Airplane's
        # geometry axes" and "relative to the entry's own Airplane's CG".
        self._finalMeanForces_W: tuple[np.ndarray, ...] = ()
        self._finalMeanForceCoefficients_W: tuple[np.ndarray, ...] = ()
        self._finalMeanForces_G: tuple[np.ndarray, ...] = ()
        self._finalMeanForceCoefficients_G: tuple[np.ndarray, ...] = ()
        self._finalMeanMoments_G_Cg: tuple[np.ndarray, ...] = ()
        self._finalMeanMomentCoefficients_G_Cg: tuple[np.ndarray, ...] = ()
        self._finalMeanMoments_W_Cg: tuple[np.ndarray, ...] = ()
        self._finalMeanMomentCoefficients_W_Cg: tuple[np.ndarray, ...] = ()

    # --- Immutable: read only properties ---
    @property
    def only_final_results(self) -> bool:
        return self._only_final_results

    @property
    def num_steps(self) -> int:
        return self._num_steps

    @property
    def delta_time(self) -> float:
        return self._delta_time

    @property
    def first_averaging_step(self) -> int:
        return self._first_averaging_step

    @property
    def first_results_step(self) -> int:
        return self._first_results_step

    @property
    def max_wake_rows(self) -> int | None:
        return self._max_wake_rows

    @property
    def movement(self) -> CoreMovement:
        # This stub lets the UnsteadyRingVortexLatticeMethodSolver access movement and
        # steady_problems on any CoreUnsteadyProblem without knowing the concrete
        # subclass.
        raise NotImplementedError(
            "Subclasses of CoreUnsteadyProblem must override the movement property."
        )

    @property
    def steady_problems(self) -> tuple[_problems.SteadyProblem, ...]:
        # This stub lets the UnsteadyRingVortexLatticeMethodSolver access movement and
        # steady_problems on any CoreUnsteadyProblem without knowing the concrete
        # subclass.
        raise NotImplementedError(
            "Subclasses of CoreUnsteadyProblem must override the steady_problems "
            "property."
        )

    # --- Solver populated: read only properties ---
    @property
    def finalForces_W(self) -> tuple[np.ndarray, ...]:
        """The final force experienced by each Airplane (in wind axes).

        :return: A tuple of (3,) ndarrays of floats, one per Airplane. The units are in
            Newtons. The ndarrays are read only. Empty until the solver populates it,
            which it does only for static motion.
        """
        return self._finalForces_W

    @property
    def finalForceCoefficients_W(self) -> tuple[np.ndarray, ...]:
        """The final force coefficients experienced by each Airplane (in wind axes).

        :return: A tuple of (3,) ndarrays of floats, one per Airplane. The ndarrays are
            read only. Empty until the solver populates it, which it does only for
            static motion.
        """
        return self._finalForceCoefficients_W

    @property
    def finalForces_G(self) -> tuple[np.ndarray, ...]:
        """The final force experienced by each Airplane (in its own geometry axes).

        :return: A tuple of (3,) ndarrays of floats, one per Airplane. The units are in
            Newtons. The ndarrays are read only. Empty until the solver populates it,
            which it does only for static motion.
        """
        return self._finalForces_G

    @property
    def finalForceCoefficients_G(self) -> tuple[np.ndarray, ...]:
        """The final force coefficients experienced by each Airplane (in its own
        geometry axes).

        :return: A tuple of (3,) ndarrays of floats, one per Airplane. The ndarrays are
            read only. Empty until the solver populates it, which it does only for
            static motion.
        """
        return self._finalForceCoefficients_G

    @property
    def finalMoments_G_Cg(self) -> tuple[np.ndarray, ...]:
        """The final moment experienced by each Airplane (in its own geometry axes,
        relative to its own CG).

        :return: A tuple of (3,) ndarrays of floats, one per Airplane. The units are in
            Newton-meters. The ndarrays are read only. Empty until the solver populates
            it, which it does only for static motion.
        """
        return self._finalMoments_G_Cg

    @property
    def finalMomentCoefficients_G_Cg(self) -> tuple[np.ndarray, ...]:
        """The final moment coefficients experienced by each Airplane (in its own
        geometry axes, relative to its own CG).

        :return: A tuple of (3,) ndarrays of floats, one per Airplane. The ndarrays are
            read only. Empty until the solver populates it, which it does only for
            static motion.
        """
        return self._finalMomentCoefficients_G_Cg

    @property
    def finalMoments_W_Cg(self) -> tuple[np.ndarray, ...]:
        """The final moment experienced by each Airplane (in wind axes, relative to its
        own CG).

        :return: A tuple of (3,) ndarrays of floats, one per Airplane. The units are in
            Newton-meters. The ndarrays are read only. Empty until the solver populates
            it, which it does only for static motion.
        """
        return self._finalMoments_W_Cg

    @property
    def finalMomentCoefficients_W_Cg(self) -> tuple[np.ndarray, ...]:
        """The final moment coefficients experienced by each Airplane (in wind axes,
        relative to its own CG).

        :return: A tuple of (3,) ndarrays of floats, one per Airplane. The ndarrays are
            read only. Empty until the solver populates it, which it does only for
            static motion.
        """
        return self._finalMomentCoefficients_W_Cg

    @property
    def finalMeanForces_W(self) -> tuple[np.ndarray, ...]:
        """The final cycle averaged force experienced by each Airplane (in wind axes).

        :return: A tuple of (3,) ndarrays of floats, one per Airplane. The units are in
            Newtons. The ndarrays are read only. Empty until the solver populates it,
            which it does only for cyclic motion.
        """
        return self._finalMeanForces_W

    @property
    def finalMeanForceCoefficients_W(self) -> tuple[np.ndarray, ...]:
        """The final cycle averaged force coefficients experienced by each Airplane (in
        wind axes).

        :return: A tuple of (3,) ndarrays of floats, one per Airplane. The ndarrays are
            read only. Empty until the solver populates it, which it does only for
            cyclic motion.
        """
        return self._finalMeanForceCoefficients_W

    @property
    def finalMeanForces_G(self) -> tuple[np.ndarray, ...]:
        """The final cycle averaged force experienced by each Airplane (in its own
        geometry axes).

        :return: A tuple of (3,) ndarrays of floats, one per Airplane. The units are in
            Newtons. The ndarrays are read only. Empty until the solver populates it,
            which it does only for cyclic motion.
        """
        return self._finalMeanForces_G

    @property
    def finalMeanForceCoefficients_G(self) -> tuple[np.ndarray, ...]:
        """The final cycle averaged force coefficients experienced by each Airplane (in
        its own geometry axes).

        :return: A tuple of (3,) ndarrays of floats, one per Airplane. The ndarrays are
            read only. Empty until the solver populates it, which it does only for
            cyclic motion.
        """
        return self._finalMeanForceCoefficients_G

    @property
    def finalMeanMoments_G_Cg(self) -> tuple[np.ndarray, ...]:
        """The final cycle averaged moment experienced by each Airplane (in its own
        geometry axes, relative to its own CG).

        :return: A tuple of (3,) ndarrays of floats, one per Airplane. The units are in
            Newton-meters. The ndarrays are read only. Empty until the solver populates
            it, which it does only for cyclic motion.
        """
        return self._finalMeanMoments_G_Cg

    @property
    def finalMeanMomentCoefficients_G_Cg(self) -> tuple[np.ndarray, ...]:
        """The final cycle averaged moment coefficients experienced by each Airplane (in
        its own geometry axes, relative to its own CG).

        :return: A tuple of (3,) ndarrays of floats, one per Airplane. The ndarrays are
            read only. Empty until the solver populates it, which it does only for
            cyclic motion.
        """
        return self._finalMeanMomentCoefficients_G_Cg

    @property
    def finalMeanMoments_W_Cg(self) -> tuple[np.ndarray, ...]:
        """The final cycle averaged moment experienced by each Airplane (in wind axes,
        relative to its own CG).

        :return: A tuple of (3,) ndarrays of floats, one per Airplane. The units are in
            Newton-meters. The ndarrays are read only. Empty until the solver populates
            it, which it does only for cyclic motion.
        """
        return self._finalMeanMoments_W_Cg

    @property
    def finalMeanMomentCoefficients_W_Cg(self) -> tuple[np.ndarray, ...]:
        """The final cycle averaged moment coefficients experienced by each Airplane (in
        wind axes, relative to its own CG).

        :return: A tuple of (3,) ndarrays of floats, one per Airplane. The ndarrays are
            read only. Empty until the solver populates it, which it does only for
            cyclic motion.
        """
        return self._finalMeanMomentCoefficients_W_Cg

    def _record_final_loads(
        self,
        *,
        cycle_averaged: bool,
        stackForces_W: np.ndarray,
        stackForceCoefficients_W: np.ndarray,
        stackForces_G: np.ndarray,
        stackForceCoefficients_G: np.ndarray,
        stackMoments_G_Cg: np.ndarray,
        stackMomentCoefficients_G_Cg: np.ndarray,
        stackMoments_W_Cg: np.ndarray,
        stackMomentCoefficients_W_Cg: np.ndarray,
    ) -> None:
        """Records each Airplane's final loads and load coefficients as tuples of read
        only ndarrays.

        It is called by the solver at the end of a run. It replaces whatever the tuples
        it records to held before.

        In the parameters below, N is the number of Airplanes, and the G and Cg IDs are
        used without an Airplane index to implicitly mean "in the row's own Airplane's
        geometry axes" and "relative to the row's own Airplane's CG".

        :param cycle_averaged: True to record to the final cycle averaged tuples, which
            is what the solver does for cyclic motion. False to record to the final
            tuples, which is what the solver does for static motion.
        :param stackForces_W: A (N,3) ndarray of floats holding each Airplane's force
            (in wind axes). The units are in Newtons.
        :param stackForceCoefficients_W: A (N,3) ndarray of floats holding each
            Airplane's force coefficients (in wind axes).
        :param stackForces_G: A (N,3) ndarray of floats holding each Airplane's force
            (in geometry axes). The units are in Newtons.
        :param stackForceCoefficients_G: A (N,3) ndarray of floats holding each
            Airplane's force coefficients (in geometry axes).
        :param stackMoments_G_Cg: A (N,3) ndarray of floats holding each Airplane's
            moment (in geometry axes, relative to the CG). The units are in Newton-
            meters.
        :param stackMomentCoefficients_G_Cg: A (N,3) ndarray of floats holding each
            Airplane's moment coefficients (in geometry axes, relative to the CG).
        :param stackMoments_W_Cg: A (N,3) ndarray of floats holding each Airplane's
            moment (in wind axes, relative to the CG). The units are in Newton-meters.
        :param stackMomentCoefficients_W_Cg: A (N,3) ndarray of floats holding each
            Airplane's moment coefficients (in wind axes, relative to the CG).
        :return: None
        """
        # Copy each stack so the recorded loads share no memory with the caller's
        # ndarrays, make the copy read only, and split it into one row per Airplane. The
        # rows are views of the read only copy, so they are read only too.
        load_tuples: list[tuple[np.ndarray, ...]] = []
        for stack in (
            stackForces_W,
            stackForceCoefficients_W,
            stackForces_G,
            stackForceCoefficients_G,
            stackMoments_G_Cg,
            stackMomentCoefficients_G_Cg,
            stackMoments_W_Cg,
            stackMomentCoefficients_W_Cg,
        ):
            stack_copy = stack.copy()
            stack_copy.flags.writeable = False
            load_tuples.append(tuple(stack_copy))

        if cycle_averaged:
            (
                self._finalMeanForces_W,
                self._finalMeanForceCoefficients_W,
                self._finalMeanForces_G,
                self._finalMeanForceCoefficients_G,
                self._finalMeanMoments_G_Cg,
                self._finalMeanMomentCoefficients_G_Cg,
                self._finalMeanMoments_W_Cg,
                self._finalMeanMomentCoefficients_W_Cg,
            ) = load_tuples
        else:
            (
                self._finalForces_W,
                self._finalForceCoefficients_W,
                self._finalForces_G,
                self._finalForceCoefficients_G,
                self._finalMoments_G_Cg,
                self._finalMomentCoefficients_G_Cg,
                self._finalMoments_W_Cg,
                self._finalMomentCoefficients_W_Cg,
            ) = load_tuples

    # --- Solver populated derived: read only properties, no backing slots ---
    @property
    def finalInducedDrags_W(self) -> tuple[float, ...]:
        """The final induced drag force experienced by each Airplane (in wind axes).

        Induced drag points along the wind axes' -x basis direction, so each entry is
        the negative of the corresponding finalForces_W entry's x component.

        :return: The final induced drag forces in Newtons, one entry per Airplane. Empty
            if finalForces_W has not been populated.
        """
        return tuple(float(-entry[0]) for entry in self._finalForces_W)

    @property
    def finalCrosswindForces_W(self) -> tuple[float, ...]:
        """The final crosswind force experienced by each Airplane (in wind axes).

        Crosswind force points along the wind axes' -y basis direction, so each entry is
        the negative of the corresponding finalForces_W entry's y component.

        :return: The final crosswind forces in Newtons, one entry per Airplane. Empty if
            finalForces_W has not been populated.
        """
        return tuple(float(-entry[1]) for entry in self._finalForces_W)

    @property
    def finalLifts_W(self) -> tuple[float, ...]:
        """The final lift force experienced by each Airplane (in wind axes).

        Lift points along the wind axes' -z basis direction, so each entry is the
        negative of the corresponding finalForces_W entry's z component.

        :return: The final lift forces in Newtons, one entry per Airplane. Empty if
            finalForces_W has not been populated.
        """
        return tuple(float(-entry[2]) for entry in self._finalForces_W)

    @property
    def finalInducedDragCoefficients_W(self) -> tuple[float, ...]:
        """The final induced drag force coefficient experienced by each Airplane (in
        wind axes).

        Induced drag coefficient corresponds to the wind axes' -x basis direction, so
        each entry is the negative of the corresponding finalForceCoefficients_W entry's
        x component.

        :return: The final induced drag coefficients, one entry per Airplane. Empty if
            finalForceCoefficients_W has not been populated.
        """
        return tuple(float(-entry[0]) for entry in self._finalForceCoefficients_W)

    @property
    def finalCrosswindForceCoefficients_W(self) -> tuple[float, ...]:
        """The final crosswind force coefficient experienced by each Airplane (in wind
        axes).

        Crosswind force coefficient corresponds to the wind axes' -y basis direction, so
        each entry is the negative of the corresponding finalForceCoefficients_W entry's
        y component.

        :return: The final crosswind force coefficients, one entry per Airplane. Empty
            if finalForceCoefficients_W has not been populated.
        """
        return tuple(float(-entry[1]) for entry in self._finalForceCoefficients_W)

    @property
    def finalLiftCoefficients_W(self) -> tuple[float, ...]:
        """The final lift force coefficient experienced by each Airplane (in wind axes).

        Lift coefficient corresponds to the wind axes' -z basis direction, so each entry
        is the negative of the corresponding finalForceCoefficients_W entry's z
        component.

        :return: The final lift coefficients, one entry per Airplane. Empty if
            finalForceCoefficients_W has not been populated.
        """
        return tuple(float(-entry[2]) for entry in self._finalForceCoefficients_W)

    @property
    def finalRollingMoments_W_Cg(self) -> tuple[float, ...]:
        """The final rolling moment experienced by each Airplane (in wind axes, relative
        to its own CG).

        Rolling moment acts about the wind axes' +x basis direction, so each entry
        equals the corresponding finalMoments_W_Cg entry's x component.

        :return: The final rolling moments in Newton-meters, one entry per Airplane.
            Empty if finalMoments_W_Cg has not been populated.
        """
        return tuple(float(entry[0]) for entry in self._finalMoments_W_Cg)

    @property
    def finalPitchingMoments_W_Cg(self) -> tuple[float, ...]:
        """The final pitching moment experienced by each Airplane (in wind axes,
        relative to its own CG).

        Pitching moment acts about the wind axes' +y basis direction, so each entry
        equals the corresponding finalMoments_W_Cg entry's y component.

        :return: The final pitching moments in Newton-meters, one entry per Airplane.
            Empty if finalMoments_W_Cg has not been populated.
        """
        return tuple(float(entry[1]) for entry in self._finalMoments_W_Cg)

    @property
    def finalYawingMoments_W_Cg(self) -> tuple[float, ...]:
        """The final yawing moment experienced by each Airplane (in wind axes, relative
        to its own CG).

        Yawing moment acts about the wind axes' +z basis direction, so each entry equals
        the corresponding finalMoments_W_Cg entry's z component.

        :return: The final yawing moments in Newton-meters, one entry per Airplane.
            Empty if finalMoments_W_Cg has not been populated.
        """
        return tuple(float(entry[2]) for entry in self._finalMoments_W_Cg)

    @property
    def finalRollingMomentCoefficients_W_Cg(self) -> tuple[float, ...]:
        """The final rolling moment coefficient experienced by each Airplane (in wind
        axes, relative to its own CG).

        Rolling moment coefficient corresponds to the wind axes' +x basis direction, so
        each entry equals the corresponding finalMomentCoefficients_W_Cg entry's x
        component.

        :return: The final rolling moment coefficients, one entry per Airplane. Empty if
            finalMomentCoefficients_W_Cg has not been populated.
        """
        return tuple(float(entry[0]) for entry in self._finalMomentCoefficients_W_Cg)

    @property
    def finalPitchingMomentCoefficients_W_Cg(self) -> tuple[float, ...]:
        """The final pitching moment coefficient experienced by each Airplane (in wind
        axes, relative to its own CG).

        Pitching moment coefficient corresponds to the wind axes' +y basis direction, so
        each entry equals the corresponding finalMomentCoefficients_W_Cg entry's y
        component.

        :return: The final pitching moment coefficients, one entry per Airplane. Empty
            if finalMomentCoefficients_W_Cg has not been populated.
        """
        return tuple(float(entry[1]) for entry in self._finalMomentCoefficients_W_Cg)

    @property
    def finalYawingMomentCoefficients_W_Cg(self) -> tuple[float, ...]:
        """The final yawing moment coefficient experienced by each Airplane (in wind
        axes, relative to its own CG).

        Yawing moment coefficient corresponds to the wind axes' +z basis direction, so
        each entry equals the corresponding finalMomentCoefficients_W_Cg entry's z
        component.

        :return: The final yawing moment coefficients, one entry per Airplane. Empty if
            finalMomentCoefficients_W_Cg has not been populated.
        """
        return tuple(float(entry[2]) for entry in self._finalMomentCoefficients_W_Cg)

    @property
    def finalMeanInducedDrags_W(self) -> tuple[float, ...]:
        """The final cycle averaged induced drag force experienced by each Airplane (in
        wind axes).

        Induced drag points along the wind axes' -x basis direction, so each entry is
        the negative of the corresponding finalMeanForces_W entry's x component.

        :return: The final cycle averaged induced drag forces in Newtons, one entry per
            Airplane. Empty if finalMeanForces_W has not been populated.
        """
        return tuple(float(-entry[0]) for entry in self._finalMeanForces_W)

    @property
    def finalMeanCrosswindForces_W(self) -> tuple[float, ...]:
        """The final cycle averaged crosswind force experienced by each Airplane (in
        wind axes).

        Crosswind force points along the wind axes' -y basis direction, so each entry is
        the negative of the corresponding finalMeanForces_W entry's y component.

        :return: The final cycle averaged crosswind forces in Newtons, one entry per
            Airplane. Empty if finalMeanForces_W has not been populated.
        """
        return tuple(float(-entry[1]) for entry in self._finalMeanForces_W)

    @property
    def finalMeanLifts_W(self) -> tuple[float, ...]:
        """The final cycle averaged lift force experienced by each Airplane (in wind
        axes).

        Lift points along the wind axes' -z basis direction, so each entry is the
        negative of the corresponding finalMeanForces_W entry's z component.

        :return: The final cycle averaged lift forces in Newtons, one entry per
            Airplane. Empty if finalMeanForces_W has not been populated.
        """
        return tuple(float(-entry[2]) for entry in self._finalMeanForces_W)

    @property
    def finalMeanInducedDragCoefficients_W(self) -> tuple[float, ...]:
        """The final cycle averaged induced drag force coefficient experienced by each
        Airplane (in wind axes).

        Induced drag coefficient corresponds to the wind axes' -x basis direction, so
        each entry is the negative of the corresponding finalMeanForceCoefficients_W
        entry's x component.

        :return: The final cycle averaged induced drag coefficients, one entry per
            Airplane. Empty if finalMeanForceCoefficients_W has not been populated.
        """
        return tuple(float(-entry[0]) for entry in self._finalMeanForceCoefficients_W)

    @property
    def finalMeanCrosswindForceCoefficients_W(self) -> tuple[float, ...]:
        """The final cycle averaged crosswind force coefficient experienced by each
        Airplane (in wind axes).

        Crosswind force coefficient corresponds to the wind axes' -y basis direction, so
        each entry is the negative of the corresponding finalMeanForceCoefficients_W
        entry's y component.

        :return: The final cycle averaged crosswind force coefficients, one entry per
            Airplane. Empty if finalMeanForceCoefficients_W has not been populated.
        """
        return tuple(float(-entry[1]) for entry in self._finalMeanForceCoefficients_W)

    @property
    def finalMeanLiftCoefficients_W(self) -> tuple[float, ...]:
        """The final cycle averaged lift force coefficient experienced by each Airplane
        (in wind axes).

        Lift coefficient corresponds to the wind axes' -z basis direction, so each entry
        is the negative of the corresponding finalMeanForceCoefficients_W entry's z
        component.

        :return: The final cycle averaged lift coefficients, one entry per Airplane.
            Empty if finalMeanForceCoefficients_W has not been populated.
        """
        return tuple(float(-entry[2]) for entry in self._finalMeanForceCoefficients_W)

    @property
    def finalMeanRollingMoments_W_Cg(self) -> tuple[float, ...]:
        """The final cycle averaged rolling moment experienced by each Airplane (in wind
        axes, relative to its own CG).

        Rolling moment acts about the wind axes' +x basis direction, so each entry
        equals the corresponding finalMeanMoments_W_Cg entry's x component.

        :return: The final cycle averaged rolling moments in Newton-meters, one entry
            per Airplane. Empty if finalMeanMoments_W_Cg has not been populated.
        """
        return tuple(float(entry[0]) for entry in self._finalMeanMoments_W_Cg)

    @property
    def finalMeanPitchingMoments_W_Cg(self) -> tuple[float, ...]:
        """The final cycle averaged pitching moment experienced by each Airplane (in
        wind axes, relative to its own CG).

        Pitching moment acts about the wind axes' +y basis direction, so each entry
        equals the corresponding finalMeanMoments_W_Cg entry's y component.

        :return: The final cycle averaged pitching moments in Newton-meters, one entry
            per Airplane. Empty if finalMeanMoments_W_Cg has not been populated.
        """
        return tuple(float(entry[1]) for entry in self._finalMeanMoments_W_Cg)

    @property
    def finalMeanYawingMoments_W_Cg(self) -> tuple[float, ...]:
        """The final cycle averaged yawing moment experienced by each Airplane (in wind
        axes, relative to its own CG).

        Yawing moment acts about the wind axes' +z basis direction, so each entry equals
        the corresponding finalMeanMoments_W_Cg entry's z component.

        :return: The final cycle averaged yawing moments in Newton-meters, one entry per
            Airplane. Empty if finalMeanMoments_W_Cg has not been populated.
        """
        return tuple(float(entry[2]) for entry in self._finalMeanMoments_W_Cg)

    @property
    def finalMeanRollingMomentCoefficients_W_Cg(self) -> tuple[float, ...]:
        """The final cycle averaged rolling moment coefficient experienced by each
        Airplane (in wind axes, relative to its own CG).

        Rolling moment coefficient corresponds to the wind axes' +x basis direction, so
        each entry equals the corresponding finalMeanMomentCoefficients_W_Cg entry's x
        component.

        :return: The final cycle averaged rolling moment coefficients, one entry per
            Airplane. Empty if finalMeanMomentCoefficients_W_Cg has not been populated.
        """
        return tuple(
            float(entry[0]) for entry in self._finalMeanMomentCoefficients_W_Cg
        )

    @property
    def finalMeanPitchingMomentCoefficients_W_Cg(self) -> tuple[float, ...]:
        """The final cycle averaged pitching moment coefficient experienced by each
        Airplane (in wind axes, relative to its own CG).

        Pitching moment coefficient corresponds to the wind axes' +y basis direction, so
        each entry equals the corresponding finalMeanMomentCoefficients_W_Cg entry's y
        component.

        :return: The final cycle averaged pitching moment coefficients, one entry per
            Airplane. Empty if finalMeanMomentCoefficients_W_Cg has not been populated.
        """
        return tuple(
            float(entry[1]) for entry in self._finalMeanMomentCoefficients_W_Cg
        )

    @property
    def finalMeanYawingMomentCoefficients_W_Cg(self) -> tuple[float, ...]:
        """The final cycle averaged yawing moment coefficient experienced by each
        Airplane (in wind axes, relative to its own CG).

        Yawing moment coefficient corresponds to the wind axes' +z basis direction, so
        each entry equals the corresponding finalMeanMomentCoefficients_W_Cg entry's z
        component.

        :return: The final cycle averaged yawing moment coefficients, one entry per
            Airplane. Empty if finalMeanMomentCoefficients_W_Cg has not been populated.
        """
        return tuple(
            float(entry[2]) for entry in self._finalMeanMomentCoefficients_W_Cg
        )

    # --- Other methods ---
    def diagram(
        self,
        *,
        step: int = -1,
        show_airplane_axes_and_points: bool | np.bool = True,
        show_wing_axes_and_points: bool | np.bool = False,
        show_wing_cross_section_axes_and_points: bool | np.bool = False,
        show_airfoil_axes_and_points: bool | np.bool = False,
        show_airfoils: bool | np.bool = False,
        show_mcls: bool | np.bool = False,
        show_collocation_points: bool | np.bool = False,
        label_collocation_points: bool | np.bool = False,
        math_labels: bool | np.bool = False,
        save: bool | np.bool = False,
        path: str | Path = "diagram.webp",
        quality: int | float = 75.0,
    ) -> None:
        """Displays a diagram of one time step's SteadyProblem's Airplanes' Wings'
        Panels, along with their axes and points.

        The diagram is the time step's SteadyProblem's diagram, so it is drawn in the
        first Airplane's geometry axes, relative to the first Airplane's CG, at that
        time step. It shows the Earth axes at the Earth origin and every Wing's Panels.
        The units are in meters.

        Some problems, such as AeroelasticUnsteadyProblems and
        FreeFlightUnsteadyProblems, create each time step's SteadyProblem while they are
        solved, so before then only the first time step can be drawn. If step is
        negative and some time steps' SteadyProblems haven't been created yet, a warning
        is logged, because step then counts back from the last time step created so far
        rather than from the last time step.

        A label can be edited by double-clicking it in the diagram's window. Its raw
        text is then shown in a monospaced font with a caret, which the left and right
        arrow keys move. Enter keeps the new text, Escape restores the old text, and
        entering empty text deletes the label. Text between pairs of dollar signs is
        written as math in Matplotlib's mathtext syntax, and the label is shown in red
        while that math isn't valid.

        :param step: The time step to draw, as an index into this problem's
            SteadyProblems. Negative values count back from the last one, so the default
            of -1 draws the last time step whose SteadyProblem has been created. It must
            be an int in the range from negative the number of SteadyProblems created so
            far, inclusive, to that number, exclusive.
        :param show_airplane_axes_and_points: Determines whether to draw each Airplane's
            geometry axes at its CG. Can be a bool or a numpy bool and will be converted
            internally to a bool. The default is True.
        :param show_wing_axes_and_points: Determines whether to draw each Wing's axes at
            its leading edge root point. Can be a bool or a numpy bool and will be
            converted internally to a bool. The default is False.
        :param show_wing_cross_section_axes_and_points: Determines whether to draw each
            WingCrossSection's axes at its leading point. Can be a bool or a numpy bool
            and will be converted internally to a bool. The default is False.
        :param show_airfoil_axes_and_points: Determines whether to draw each
            WingCrossSection's Airfoil's axes at its leading point. Can be a bool or a
            numpy bool and will be converted internally to a bool. The default is False.
        :param show_airfoils: Determines whether to draw each WingCrossSection's
            Airfoil's outline and mean camber line. Can be a bool or a numpy bool and
            will be converted internally to a bool. The default is False.
        :param show_mcls: Determines whether to draw each Airfoil's mean camber line. It
            has no effect if show_airfoils is False. Can be a bool or a numpy bool and
            will be converted internally to a bool. The default is False.
        :param show_collocation_points: Determines whether to draw the Wings' Panels'
            collocation points. The labels number each Panel by its chordwise row and
            spanwise column, starting at one, followed by its Wing's and its Airplane's
            numbers (such as "Cppr3c2Wn1P2"). Can be a bool or a numpy bool and will be
            converted internally to a bool. The default is False.
        :param label_collocation_points: Determines whether to label the collocation
            points. If False, they are still marked. It has no effect if
            show_collocation_points is False. Can be a bool or a numpy bool and will be
            converted internally to a bool. The default is False.
        :param math_labels: Determines whether to write the axes and point labels as
            math, set in the STIX font. Each basis direction arrow is then labeled with
            a unit vector whose superscript lists its axes' abbreviations, and each
            point with its name in capitals, whose subscript lists what it belongs to,
            if anything. If False, each label is the plain ID, set in a monospaced font.
            Can be a bool or a numpy bool and will be converted internally to a bool.
            The default is False.
        :param save: Determines whether to save the diagram as a WebP with a white
            background once its window is closed, which keeps the view's orientation and
            any labels dragged by hand. Can be a bool or a numpy bool and will be
            converted internally to a bool. The default is False.
        :param path: The file path to save the diagram to. It can be a str or a Path,
            must end with ".webp", and its directory must already exist. It has no
            effect if save is False. The default is "diagram.webp".
        :param quality: The quality of the saved WebP, where 0.0 is the smallest file
            with the most compression artifacts and 100.0 is the largest file with the
            fewest. It can be an int or a float and will be converted internally to a
            float. It has no effect if save is False. The default is 75.0.
        :return: None
        """
        steady_problems = self.steady_problems
        num_created_steps = len(steady_problems)
        step = _parameter_validation.int_in_range_return_int(
            step,
            "step",
            min_val=-num_created_steps,
            min_inclusive=True,
            max_val=num_created_steps,
            max_inclusive=False,
        )

        if step < 0 and num_created_steps < self._num_steps:
            logger.warning(
                _logging.indent()
                + "step=%d is time step %d, since the problem hasn't been solved",
                step,
                num_created_steps + step,
            )

        steady_problems[step].diagram(
            show_airplane_axes_and_points=show_airplane_axes_and_points,
            show_wing_axes_and_points=show_wing_axes_and_points,
            show_wing_cross_section_axes_and_points=(
                show_wing_cross_section_axes_and_points
            ),
            show_airfoil_axes_and_points=show_airfoil_axes_and_points,
            show_airfoils=show_airfoils,
            show_mcls=show_mcls,
            show_collocation_points=show_collocation_points,
            label_collocation_points=label_collocation_points,
            math_labels=math_labels,
            save=save,
            path=path,
            quality=quality,
        )
