"""Contains the FreeFlightOperatingPointMovement class."""

from __future__ import annotations

from .. import _core, _deprecation
from .. import _operating_point as operating_point_mod


class FreeFlightOperatingPointMovement(_core.CoreOperatingPointMovement):
    """A class used to contain an OperatingPoint's movements in a free flight
    simulation.

    In free flight, OperatingPoints are not prescribed via oscillation parameters. They
    are dynamically determined by the solver as it integrates rigid body dynamics at
    each time step. FreeFlightOperatingPointMovement holds only the initial
    OperatingPoint. The OperatingPoints that dynamics integration produces are held by
    the FreeFlightUnsteadyProblem, in its operating_points property.
    """

    __slots__ = ()

    @_deprecation.keyword_only()
    def __init__(
        self,
        base_operating_point: operating_point_mod.OperatingPoint,
    ) -> None:
        """The initialization method.

        :param base_operating_point: The initial OperatingPoint representing the
            operating conditions at the start of the simulation.
        :return: None
        """
        super().__init__(base_operating_point=base_operating_point)
