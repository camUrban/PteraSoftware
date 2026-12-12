"""This module contains classes to test Movements and related functions."""

import unittest
from typing import Any
from unittest.mock import patch

import numpy as np

import pterasoftware as ps
from pterasoftware import _core
from pterasoftware._movements.movement import (
    MAX_NON_STATIC_SEARCH_EXTENSIONS,
    analytically_optimize_delta_time,
    compute_wake_area_mismatch,
    evaluate_cached_wake_area_mismatch,
    mean_trailing_edge_panel_chord,
    optimize_delta_time_non_static,
)
from tests.unit.fixtures import (
    airplane_movement_fixtures,
    geometry_fixtures,
    movement_fixtures,
    operating_point_fixtures,
    wing_movement_fixtures,
)


class TestMovement(unittest.TestCase):
    """This is a class with functions to test Movements."""

    static_movement: ps.Movement
    basic_movement: ps.Movement
    static_movement_with_explicit_num_steps: ps.Movement
    non_static_movement_with_explicit_num_steps: ps.Movement
    movement_with_custom_delta_time: ps.Movement
    movement_with_multiple_airplanes: ps.Movement

    @classmethod
    def setUpClass(cls) -> None:
        """Set up test fixtures once for all Movement tests."""
        cls.static_movement = movement_fixtures.make_static_movement_fixture()
        cls.basic_movement = movement_fixtures.make_basic_movement_fixture()
        cls.static_movement_with_explicit_num_steps = (
            movement_fixtures.make_static_movement_with_explicit_num_steps_fixture()
        )
        cls.non_static_movement_with_explicit_num_steps = (
            movement_fixtures.make_non_static_movement_with_explicit_num_steps_fixture()
        )
        cls.movement_with_custom_delta_time = (
            movement_fixtures.make_movement_with_custom_delta_time_fixture()
        )
        cls.movement_with_multiple_airplanes = (
            movement_fixtures.make_movement_with_multiple_airplanes_fixture()
        )

    def test_airplane_movements_validation_not_list(self) -> None:
        """Test that airplane_movements must be a list."""
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        bad_airplane_movements: Any = "not a list"
        with self.assertRaises(TypeError):
            ps.Movement(
                airplane_movements=bad_airplane_movements,
                operating_point_movement=operating_point_movement,
                num_chords=10,
            )

    def test_airplane_movements_validation_empty_list(self) -> None:
        """Test that airplane_movements must have at least one element."""
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        with self.assertRaises(ValueError):
            ps.Movement(
                airplane_movements=[],
                operating_point_movement=operating_point_movement,
                num_chords=10,
            )

    def test_airplane_movements_validation_invalid_element_type(self) -> None:
        """Test that all elements in airplane_movements must be AirplaneMovements."""
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        bad_airplane_movements: Any = ["not an airplane movement"]
        with self.assertRaises(TypeError):
            ps.Movement(
                airplane_movements=bad_airplane_movements,
                operating_point_movement=operating_point_movement,
                num_chords=10,
            )

    def test_operating_point_movement_validation(self) -> None:
        """Test that operating_point_movement must be an OperatingPointMovement."""
        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]

        bad_operating_point_movement: Any = "not an operating point movement"
        with self.assertRaises(TypeError):
            ps.Movement(
                airplane_movements=airplane_movements,
                operating_point_movement=bad_operating_point_movement,
                num_chords=10,
            )

    def test_delta_time_validation_positive(self) -> None:
        """Test that delta_time must be positive if provided."""
        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Test with positive delta_time works. Use num_steps = 1 to speed up the test.
        # We only need to verify delta_time is accepted, not generate many Airplanes.
        movement = ps.Movement(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            delta_time=0.01,
            num_steps=1,
        )
        self.assertEqual(movement.delta_time, 0.01)

    def test_delta_time_validation_zero(self) -> None:
        """Test that delta_time cannot be zero."""
        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        with self.assertRaises((ValueError, TypeError)):
            ps.Movement(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                delta_time=0.0,
                num_chords=10,
            )

    def test_delta_time_validation_negative(self) -> None:
        """Test that delta_time cannot be negative."""
        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        with self.assertRaises((ValueError, TypeError)):
            ps.Movement(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                delta_time=-0.01,
                num_chords=10,
            )

    def test_static_movement_requires_num_chords(self) -> None:
        """Test that static Movement with num_steps=None requires num_chords."""
        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Should raise error when num_steps is None and num_chords is None.
        with self.assertRaises(ValueError):
            ps.Movement(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                num_chords=None,
            )

    def test_static_movement_cannot_have_num_cycles(self) -> None:
        """Test that static Movement with num_steps=None cannot have num_cycles."""
        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Should raise error when num_steps is None and num_cycles is not None.
        with self.assertRaises(ValueError):
            ps.Movement(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                num_cycles=3,
            )

    def test_non_static_movement_requires_num_cycles(self) -> None:
        """Test that non static Movement with num_steps=None requires num_cycles."""
        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Should raise error when num_steps is None and num_cycles is None.
        with self.assertRaises(ValueError):
            ps.Movement(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                num_cycles=None,
            )

    def test_non_static_movement_cannot_have_num_chords(self) -> None:
        """Test that non static Movement with num_steps=None cannot have num_chords."""
        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Should raise error when num_steps is None and num_chords is not None.
        with self.assertRaises(ValueError):
            ps.Movement(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                num_cycles=3,
                num_chords=10,
            )

    def test_num_steps_overrides_num_cycles_and_num_chords(self) -> None:
        """Test that when num_steps is set, num_cycles and num_chords must be None."""
        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Should raise error when num_steps is set and num_cycles is not None.
        with self.assertRaises(ValueError):
            ps.Movement(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                num_steps=100,
                num_cycles=3,
            )

        # Should raise error when num_steps is set and num_chords is not None.
        with self.assertRaises(ValueError):
            ps.Movement(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                num_steps=100,
                num_chords=10,
            )

    def test_num_cycles_validation(self) -> None:
        """Test num_cycles parameter validation."""
        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Test with valid positive integer. Use num_cycles = 1 to speed up the test. The
        # validation logic doesn't depend on the specific value.
        movement = ps.Movement(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            num_cycles=1,
        )
        self.assertEqual(movement.num_cycles, 1)

        # Test with invalid values.
        invalid_values: list[Any] = [0, -5, 2.5, "three"]
        for invalid_value in invalid_values:
            with self.subTest(invalid_value=invalid_value):
                with self.assertRaises((ValueError, TypeError)):
                    ps.Movement(
                        airplane_movements=airplane_movements,
                        operating_point_movement=operating_point_movement,
                        num_cycles=invalid_value,
                    )

    def test_num_chords_validation(self) -> None:
        """Test num_chords parameter validation."""
        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Test with valid positive integer. Use num_chords = 1 to speed up the test. The
        # validation logic doesn't depend on the specific value.
        movement = ps.Movement(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            num_chords=1,
        )
        self.assertEqual(movement.num_chords, 1)

        # Test with invalid values.
        invalid_values: list[Any] = [0, -5, 2.5, "ten"]
        for invalid_value in invalid_values:
            with self.subTest(invalid_value=invalid_value):
                with self.assertRaises((ValueError, TypeError)):
                    ps.Movement(
                        airplane_movements=airplane_movements,
                        operating_point_movement=operating_point_movement,
                        num_chords=invalid_value,
                    )

    def test_num_steps_validation(self) -> None:
        """Test num_steps parameter validation."""
        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Test with valid positive integer. Use num_steps = 1 to speed up the test. The
        # validation logic doesn't depend on the specific value.
        movement = ps.Movement(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            num_steps=1,
        )
        self.assertEqual(movement.num_steps, 1)

        # Test with invalid values.
        invalid_values: list[Any] = [0, -5, 2.5, "hundred"]
        for invalid_value in invalid_values:
            with self.subTest(invalid_value=invalid_value):
                with self.assertRaises((ValueError, TypeError)):
                    ps.Movement(
                        airplane_movements=airplane_movements,
                        operating_point_movement=operating_point_movement,
                        num_steps=invalid_value,
                    )

    def test_delta_time_automatic_calculation(self) -> None:
        """Test that delta_time is automatically calculated when not provided."""
        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Use num_cycles=1 to speed up the test while still testing auto-calculation.
        # The auto-calculation logic doesn't depend on the specific value of num_cycles.
        movement = ps.Movement(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            num_cycles=1,
        )

        # Check that delta_time was calculated and is positive.
        self.assertIsInstance(movement.delta_time, float)
        self.assertGreater(movement.delta_time, 0.0)

    def test_delta_time_automatic_calculation_at_zero_speed(self) -> None:
        """Test that delta_time is automatically calculated from the motion alone when
        the base OperatingPoint's vCg__E is 0.0."""
        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_zero_speed_operating_point_fixture()
        )

        movement = ps.Movement(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            num_cycles=1,
        )

        # Check that delta_time was calculated and is positive.
        self.assertIsInstance(movement.delta_time, float)
        self.assertGreater(movement.delta_time, 0.0)

    def test_static_movement_at_zero_speed_raises_error(self) -> None:
        """Test that a static Movement raises a ValueError when its base
        OperatingPoint's vCg__E is 0.0."""
        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_zero_speed_operating_point_fixture()
        )

        with self.assertRaises(ValueError):
            ps.Movement(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                num_chords=10,
            )

        # An explicit delta_time and num_steps don't make it valid.
        with self.assertRaises(ValueError):
            ps.Movement(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                delta_time=0.01,
                num_steps=1,
            )

    def test_num_steps_automatic_calculation_for_static(self) -> None:
        """Test that num_steps is automatically calculated for static Movement."""
        movement = self.static_movement

        # Check that num_steps was calculated and is positive.
        self.assertIsInstance(movement.num_steps, int)
        self.assertGreater(movement.num_steps, 0)

        # Check that it's based on num_chords.
        self.assertIsNotNone(movement.num_chords)

    def test_num_steps_automatic_calculation_for_non_static(self) -> None:
        """Test that num_steps is automatically calculated for non static Movement."""
        movement = self.basic_movement

        # Check that num_steps was calculated and is positive.
        self.assertIsInstance(movement.num_steps, int)
        self.assertGreater(movement.num_steps, 0)

        # Check that it's based on num_cycles.
        self.assertIsNotNone(movement.num_cycles)

    def test_explicit_num_steps_for_static(self) -> None:
        """Test that explicit num_steps works for static Movement."""
        movement = self.static_movement_with_explicit_num_steps
        self.assertEqual(movement.num_steps, 5)
        self.assertIsNone(movement.num_cycles)
        self.assertIsNone(movement.num_chords)

    def test_explicit_num_steps_for_non_static(self) -> None:
        """Test that explicit num_steps works for non static Movement."""
        movement = self.non_static_movement_with_explicit_num_steps
        self.assertEqual(movement.num_steps, 10)
        self.assertIsNone(movement.num_cycles)
        self.assertIsNone(movement.num_chords)

    def test_custom_delta_time(self) -> None:
        """Test that custom delta_time is used correctly."""
        movement = self.movement_with_custom_delta_time
        self.assertEqual(movement.delta_time, 0.05)

    def test_multiple_airplanes(self) -> None:
        """Test Movement with multiple AirplaneMovements."""
        movement = self.movement_with_multiple_airplanes

        # Check that we have multiple airplane_movements.
        self.assertEqual(len(movement.airplane_movements), 2)

        # Check that airplanes list has correct structure.
        self.assertEqual(len(movement._airplanes), 2)
        for airplane_list in movement._airplanes:
            self.assertEqual(len(airplane_list), movement.num_steps)

    def test_delta_time_averaging_with_multiple_airplanes(self) -> None:
        """Test that delta_time is averaged across multiple Airplanes when auto-
        calculated."""
        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture(),
            airplane_movement_fixtures.make_static_airplane_movement_fixture(),
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Use num_chords=1 to speed up the test while still testing auto-calculation.
        # The averaging logic doesn't depend on the specific value of num_chords.
        movement = ps.Movement(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            num_chords=1,
        )

        # Check that delta_time was calculated.
        self.assertIsInstance(movement.delta_time, float)
        self.assertGreater(movement.delta_time, 0.0)

    def test_num_steps_calculation_uses_ceil_for_static(self) -> None:
        """Test that num_steps calculation uses math.ceil for static Movement."""
        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        movement = ps.Movement(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            delta_time=0.1,
            num_chords=5,
        )

        # The wake needs to span num_chords * c_ref / (delta_time * vCg__E) intervals,
        # which is 5 * 1.48 / (0.1 * 10.0) ~ 7.4. That rounds up to 8 intervals, and
        # spanning 8 intervals takes 9 time steps.
        self.assertIsInstance(movement.num_steps, int)
        self.assertEqual(movement.num_steps, 9)

    def test_num_steps_calculation_uses_ceil_for_non_static(self) -> None:
        """Test that num_steps calculation uses math.ceil for non static Movement."""
        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        movement = ps.Movement(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            delta_time=0.1,
            num_cycles=3,
        )

        # The simulation needs to span num_cycles * lcm_period / delta_time intervals,
        # which is 3 * 2.0 / 0.1 = 60. Spanning 60 intervals takes 61 time steps.
        self.assertIsInstance(movement.num_steps, int)
        self.assertEqual(movement.num_steps, 61)

    def test_chord_conversions_absorb_float_rounding(self) -> None:
        """Test that the num_chords and max_wake_chords conversions aren't shifted by
        float rounding for static Movement."""
        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Pick the delta_time for which one reference chord length spans 19 intervals.
        # In floats, the ratio then lands just above 19.
        c_ref = airplane_movements[0].base_airplane.c_ref
        assert c_ref is not None
        vCg__E = operating_point_movement.base_operating_point.vCg__E
        delta_time = c_ref / (vCg__E * 19)
        self.assertGreater(c_ref / (delta_time * vCg__E), 19)

        movement = ps.Movement(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            delta_time=delta_time,
            num_chords=1,
            max_wake_chords=1,
        )

        # Spanning 19 intervals takes 20 time steps and 19 wake rows.
        self.assertEqual(movement.num_steps, 20)
        self.assertEqual(movement.max_wake_rows, 19)

    def test_cycle_conversions_absorb_float_rounding(self) -> None:
        """Test that the num_cycles and max_wake_cycles conversions aren't shifted by
        float rounding for non static Movement."""
        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Pick the delta_time that divides the 2.0 s LCM period into 49 intervals. In
        # floats, the ratio then lands just above 49.
        delta_time = 2.0 / 49
        self.assertGreater(2.0 / delta_time, 49)

        movement = ps.Movement(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            delta_time=delta_time,
            num_cycles=1,
            max_wake_cycles=1,
        )

        # Spanning 49 intervals takes 50 time steps and 49 wake rows.
        self.assertEqual(movement.num_steps, 50)
        self.assertEqual(movement.max_wake_rows, 49)

    def test_type_4_to_5_transition_raises_error(self) -> None:
        """Test that a Wing transitioning from type 4 to type 5 symmetry raises an
        error."""
        # Create a type 4 Wing (symmetric=True, coincident symmetry plane).
        base_wing = geometry_fixtures.make_type_4_wing_fixture()

        # Create an Airplane with the base Wing first, so it processes symmetry.
        base_airplane = ps.Airplane(
            wings=[base_wing],
            name="Test Airplane",
            Cg_GP1_CgP1=(0.0, 0.0, 0.0),
        )

        # Now reference the Wing from the Airplane (after symmetry processing).
        processed_wing = base_airplane.wings[0]

        # Create WingCrossSectionMovements using the actual WingCrossSections.
        wing_cross_section_movements = [
            ps.WingCrossSectionMovement(
                base_wing_cross_section=wing_cross_section,
                ampLp_Wcsp_Lpp=(0.0, 0.0, 0.0),
                periodLp_Wcsp_Lpp=(0.0, 0.0, 0.0),
                spacingLp_Wcsp_Lpp=("sine", "sine", "sine"),
                phaseLp_Wcsp_Lpp=(0.0, 0.0, 0.0),
                ampAngles_Wcsp_to_Wcs_ixyz=(0.0, 0.0, 0.0),
                periodAngles_Wcsp_to_Wcs_ixyz=(0.0, 0.0, 0.0),
                spacingAngles_Wcsp_to_Wcs_ixyz=("sine", "sine", "sine"),
                phaseAngles_Wcsp_to_Wcs_ixyz=(0.0, 0.0, 0.0),
            )
            for wing_cross_section in processed_wing.wing_cross_sections
        ]

        # Create a WingMovement with rotation that will cause the symmetry plane to
        # become non-coincident (type 4->5 transition).
        wing_movement = ps.WingMovement(
            base_wing=processed_wing,
            wing_cross_section_movements=wing_cross_section_movements,
            ampAngles_Gs_to_Wn_ixyz=(15.0, 0.0, 0.0),
            periodAngles_Gs_to_Wn_ixyz=(1.0, 0.0, 0.0),
        )

        # Create an AirplaneMovement.
        airplane_movement = ps.AirplaneMovement(
            base_airplane=base_airplane,
            wing_movements=[wing_movement],
        )

        # Create an OperatingPointMovement.
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Attempting to create a Movement should raise a ValueError.
        with self.assertRaises(ValueError) as context:
            ps.Movement(
                airplane_movements=[airplane_movement],
                operating_point_movement=operating_point_movement,
                num_cycles=1,
            )

        # Verify the error message mentions symmetry.
        self.assertIn("symmetry", str(context.exception).lower())

    def test_type_3_to_2_transition_raises_error(self) -> None:
        """Test that a Wing transitioning from type 3 to type 2 symmetry raises an
        error."""
        # Create a type 3 Wing (mirror_only=True, non-coincident symmetry plane).
        base_wing = geometry_fixtures.make_type_3_wing_fixture()

        # Create an Airplane with the base Wing first, so it processes symmetry.
        base_airplane = ps.Airplane(
            wings=[base_wing],
            name="Test Airplane",
            Cg_GP1_CgP1=(0.0, 0.0, 0.0),
        )

        # Now reference the Wing from the Airplane (after symmetry processing).
        processed_wing = base_airplane.wings[0]

        # Create WingCrossSectionMovements using the actual WingCrossSections.
        wing_cross_section_movements = [
            ps.WingCrossSectionMovement(
                base_wing_cross_section=wing_cross_section,
                ampLp_Wcsp_Lpp=(0.0, 0.0, 0.0),
                periodLp_Wcsp_Lpp=(0.0, 0.0, 0.0),
                spacingLp_Wcsp_Lpp=("sine", "sine", "sine"),
                phaseLp_Wcsp_Lpp=(0.0, 0.0, 0.0),
                ampAngles_Wcsp_to_Wcs_ixyz=(0.0, 0.0, 0.0),
                periodAngles_Wcsp_to_Wcs_ixyz=(0.0, 0.0, 0.0),
                spacingAngles_Wcsp_to_Wcs_ixyz=("sine", "sine", "sine"),
                phaseAngles_Wcsp_to_Wcs_ixyz=(0.0, 0.0, 0.0),
            )
            for wing_cross_section in processed_wing.wing_cross_sections
        ]

        # Create a WingMovement with rotation that will cause the symmetry plane to
        # become coincident (type 3->2 transition).
        wing_movement = ps.WingMovement(
            base_wing=processed_wing,
            wing_cross_section_movements=wing_cross_section_movements,
            ampLer_Gs_Cgs=(0.0, 0.5, 0.0),
            periodLer_Gs_Cgs=(0.0, 1.0, 0.0),
        )

        # Create an AirplaneMovement.
        airplane_movement = ps.AirplaneMovement(
            base_airplane=base_airplane,
            wing_movements=[wing_movement],
        )

        # Create an OperatingPointMovement.
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Attempting to create a Movement should raise a ValueError.
        with self.assertRaises(ValueError) as context:
            ps.Movement(
                airplane_movements=[airplane_movement],
                operating_point_movement=operating_point_movement,
                delta_time=0.25,
                num_steps=5,
            )

        # Verify the error message mentions symmetry.
        self.assertIn("symmetry", str(context.exception).lower())

    def test_type_2_to_3_transition_raises_error(self) -> None:
        """Test that a Wing transitioning from type 2 to type 3 symmetry raises an
        error."""
        # Create a type 2 Wing (mirror_only=True, coincident symmetry plane).
        base_wing = geometry_fixtures.make_type_2_wing_fixture()

        # Create an Airplane with the base Wing first, so it processes symmetry.
        base_airplane = ps.Airplane(
            wings=[base_wing],
            name="Test Airplane",
            Cg_GP1_CgP1=(0.0, 0.0, 0.0),
        )

        # Now reference the Wing from the Airplane (after symmetry processing).
        processed_wing = base_airplane.wings[0]

        # Create WingCrossSectionMovements using the actual WingCrossSections.
        wing_cross_section_movements = [
            ps.WingCrossSectionMovement(
                base_wing_cross_section=wing_cross_section,
                ampLp_Wcsp_Lpp=(0.0, 0.0, 0.0),
                periodLp_Wcsp_Lpp=(0.0, 0.0, 0.0),
                spacingLp_Wcsp_Lpp=("sine", "sine", "sine"),
                phaseLp_Wcsp_Lpp=(0.0, 0.0, 0.0),
                ampAngles_Wcsp_to_Wcs_ixyz=(0.0, 0.0, 0.0),
                periodAngles_Wcsp_to_Wcs_ixyz=(0.0, 0.0, 0.0),
                spacingAngles_Wcsp_to_Wcs_ixyz=("sine", "sine", "sine"),
                phaseAngles_Wcsp_to_Wcs_ixyz=(0.0, 0.0, 0.0),
            )
            for wing_cross_section in processed_wing.wing_cross_sections
        ]

        # Create a WingMovement with rotation that will cause the symmetry plane to
        # become non-coincident (type 2->3 transition).
        wing_movement = ps.WingMovement(
            base_wing=processed_wing,
            wing_cross_section_movements=wing_cross_section_movements,
            ampAngles_Gs_to_Wn_ixyz=(10.0, 0.0, 0.0),
            periodAngles_Gs_to_Wn_ixyz=(1.0, 0.0, 0.0),
        )

        # Create an AirplaneMovement.
        airplane_movement = ps.AirplaneMovement(
            base_airplane=base_airplane,
            wing_movements=[wing_movement],
        )

        # Create an OperatingPointMovement.
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Attempting to create a Movement should raise a ValueError.
        with self.assertRaises(ValueError) as context:
            ps.Movement(
                airplane_movements=[airplane_movement],
                operating_point_movement=operating_point_movement,
                num_cycles=1,
            )

        # Verify the error message mentions symmetry.
        self.assertIn("symmetry", str(context.exception).lower())

    def test_static_movement_with_symmetric_wing_succeeds(self) -> None:
        """Test that a Movement with a symmetric Wing but no motion succeeds."""
        # Create a type 4 Wing.
        base_wing = geometry_fixtures.make_type_4_wing_fixture()

        # Create an Airplane with the base Wing first, so it processes symmetry.
        base_airplane = ps.Airplane(
            wings=[base_wing],
            name="Test Airplane",
            Cg_GP1_CgP1=(0.0, 0.0, 0.0),
        )

        # Now reference the Wing from the Airplane (after symmetry processing).
        processed_wing = base_airplane.wings[0]

        # Create static WingCrossSectionMovements using the actual WingCrossSections.
        wing_cross_section_movements = [
            ps.WingCrossSectionMovement(
                base_wing_cross_section=wing_cross_section,
                ampLp_Wcsp_Lpp=(0.0, 0.0, 0.0),
                periodLp_Wcsp_Lpp=(0.0, 0.0, 0.0),
                spacingLp_Wcsp_Lpp=("sine", "sine", "sine"),
                phaseLp_Wcsp_Lpp=(0.0, 0.0, 0.0),
                ampAngles_Wcsp_to_Wcs_ixyz=(0.0, 0.0, 0.0),
                periodAngles_Wcsp_to_Wcs_ixyz=(0.0, 0.0, 0.0),
                spacingAngles_Wcsp_to_Wcs_ixyz=("sine", "sine", "sine"),
                phaseAngles_Wcsp_to_Wcs_ixyz=(0.0, 0.0, 0.0),
            )
            for wing_cross_section in processed_wing.wing_cross_sections
        ]

        # Create a static WingMovement (no rotation or translation).
        wing_movement = ps.WingMovement(
            base_wing=processed_wing,
            wing_cross_section_movements=wing_cross_section_movements,
        )

        # Create a static AirplaneMovement.
        airplane_movement = ps.AirplaneMovement(
            base_airplane=base_airplane,
            wing_movements=[wing_movement],
        )

        # Create an OperatingPointMovement.
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Creating a Movement should succeed without raising an error.
        movement = ps.Movement(
            airplane_movements=[airplane_movement],
            operating_point_movement=operating_point_movement,
            num_chords=3,
        )

        # Verify the Movement was created successfully.
        self.assertIsInstance(movement, ps.Movement)

    def test_delta_time_invalid_string_raises_error(self) -> None:
        """Test that delta_time with invalid string raises ValueError."""
        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        invalid_strings = [
            "invalid",
            "auto",
            "OPTIMIZE",
            "Optimize",
            "",
            "analytically_optimize",
        ]
        for invalid_string in invalid_strings:
            with self.subTest(invalid_string=invalid_string):
                with self.assertRaises(ValueError):
                    ps.Movement(
                        airplane_movements=airplane_movements,
                        operating_point_movement=operating_point_movement,
                        delta_time=invalid_string,
                        num_cycles=1,
                    )

    def test_delta_time_optimize_for_static_movement(self) -> None:
        """Test that delta_time="optimize" works for static Movement."""
        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        movement = ps.Movement(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            delta_time="optimize",
            num_chords=3,
        )

        # Verify the Movement was created and delta_time is a positive float.
        self.assertIsInstance(movement, ps.Movement)
        self.assertIsInstance(movement.delta_time, float)
        self.assertGreater(movement.delta_time, 0.0)
        self.assertTrue(movement._static)

    def test_delta_time_optimize_at_zero_speed(self) -> None:
        """Test that delta_time="optimize" works when the base OperatingPoint's vCg__E
        is 0.0."""
        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_zero_speed_operating_point_fixture()
        )

        movement = ps.Movement(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            delta_time="optimize",
            num_cycles=1,
        )

        # Verify the Movement was created and delta_time is a positive float.
        self.assertIsInstance(movement, ps.Movement)
        self.assertIsInstance(movement.delta_time, float)
        self.assertGreater(movement.delta_time, 0.0)

    def test_delta_time_optimize_calls_both_optimizers(self) -> None:
        """Test that delta_time="optimize" calls both analytical and iterative
        optimizers, using analytical result as initial guess for iterative.

        This test uses mocking to avoid running the expensive optimizations. The actual
        optimization behavior is tested in TestOptimizeDeltaTime and
        TestAnalyticallyOptimizeDeltaTime.
        """
        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Mock both optimization functions.
        fake_analytical_delta_time = 0.0111111111
        fake_iterative_delta_time = 0.0123456789

        with (
            patch(
                "pterasoftware._movements.movement.analytically_optimize_delta_time"
            ) as mock_analytical,
            patch(
                "pterasoftware._movements.movement.optimize_delta_time"
            ) as mock_iterative,
        ):
            mock_analytical.return_value = fake_analytical_delta_time
            mock_iterative.return_value = fake_iterative_delta_time

            # Use num_steps=1 to speed up the test. The optimizers are mocked, so the
            # only time spent is generating airplanes after getting the delta_time.
            movement = ps.Movement(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                delta_time="optimize",
                num_steps=1,
            )

            # Verify the analytical optimizer was called exactly once.
            mock_analytical.assert_called_once()

            # Verify the iterative optimizer was called exactly once with the analytical
            # result as initial_delta_time.
            mock_iterative.assert_called_once()
            call_kwargs = mock_iterative.call_args[1]
            self.assertEqual(
                call_kwargs["initial_delta_time"], fake_analytical_delta_time
            )

            # Verify the Movement used the iterative optimizer's return value.
            self.assertEqual(movement.delta_time, fake_iterative_delta_time)

    def test_min_period_for_static_movement(self) -> None:
        """Test that min_period returns 0.0 for static Movement."""
        movement = self.static_movement
        self.assertEqual(movement._min_period, 0.0)

    def test_min_period_for_single_period_movement(self) -> None:
        """Test that min_period returns correct value when all periods are the same."""
        movement = self.basic_movement
        # The basic_movement has period of 2.0 for all motion.
        self.assertEqual(movement._min_period, 2.0)

    def test_min_period_with_multiple_periods(self) -> None:
        """Test that min_period returns the smallest non zero period."""
        # Reuse the multi airplane fixture which has periods 2.0 and 0.0. The min non
        # zero period should be 2.0.
        movement = self.movement_with_multiple_airplanes
        self.assertEqual(movement._min_period, 2.0)

    def test_min_period_with_different_periods(self) -> None:
        """Test that min_period returns the smallest period across Wings with different
        periods."""
        # Create an Airplane with two Wings having periods 3.0 and 4.0.
        base_wing_1 = geometry_fixtures.make_simple_tapered_wing_fixture()
        base_wing_2 = geometry_fixtures.make_simple_tapered_wing_fixture()

        base_airplane = ps.Airplane(
            wings=[base_wing_1, base_wing_2],
            name="Test Airplane",
            Cg_GP1_CgP1=(0.0, 0.0, 0.0),
        )

        wing_cross_section_movements_wing_1 = [
            ps.WingCrossSectionMovement(
                base_wing_cross_section=base_wing_1.wing_cross_sections[0],
                periodLp_Wcsp_Lpp=(0.0, 0.0, 0.0),
                ampLp_Wcsp_Lpp=(0.0, 0.0, 0.0),
            ),
            ps.WingCrossSectionMovement(
                base_wing_cross_section=base_wing_1.wing_cross_sections[1],
                periodLp_Wcsp_Lpp=(3.0, 0.0, 0.0),
                ampLp_Wcsp_Lpp=(0.1, 0.0, 0.0),
            ),
        ]

        wing_movement_1 = ps.WingMovement(
            base_wing=base_wing_1,
            wing_cross_section_movements=wing_cross_section_movements_wing_1,
        )

        wing_cross_section_movements_wing_2 = [
            ps.WingCrossSectionMovement(
                base_wing_cross_section=base_wing_2.wing_cross_sections[0],
                periodLp_Wcsp_Lpp=(0.0, 0.0, 0.0),
                ampLp_Wcsp_Lpp=(0.0, 0.0, 0.0),
            ),
            ps.WingCrossSectionMovement(
                base_wing_cross_section=base_wing_2.wing_cross_sections[1],
                periodLp_Wcsp_Lpp=(4.0, 0.0, 0.0),
                ampLp_Wcsp_Lpp=(0.1, 0.0, 0.0),
            ),
        ]

        wing_movement_2 = ps.WingMovement(
            base_wing=base_wing_2,
            wing_cross_section_movements=wing_cross_section_movements_wing_2,
        )

        airplane_movement = ps.AirplaneMovement(
            base_airplane=base_airplane,
            wing_movements=[wing_movement_1, wing_movement_2],
        )

        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        movement = ps.Movement(
            airplane_movements=[airplane_movement],
            operating_point_movement=operating_point_movement,
            delta_time=0.1,
            num_steps=1,
        )

        # The min non zero period should be 3.0 (the smaller of 3.0 and 4.0).
        self.assertEqual(movement._min_period, 3.0)

    def test_delta_time_none_calls_analytical_optimizer(self) -> None:
        """Test that delta_time=None (default) calls the analytical optimizer.

        This test uses mocking to avoid running the actual optimization. The actual
        optimization behavior is tested in TestAnalyticallyOptimizeDeltaTime.
        """
        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Mock analytically_optimize_delta_time to return a known value instantly. The
        # value is below this fixture's clamp threshold (an LCM period of 2.0 seconds
        # divided by the minimum of 30 time intervals per LCM period), so it passes
        # through the clamp unchanged.
        fake_optimized_delta_time = 0.0123456789

        with patch(
            "pterasoftware._movements.movement.analytically_optimize_delta_time"
        ) as mock_optimize:
            mock_optimize.return_value = fake_optimized_delta_time

            # Use num_steps=1 to speed up the test. The optimizer is mocked, so the only
            # time spent is generating Airplanes after getting the delta_time.
            movement = ps.Movement(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                delta_time=None,
                num_steps=1,
            )

            # Verify the optimizer was called exactly once.
            mock_optimize.assert_called_once()

            # Verify the Movement used the optimizer's return value.
            self.assertEqual(movement.delta_time, fake_optimized_delta_time)

    def test_delta_time_estimate_clamped_for_non_static_movement(self) -> None:
        """Test that a non static Movement clamps the default delta_time estimate to
        provide at least 30 time intervals per LCM period.

        This test uses mocking to make the analytical optimizer return a value far above
        the clamp threshold instantly.
        """
        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Mock analytically_optimize_delta_time to return a value far above the clamp
        # threshold (an LCM period of 2.0 seconds divided by the minimum of 30 time
        # intervals per LCM period).
        fake_optimized_delta_time = 10.0

        with patch(
            "pterasoftware._movements.movement.analytically_optimize_delta_time"
        ) as mock_optimize:
            mock_optimize.return_value = fake_optimized_delta_time

            # Use num_steps=1 to speed up the test. The optimizer is mocked, so the only
            # time spent is generating Airplanes after getting the delta_time.
            movement = ps.Movement(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                delta_time=None,
                num_steps=1,
            )

            # Verify the Movement clamped the optimizer's return value to the LCM period
            # divided by the minimum number of time intervals per LCM period.
            self.assertEqual(movement.delta_time, movement._lcm_period / 30)

    def test_delta_time_estimate_not_clamped_for_static_movement(self) -> None:
        """Test that a static Movement does not clamp the default delta_time estimate.

        A static Movement has no LCM period to resolve, so the estimate passes through
        unchanged no matter how large it is. This test uses mocking to make the
        analytical optimizer return a large value instantly.
        """
        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Mock analytically_optimize_delta_time to return a large value instantly. For a
        # static Movement, the real optimizer would return its initial estimate
        # unchanged.
        fake_optimized_delta_time = 10.0

        with patch(
            "pterasoftware._movements.movement.analytically_optimize_delta_time"
        ) as mock_optimize:
            mock_optimize.return_value = fake_optimized_delta_time

            # Use num_steps=1 to speed up the test. The optimizer is mocked, so the only
            # time spent is generating Airplanes after getting the delta_time.
            movement = ps.Movement(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                delta_time=None,
                num_steps=1,
            )

            # Verify the Movement used the optimizer's return value without clamping it.
            self.assertEqual(movement.delta_time, fake_optimized_delta_time)

    def test_delta_time_estimate_for_static_movement_measures_mesh(self) -> None:
        """Test that a static Movement's default delta_time is the time the freestream
        takes to cross one trailing edge Panel chord, measured from the mesh, and that
        an explicitly set reference chord does not change it.

        The reference chord is a normalization convention for load coefficients, so it
        must not affect wake sizing.
        """
        operating_point = operating_point_fixtures.make_basic_operating_point_fixture()

        delta_times = []
        for c_ref in [None, 5.0]:
            with self.subTest(c_ref=c_ref):
                base_wing = geometry_fixtures.make_origin_wing_fixture()
                base_airplane = ps.Airplane(
                    wings=[base_wing],
                    Cg_GP1_CgP1=(0.0, 0.0, 0.0),
                    c_ref=c_ref,
                )
                assert base_airplane.c_ref is not None
                assert base_wing.mean_aerodynamic_chord is not None
                if c_ref is not None:
                    self.assertNotEqual(
                        base_airplane.c_ref, base_wing.mean_aerodynamic_chord
                    )

                airplane_movement = ps.AirplaneMovement(
                    base_airplane=base_airplane,
                    wing_movements=[
                        wing_movement_fixtures.make_static_wing_movement_fixture(
                            base_wing
                        )
                    ],
                )
                operating_point_movement = ps.OperatingPointMovement(
                    base_operating_point=operating_point
                )

                # Use num_chords=1 to speed up the test.
                movement = ps.Movement(
                    airplane_movements=[airplane_movement],
                    operating_point_movement=operating_point_movement,
                    num_chords=1,
                )

                self.assertAlmostEqual(
                    movement.delta_time,
                    mean_trailing_edge_panel_chord(base_wing) / operating_point.vCg__E,
                )
                delta_times.append(movement.delta_time)

        self.assertEqual(delta_times[0], delta_times[1])

    def test_delta_time_estimate_pools_all_wings_of_all_airplanes(self) -> None:
        """Test that a static Movement's default delta_time pools the trailing edge
        Panel chord over every Wing of every Airplane into one mean, weighted by each
        Wing's number of spanwise Panels, rather than measuring each Airplane's first
        Wing or averaging per Airplane means."""
        operating_point = operating_point_fixtures.make_basic_operating_point_fixture()

        # The first Airplane holds two Wings with different chords and spanwise Panel
        # counts, and the second Airplane holds one Wing.
        first_wing = geometry_fixtures.make_origin_wing_fixture()
        second_wing = geometry_fixtures.make_simple_rectangular_wing_fixture()
        third_wing = geometry_fixtures.make_simple_rectangular_wing_fixture()
        first_airplane = ps.Airplane(
            wings=[first_wing, second_wing],
            Cg_GP1_CgP1=(0.0, 0.0, 0.0),
        )
        second_airplane = ps.Airplane(
            wings=[third_wing],
            Cg_GP1_CgP1=(10.0, 0.0, 0.0),
        )

        airplane_movements = [
            ps.AirplaneMovement(
                base_airplane=first_airplane,
                wing_movements=[
                    wing_movement_fixtures.make_static_wing_movement_fixture(
                        first_wing
                    ),
                    wing_movement_fixtures.make_static_wing_movement_fixture(
                        second_wing
                    ),
                ],
            ),
            ps.AirplaneMovement(
                base_airplane=second_airplane,
                wing_movements=[
                    wing_movement_fixtures.make_static_wing_movement_fixture(
                        third_wing
                    ),
                ],
            ),
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point
        )

        # Use num_chords=1 to speed up the test.
        movement = ps.Movement(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            num_chords=1,
        )

        chords = []
        nums_spanwise = []
        for wing in [first_wing, second_wing, third_wing]:
            chords.append(mean_trailing_edge_panel_chord(wing))
            _num_spanwise = wing.num_spanwise_panels
            assert _num_spanwise is not None
            nums_spanwise.append(_num_spanwise)
        self.assertNotAlmostEqual(chords[0], chords[1])
        self.assertNotEqual(nums_spanwise[0], nums_spanwise[1])

        pooled_mean_chord = sum(
            chord * num_spanwise for chord, num_spanwise in zip(chords, nums_spanwise)
        ) / sum(nums_spanwise)

        self.assertAlmostEqual(
            movement.delta_time, pooled_mean_chord / operating_point.vCg__E
        )

        # The pooled mean differs from the first Wing's value and from the mean of the
        # per Airplane weighted means.
        first_airplane_mean_chord = (
            chords[0] * nums_spanwise[0] + chords[1] * nums_spanwise[1]
        ) / (nums_spanwise[0] + nums_spanwise[1])
        mean_of_airplane_means = (first_airplane_mean_chord + chords[2]) / 2.0
        self.assertNotAlmostEqual(
            movement.delta_time, chords[0] / operating_point.vCg__E
        )
        self.assertNotAlmostEqual(
            movement.delta_time, mean_of_airplane_means / operating_point.vCg__E
        )

    def test_max_wake_rows_default_none(self) -> None:
        """Test that max_wake_rows defaults to None."""
        self.assertIsNone(self.static_movement.max_wake_rows)
        self.assertIsNone(self.basic_movement.max_wake_rows)

    def test_max_wake_chords_default_none(self) -> None:
        """Test that max_wake_chords defaults to None."""
        self.assertIsNone(self.static_movement.max_wake_chords)

    def test_max_wake_cycles_default_none(self) -> None:
        """Test that max_wake_cycles defaults to None."""
        self.assertIsNone(self.basic_movement.max_wake_cycles)

    def test_max_wake_rows_stored_and_accessible(self) -> None:
        """Test that max_wake_rows is stored and accessible via property."""
        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        movement = ps.Movement(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            num_chords=3,
            max_wake_rows=5,
        )
        self.assertEqual(movement.max_wake_rows, 5)

    def test_max_wake_rows_works_for_non_static(self) -> None:
        """Test that max_wake_rows works for non static Movements."""
        airplane_movements = [
            airplane_movement_fixtures.make_periodic_geometry_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        movement = ps.Movement(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            num_cycles=1,
            max_wake_rows=10,
        )
        self.assertEqual(movement.max_wake_rows, 10)

    def test_max_wake_rows_validation(self) -> None:
        """Test that max_wake_rows must be a positive int."""
        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        invalid_values: list[Any] = [0, -1, 2.5, "three"]
        for invalid_value in invalid_values:
            with self.subTest(invalid_value=invalid_value):
                with self.assertRaises((ValueError, TypeError)):
                    ps.Movement(
                        airplane_movements=airplane_movements,
                        operating_point_movement=operating_point_movement,
                        num_chords=3,
                        max_wake_rows=invalid_value,
                    )

    def test_max_wake_chords_converts_to_max_wake_rows(self) -> None:
        """Test that max_wake_chords converts to max_wake_rows for static Movements."""
        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        movement = ps.Movement(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            num_chords=3,
            max_wake_chords=2,
        )
        self.assertEqual(movement.max_wake_chords, 2)
        self.assertIsNotNone(movement.max_wake_rows)
        self.assertIsInstance(movement.max_wake_rows, int)
        assert movement.max_wake_rows is not None
        self.assertGreater(movement.max_wake_rows, 0)

    def test_max_wake_chords_on_non_static_raises_error(self) -> None:
        """Test that max_wake_chords on non static Movement raises ValueError."""
        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        with self.assertRaises(ValueError):
            ps.Movement(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                num_cycles=1,
                max_wake_chords=2,
            )

    def test_max_wake_cycles_converts_to_max_wake_rows(self) -> None:
        """Test that max_wake_cycles converts to max_wake_rows for non static
        Movements."""
        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        movement = ps.Movement(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            num_cycles=3,
            max_wake_cycles=2,
        )
        self.assertEqual(movement.max_wake_cycles, 2)
        self.assertIsNotNone(movement.max_wake_rows)
        self.assertIsInstance(movement.max_wake_rows, int)
        assert movement.max_wake_rows is not None
        self.assertGreater(movement.max_wake_rows, 0)

    def test_max_wake_cycles_on_static_raises_error(self) -> None:
        """Test that max_wake_cycles on static Movement raises ValueError."""
        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        with self.assertRaises(ValueError):
            ps.Movement(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                num_chords=3,
                max_wake_cycles=2,
            )

    def test_max_wake_mutual_exclusivity(self) -> None:
        """Test that at most one of max_wake_rows, max_wake_chords, max_wake_cycles can
        be non None."""
        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # max_wake_rows and max_wake_chords set together.
        with self.assertRaises(ValueError):
            ps.Movement(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                num_chords=3,
                max_wake_rows=5,
                max_wake_chords=2,
            )

        # max_wake_rows and max_wake_cycles set together.
        with self.assertRaises(ValueError):
            ps.Movement(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                num_chords=3,
                max_wake_rows=5,
                max_wake_cycles=2,
            )

        # max_wake_chords and max_wake_cycles set together.
        with self.assertRaises(ValueError):
            ps.Movement(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                num_chords=3,
                max_wake_chords=2,
                max_wake_cycles=2,
            )


class TestMeanTrailingEdgePanelChord(unittest.TestCase):
    """This is a class with functions to test the mean_trailing_edge_panel_chord
    function."""

    def test_uniform_rectangular_wing(self) -> None:
        """Test that a rectangular Wing with uniform chordwise spacing has trailing edge
        Panels whose mean chord is the Wing's chord divided by its number of chordwise
        Panels.

        The Panels lie on the Airfoil's mean camber line, so a symmetric Airfoil is used
        to keep the trailing edge Panels' legs on the chord line.
        """
        airfoil = geometry_fixtures.make_naca0012_airfoil_fixture()
        root_wing_cross_section = ps.WingCrossSection(
            airfoil=airfoil,
            num_spanwise_panels=8,
            chord=1.0,
            spanwise_spacing="uniform",
        )
        tip_wing_cross_section = ps.WingCrossSection(
            airfoil=airfoil,
            num_spanwise_panels=None,
            chord=1.0,
            Lp_Wcsp_Lpp=(0.0, 2.0, 0.0),
        )
        wing = ps.Wing(
            wing_cross_sections=[root_wing_cross_section, tip_wing_cross_section],
            num_chordwise_panels=4,
            chordwise_spacing="uniform",
        )

        # Wrapping the Wing in an Airplane meshes it.
        ps.Airplane(wings=[wing])

        self.assertAlmostEqual(mean_trailing_edge_panel_chord(wing), 0.25)

    def test_works_without_formation_frame_positions(self) -> None:
        """Test that mean_trailing_edge_panel_chord works on a Wing that has never been
        placed in a problem, so its Panels' positions in the first Airplane's geometry
        axes are still unset."""
        wing = geometry_fixtures.make_origin_wing_fixture()

        # Wrapping the Wing in an Airplane meshes it without setting the formation frame
        # positions, which only a problem sets.
        ps.Airplane(wings=[wing])

        _panels = wing._panels
        assert _panels is not None
        self.assertIsNone(_panels[-1, 0].leftLeg_GP1)

        mean_chord = mean_trailing_edge_panel_chord(wing)

        self.assertIsInstance(mean_chord, float)
        self.assertGreater(mean_chord, 0.0)


class TestAnalyticallyOptimizeDeltaTime(unittest.TestCase):
    """This is a class with functions to test the analytically_optimize_delta_time
    function."""

    def test_returns_positive_float(self) -> None:
        """Test that analytically_optimize_delta_time returns a positive float."""
        from pterasoftware._movements.movement import analytically_optimize_delta_time

        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        initial_delta_time = 0.01

        optimized_delta_time = analytically_optimize_delta_time(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            initial_delta_time=initial_delta_time,
        )

        self.assertIsInstance(optimized_delta_time, float)
        self.assertGreater(optimized_delta_time, 0.0)

    def test_returns_initial_for_static_movement(self) -> None:
        """Test that analytically_optimize_delta_time returns initial_delta_time for
        static Movement."""
        from pterasoftware._movements.movement import analytically_optimize_delta_time

        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        initial_delta_time = 0.01

        optimized_delta_time = analytically_optimize_delta_time(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            initial_delta_time=initial_delta_time,
        )

        # For static movement, should return the initial estimate.
        self.assertEqual(optimized_delta_time, initial_delta_time)

    def test_raises_for_static_movement_without_initial_estimate(self) -> None:
        """Test that analytically_optimize_delta_time raises a ValueError for static
        Movement when initial_delta_time is None, which leaves it nothing to fall back
        to."""
        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_zero_speed_operating_point_fixture()
        )

        with self.assertRaises(ValueError):
            analytically_optimize_delta_time(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                initial_delta_time=None,
            )

    def test_result_is_reasonable(self) -> None:
        """Test that analytically_optimize_delta_time produces a reasonable result.

        The result should be within a reasonable range of the initial estimate (within
        two orders of magnitude).
        """
        from pterasoftware._movements.movement import analytically_optimize_delta_time

        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        initial_delta_time = 0.01

        optimized_delta_time = analytically_optimize_delta_time(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            initial_delta_time=initial_delta_time,
        )

        # The result should be within two orders of magnitude of the initial estimate.
        self.assertGreater(optimized_delta_time, initial_delta_time / 100.0)
        self.assertLess(optimized_delta_time, initial_delta_time * 100.0)


class TestComputeWakeAreaMismatch(unittest.TestCase):
    """This is a class with functions to test the compute_wake_area_mismatch
    function."""

    def test_returns_non_negative_value(self) -> None:
        """Test that compute_wake_area_mismatch returns a non-negative value."""
        from pterasoftware._movements.movement import compute_wake_area_mismatch

        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Calculate the initial delta_time estimate.
        c_ref = airplane_movements[0].base_airplane.c_ref
        assert c_ref is not None
        delta_time = (
            c_ref
            / airplane_movements[0].base_airplane.wings[0].num_chordwise_panels
            / operating_point_movement.base_operating_point.vCg__E
        )

        mismatch = compute_wake_area_mismatch(
            delta_time=delta_time,
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
        )

        self.assertIsInstance(mismatch, float)
        self.assertGreaterEqual(mismatch, 0.0)

    def test_performs_comparison_for_static_movement(self) -> None:
        """Test that compute_wake_area_mismatch performs a comparison for static
        Movement."""
        from pterasoftware._movements.movement import compute_wake_area_mismatch

        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        delta_time = 0.01

        mismatch = compute_wake_area_mismatch(
            delta_time=delta_time,
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
        )

        self.assertGreater(mismatch, 0.0)

    def test_does_not_mutate_original_movements(self) -> None:
        """Test that compute_wake_area_mismatch does not mutate original objects."""
        from pterasoftware._movements.movement import compute_wake_area_mismatch

        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Store reference to original base_airplane.
        original_base_airplane = airplane_movements[0].base_airplane

        delta_time = 0.01

        compute_wake_area_mismatch(
            delta_time=delta_time,
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
        )

        # Verify the original base_airplane reference is unchanged.
        self.assertIs(
            airplane_movements[0].base_airplane,
            original_base_airplane,
        )


class TestOptimizeDeltaTimeStatic(unittest.TestCase):
    """This is a class with functions to test the optimize_delta_time_static
    function."""

    def test_returns_positive_float(self) -> None:
        """Test that optimize_delta_time_static returns a positive float."""
        from pterasoftware._movements.movement import optimize_delta_time_static

        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        initial_delta_time = 0.01

        optimized_delta_time = optimize_delta_time_static(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            initial_delta_time=initial_delta_time,
            mismatch_cutoff=0.01,
        )

        self.assertIsInstance(optimized_delta_time, float)
        self.assertGreater(optimized_delta_time, 0.0)

    def test_early_termination_with_acceptable_initial(self) -> None:
        """Test that optimize_delta_time_static terminates early if initial mismatch is
        below cutoff."""
        from pterasoftware._movements.movement import optimize_delta_time_static

        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        initial_delta_time = 0.01

        # Use a high cutoff that the initial should satisfy.
        optimized_delta_time = optimize_delta_time_static(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            initial_delta_time=initial_delta_time,
            mismatch_cutoff=1.0,
        )

        # Should return the initial since it should be below the high cutoff.
        self.assertEqual(optimized_delta_time, initial_delta_time)

    def test_search_tolerance_bounds_mismatch_excess(self) -> None:
        """Test that optimize_delta_time_static returns a delta_time within (2 / 3) *
        xatol of the minimum, with a mismatch within mismatch_cutoff of the minimum.

        The xatol value optimize_delta_time_static passes to scipy is derived from
        scipy's bounded search stopping rule. This test replaces the mismatch with its
        closed form for a rectangular Wing, whose minimum is known, so that it fails if
        scipy changes that rule in a way that invalidates the derivation.
        """
        from pterasoftware._movements.movement import optimize_delta_time_static

        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        initial_delta_time = 0.01
        mismatch_cutoff = 0.01
        xatol = 0.75 * mismatch_cutoff * initial_delta_time

        # Offset the mismatch so that it never falls below the cutoff, which forces the
        # search to run until scipy's own stopping rule ends it.
        minimum_mismatch = 0.1

        # Place the minimum across the search range, which runs from 0.5 to 2.0 times
        # the initial delta_time.
        for minimum_factor in (0.55, 0.7, 0.9, 1.1, 1.5, 1.9):
            with self.subTest(minimum_factor=minimum_factor):
                minimum_delta_time = minimum_factor * initial_delta_time

                def fake_mismatch(
                    delta_time: float,
                    _airplane_movements: object,
                    _operating_point_movement: object,
                    this_minimum_delta_time: float = minimum_delta_time,
                ) -> float:
                    tau = delta_time / this_minimum_delta_time
                    return minimum_mismatch + 3.0 * abs(tau - 1.0) / (3.0 + tau)

                with patch(
                    "pterasoftware._movements.movement.compute_wake_area_mismatch",
                    side_effect=fake_mismatch,
                ):
                    optimized_delta_time = optimize_delta_time_static(
                        airplane_movements=airplane_movements,
                        operating_point_movement=operating_point_movement,
                        initial_delta_time=initial_delta_time,
                        mismatch_cutoff=mismatch_cutoff,
                    )

                # scipy's stopping rule also has a relative term of 2 * sqrt(2.2e-16)
                # times the returned point, which the 1e-6 factor covers.
                self.assertLessEqual(
                    abs(optimized_delta_time - minimum_delta_time),
                    (2.0 / 3.0) * xatol + 1e-6 * initial_delta_time,
                )

                excess_mismatch = (
                    fake_mismatch(optimized_delta_time, None, None) - minimum_mismatch
                )
                self.assertLessEqual(excess_mismatch, mismatch_cutoff)


class TestOptimizeDeltaTimeNonStatic(unittest.TestCase):
    """This is a class with functions to test the optimize_delta_time_non_static
    function."""

    def test_returns_positive_float(self) -> None:
        """Test that optimize_delta_time_non_static returns a positive float."""
        from pterasoftware._core import lcm_multiple
        from pterasoftware._movements.movement import (
            analytically_optimize_delta_time,
            optimize_delta_time_non_static,
        )

        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Calculate the LCM period.
        all_periods: list[float] = []
        for airplane_movement in airplane_movements:
            all_periods.extend(airplane_movement._all_periods)
        lcm_period = lcm_multiple(all_periods)

        # Seed with the analytical result so the brute force bracket is centered near
        # the true optimum, mirroring real usage. The analytical's initial_delta_time is
        # only used as a fallback for fully static Movements, so any positive
        # placeholder works here.
        initial_delta_time = analytically_optimize_delta_time(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            initial_delta_time=1.0,
        )

        optimized_delta_time = optimize_delta_time_non_static(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            initial_delta_time=initial_delta_time,
            lcm_period=lcm_period,
        )

        self.assertIsInstance(optimized_delta_time, float)
        self.assertGreater(optimized_delta_time, 0.0)

    def test_result_divides_lcm_period_evenly(self) -> None:
        """Test that optimize_delta_time_non_static result divides LCM period evenly."""
        from pterasoftware._core import lcm_multiple
        from pterasoftware._movements.movement import (
            analytically_optimize_delta_time,
            optimize_delta_time_non_static,
        )

        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Calculate the LCM period.
        all_periods: list[float] = []
        for airplane_movement in airplane_movements:
            all_periods.extend(airplane_movement._all_periods)
        lcm_period = lcm_multiple(all_periods)

        # Seed with the analytical result so the brute force bracket is centered near
        # the true optimum, mirroring real usage. The analytical's initial_delta_time is
        # only used as a fallback for fully static Movements, so any positive
        # placeholder works here.
        initial_delta_time = analytically_optimize_delta_time(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            initial_delta_time=1.0,
        )

        optimized_delta_time = optimize_delta_time_non_static(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            initial_delta_time=initial_delta_time,
            lcm_period=lcm_period,
        )

        # The result should divide the LCM period evenly into an integer number of
        # intervals.
        num_intervals = lcm_period / optimized_delta_time
        self.assertAlmostEqual(num_intervals, round(num_intervals), places=10)

    def test_search_bounds_absorb_float_rounding(self) -> None:
        """Test that the search bounds don't shift when the initial number of intervals
        per LCM period is a whole number that float rounding lands just below."""
        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # These values give 6 intervals per LCM period. In floats, the ratio lands just
        # below 6, and half of it would round down to a lower bound of 2.
        lcm_period = 0.6
        initial_delta_time = 0.1
        self.assertLess(lcm_period / initial_delta_time, 6)

        # Mock the cached batch evaluator to record the candidates it is given. Its
        # mismatches are lowest inside the bounds so that no bound warning is logged.
        searched_candidates: list[int] = []

        def mock_cached_mismatches(
            airplane_movements: list[ps.AirplaneMovement],
            operating_point_movement: ps.OperatingPointMovement,
            lcm_period: float,
            num_intervals_candidates: list[int],
        ) -> dict[int, float]:
            searched_candidates.extend(num_intervals_candidates)
            return {n: float(abs(n - 6)) for n in num_intervals_candidates}

        with patch(
            "pterasoftware._movements.movement.compute_wake_area_mismatches_cached_non_static",
            side_effect=mock_cached_mismatches,
        ):
            optimize_delta_time_non_static(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                initial_delta_time=initial_delta_time,
                lcm_period=lcm_period,
            )

        # The bounds are half of 6 and twice 6.
        self.assertEqual(searched_candidates, list(range(3, 13)))

    def test_search_extends_while_best_is_at_upper_bound(self) -> None:
        """Test that the search doubles its upper bound while the best number of
        intervals per LCM period lands on it, scores only the new candidates each time,
        and stops once the best value is inside the bounds."""
        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # These values give 6 intervals per LCM period, so the initial bounds are 3 and
        # 12.
        lcm_period = 0.6
        initial_delta_time = 0.1

        # Mock the cached batch evaluator to record the candidates each call is given.
        # Its mismatches are lowest at 30 intervals, which is above the initial upper
        # bound of 12 and the first extension's upper bound of 24, and inside the second
        # extension's bounds of 25 and 48.
        searched_candidates_per_call: list[list[int]] = []

        def mock_cached_mismatches(
            airplane_movements: list[ps.AirplaneMovement],
            operating_point_movement: ps.OperatingPointMovement,
            lcm_period: float,
            num_intervals_candidates: list[int],
        ) -> dict[int, float]:
            searched_candidates_per_call.append(list(num_intervals_candidates))
            return {n: float(abs(n - 30)) for n in num_intervals_candidates}

        with patch(
            "pterasoftware._movements.movement.compute_wake_area_mismatches_cached_non_static",
            side_effect=mock_cached_mismatches,
        ):
            optimized_delta_time = optimize_delta_time_non_static(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                initial_delta_time=initial_delta_time,
                lcm_period=lcm_period,
            )

        self.assertEqual(
            searched_candidates_per_call,
            [list(range(3, 13)), list(range(13, 25)), list(range(25, 49))],
        )
        self.assertEqual(optimized_delta_time, lcm_period / 30)


class TestOptimizeDeltaTime(unittest.TestCase):
    """This is a class with functions to test the optimize_delta_time function."""

    def test_returns_positive_float_within_bounds(self) -> None:
        """Test that optimize_delta_time returns a positive float within expected
        bounds."""
        from pterasoftware._movements.movement import (
            analytically_optimize_delta_time,
            optimize_delta_time,
        )

        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Seed the iterative optimizer with the analytical result. This keeps the brute
        # force bracket centered near the true optimum so the search does not hit either
        # bound, mirroring real usage. The initial_delta_time passed to
        # analytically_optimize_delta_time is only used as a fallback for fully static
        # Movements, so any positive placeholder works here since the fixture has
        # motion.
        initial_delta_time = analytically_optimize_delta_time(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            initial_delta_time=1.0,
        )

        # For non static movements, brute force search is used (mismatch_cutoff is
        # ignored).
        optimized_delta_time = optimize_delta_time(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            initial_delta_time=initial_delta_time,
        )

        self.assertIsInstance(optimized_delta_time, float)
        self.assertGreater(optimized_delta_time, 0.0)

        # The optimization searches the number of intervals per LCM period from 0.5x to
        # 2x the initial estimate. Calculate the exact bounds using the same equations
        # as the function.
        lcm_period = 2.0  # Fixture has a period of 2.0 s.
        initial_num_intervals = lcm_period / initial_delta_time
        nearest_initial_num_intervals = round(initial_num_intervals)
        if (
            abs(initial_num_intervals - nearest_initial_num_intervals)
            <= _core.WHOLE_NUMBER_RELATIVE_TOLERANCE * nearest_initial_num_intervals
        ):
            initial_num_intervals = float(nearest_initial_num_intervals)
        min_num_intervals = max(1, int(initial_num_intervals / 2))
        max_num_intervals = _core.ceil_within_tolerance(initial_num_intervals * 2)
        min_delta_time = lcm_period / max_num_intervals
        max_delta_time = lcm_period / min_num_intervals
        self.assertGreaterEqual(optimized_delta_time, min_delta_time)
        self.assertLessEqual(optimized_delta_time, max_delta_time)

    def test_works_with_static_movement(self) -> None:
        """Test that optimize_delta_time works with static AirplaneMovement."""
        from pterasoftware._movements.movement import optimize_delta_time

        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        initial_delta_time = 0.01

        optimized_delta_time = optimize_delta_time(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            initial_delta_time=initial_delta_time,
        )

        self.assertIsInstance(optimized_delta_time, float)
        self.assertGreater(optimized_delta_time, 0.0)

    def test_dispatches_to_static_for_static_movement(self) -> None:
        """Test that optimize_delta_time dispatches to optimize_delta_time_static for
        static movements."""
        from pterasoftware._movements.movement import optimize_delta_time

        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        initial_delta_time = 0.01

        # Mock optimize_delta_time_static to verify it's called.
        with patch(
            "pterasoftware._movements.movement.optimize_delta_time_static"
        ) as mock_static:
            mock_static.return_value = 0.012
            optimized_delta_time = optimize_delta_time(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                initial_delta_time=initial_delta_time,
            )

            # Verify optimize_delta_time_static was called.
            mock_static.assert_called_once()
            self.assertEqual(optimized_delta_time, 0.012)

    def test_dispatches_to_non_static_for_non_static_movement(self) -> None:
        """Test that optimize_delta_time dispatches to optimize_delta_time_non_static
        for non static movements."""
        from pterasoftware._movements.movement import optimize_delta_time

        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        initial_delta_time = 0.1

        # Mock optimize_delta_time_non_static to verify it's called.
        with patch(
            "pterasoftware._movements.movement.optimize_delta_time_non_static"
        ) as mock_non_static:
            mock_non_static.return_value = 0.05
            optimized_delta_time = optimize_delta_time(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                initial_delta_time=initial_delta_time,
            )

            # Verify optimize_delta_time_non_static was called.
            mock_non_static.assert_called_once()
            self.assertEqual(optimized_delta_time, 0.05)


class TestMovementGeneratedAttributes(unittest.TestCase):
    """Tests for Movement's generated airplanes and operating_points attributes."""

    static_movement: ps.Movement
    basic_movement: ps.Movement
    movement_with_multiple_airplanes: ps.Movement

    @classmethod
    def setUpClass(cls) -> None:
        """Set up test fixtures once for all tests."""
        cls.static_movement = movement_fixtures.make_static_movement_fixture()
        cls.basic_movement = movement_fixtures.make_basic_movement_fixture()
        cls.movement_with_multiple_airplanes = (
            movement_fixtures.make_movement_with_multiple_airplanes_fixture()
        )

    def test_airplanes_correct_shape(self) -> None:
        """Test that airplanes has the correct shape (num_airplane_movements x
        num_steps)."""
        movement = self.basic_movement

        # Check outer dimension matches number of AirplaneMovements.
        self.assertEqual(len(movement._airplanes), len(movement.airplane_movements))

        # Check each inner dimension matches num_steps.
        for airplane_list in movement._airplanes:
            self.assertEqual(len(airplane_list), movement.num_steps)

    def test_airplanes_correct_types(self) -> None:
        """Test that airplanes contains Airplane objects."""
        movement = self.basic_movement

        for airplane_list in movement._airplanes:
            for airplane in airplane_list:
                self.assertIsInstance(airplane, ps.Airplane)

    def test_operating_points_correct_length(self) -> None:
        """Test that operating_points has correct length (num_steps)."""
        movement = self.basic_movement
        self.assertEqual(len(movement._operating_points), movement.num_steps)

    def test_operating_points_correct_types(self) -> None:
        """Test that operating_points contains OperatingPoint objects."""
        movement = self.basic_movement

        for operating_point in movement._operating_points:
            self.assertIsInstance(operating_point, ps.OperatingPoint)

    def test_airplanes_with_multiple_airplane_movements(self) -> None:
        """Test that airplanes correctly handles multiple AirplaneMovements."""
        movement = self.movement_with_multiple_airplanes

        # Should have 2 airplane lists (one per AirplaneMovement).
        self.assertEqual(len(movement._airplanes), 2)

        # Each list should have num_steps Airplanes.
        for airplane_list in movement._airplanes:
            self.assertEqual(len(airplane_list), movement.num_steps)

    def test_airplanes_static_movement_are_consistent(self) -> None:
        """Test that static Movement generates consistent Airplanes across time
        steps."""
        movement = self.static_movement

        # For static movement, all Airplanes should have the same Wing positions.
        first_airplane = movement._airplanes[0][0]
        for airplane in movement._airplanes[0][1:]:
            # Check that Wing positions are the same.
            for wing_id, wing in enumerate(airplane.wings):
                first_wing = first_airplane.wings[wing_id]
                # Compare Ler_Gs_Cgs (Wing positions relative to Airplane CG).
                import numpy.testing as npt

                npt.assert_array_almost_equal(wing.Ler_Gs_Cgs, first_wing.Ler_Gs_Cgs)


class TestMovementImmutability(unittest.TestCase):
    """Tests for Movement attribute immutability."""

    static_movement: ps.Movement
    basic_movement: ps.Movement

    @classmethod
    def setUpClass(cls) -> None:
        """Set up test fixtures once for all immutability tests."""
        cls.static_movement = movement_fixtures.make_static_movement_fixture()
        cls.basic_movement = movement_fixtures.make_basic_movement_fixture()

    def test_immutable_num_cycles_property(self) -> None:
        """Test that num_cycles property is read only."""
        with self.assertRaises(AttributeError):
            setattr(self.basic_movement, "num_cycles", 5)

    def test_immutable_num_chords_property(self) -> None:
        """Test that num_chords property is read only."""
        with self.assertRaises(AttributeError):
            setattr(self.static_movement, "num_chords", 10)

    def test_immutable_airplanes_property(self) -> None:
        """Test that _airplanes property is read only."""
        with self.assertRaises(AttributeError):
            setattr(self.basic_movement, "_airplanes", ())

    def test_immutable_airplanes_tuple_of_tuples(self) -> None:
        """Test that airplanes returns a tuple of tuples (immutable structure)."""
        airplanes = self.basic_movement._airplanes
        self.assertIsInstance(airplanes, tuple)
        for airplane_list in airplanes:
            self.assertIsInstance(airplane_list, tuple)

    def test_immutable_operating_points_property(self) -> None:
        """Test that _operating_points property is read only."""
        with self.assertRaises(AttributeError):
            setattr(self.basic_movement, "_operating_points", ())

    def test_immutable_operating_points_tuple(self) -> None:
        """Test that operating_points returns a tuple (immutable sequence)."""
        operating_points = self.basic_movement._operating_points
        self.assertIsInstance(operating_points, tuple)


class TestMovementDeepcopy(unittest.TestCase):
    """Tests for Movement deepcopy behavior."""

    static_movement: ps.Movement
    basic_movement: ps.Movement

    @classmethod
    def setUpClass(cls) -> None:
        """Set up test fixtures once for all deepcopy tests."""
        cls.static_movement = movement_fixtures.make_static_movement_fixture()
        cls.basic_movement = movement_fixtures.make_basic_movement_fixture()

    def test_deepcopy_returns_new_instance(self) -> None:
        """Test that deepcopy returns a new Movement instance."""
        import copy

        original = self.basic_movement
        copied = copy.deepcopy(original)

        self.assertIsInstance(copied, ps.Movement)
        self.assertIsNot(original, copied)

    def test_deepcopy_preserves_attribute_values(self) -> None:
        """Test that deepcopy preserves all attribute values."""
        import copy

        original = self.basic_movement
        copied = copy.deepcopy(original)

        # Check scalar attributes.
        self.assertEqual(copied.delta_time, original.delta_time)
        self.assertEqual(copied.num_cycles, original.num_cycles)
        self.assertEqual(copied.num_chords, original.num_chords)
        self.assertEqual(copied.num_steps, original.num_steps)

        # Check derived properties.
        self.assertEqual(copied._static, original._static)
        self.assertEqual(copied._max_period, original._max_period)
        self.assertEqual(copied._min_period, original._min_period)
        self.assertEqual(copied._lcm_period, original._lcm_period)

    def test_deepcopy_airplane_movements_are_independent(self) -> None:
        """Test that deepcopied airplane_movements are independent objects."""
        import copy

        original = self.basic_movement
        copied = copy.deepcopy(original)

        # Verify airplane_movements tuples are different objects.
        self.assertIsNot(copied.airplane_movements, original.airplane_movements)

        # Verify each AirplaneMovement is a different object.
        for orig_am, copied_am in zip(
            original.airplane_movements, copied.airplane_movements
        ):
            self.assertIsNot(copied_am, orig_am)

    def test_deepcopy_operating_point_movement_is_independent(self) -> None:
        """Test that deepcopied operating_point_movement is an independent object."""
        import copy

        original = self.basic_movement
        copied = copy.deepcopy(original)

        # Verify operating_point_movement is a different object.
        self.assertIsNot(
            copied.operating_point_movement, original.operating_point_movement
        )

    def test_deepcopy_airplanes_are_independent(self) -> None:
        """Test that deepcopied airplanes are independent objects."""
        import copy

        original = self.basic_movement
        copied = copy.deepcopy(original)

        # Verify airplanes tuples are different objects.
        self.assertIsNot(copied._airplanes, original._airplanes)

        # Verify each airplane list is a different tuple.
        for orig_airplane_list, copied_airplane_list in zip(
            original._airplanes, copied._airplanes
        ):
            self.assertIsNot(copied_airplane_list, orig_airplane_list)

    def test_deepcopy_operating_points_are_independent(self) -> None:
        """Test that deepcopied operating_points are independent objects."""
        import copy

        original = self.basic_movement
        copied = copy.deepcopy(original)

        # Verify operating_points tuple is a different object.
        self.assertIsNot(copied._operating_points, original._operating_points)

        # Verify each OperatingPoint is a different object.
        for orig_op, copied_op in zip(
            original._operating_points, copied._operating_points
        ):
            self.assertIsNot(copied_op, orig_op)

    def test_deepcopy_static_movement(self) -> None:
        """Test that deepcopy works correctly for static Movement."""
        import copy

        original = self.static_movement
        copied = copy.deepcopy(original)

        self.assertIsInstance(copied, ps.Movement)
        self.assertIsNot(original, copied)
        self.assertTrue(copied._static)
        self.assertEqual(copied._max_period, 0.0)


class TestAnalyticallyOptimizeDeltaTimeEdgeCases(unittest.TestCase):
    """Tests for edge cases in the analytically_optimize_delta_time function."""

    def test_with_multiple_airplanes(self) -> None:
        """Test analytically_optimize_delta_time works with multiple Airplanes."""
        from pterasoftware._movements.movement import analytically_optimize_delta_time

        # Create two AirplaneMovements with different motion.
        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture(),
            airplane_movement_fixtures.make_static_airplane_movement_fixture(),
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        initial_delta_time = 0.01

        optimized_delta_time = analytically_optimize_delta_time(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            initial_delta_time=initial_delta_time,
        )

        self.assertIsInstance(optimized_delta_time, float)
        self.assertGreater(optimized_delta_time, 0.0)

    def test_with_multiple_wings_per_airplane(self) -> None:
        """Test analytically_optimize_delta_time works with multiple Wings per
        Airplane."""
        from pterasoftware._movements.movement import analytically_optimize_delta_time

        # Create an Airplane with multiple Wings, with Cg_GP1_CgP1 at the origin. Use
        # simple tapered Wings.
        base_wing_1 = geometry_fixtures.make_simple_tapered_wing_fixture()
        base_wing_2 = geometry_fixtures.make_simple_tapered_wing_fixture()

        base_airplane = ps.Airplane(
            wings=[base_wing_1, base_wing_2],
            name="Multi Wing Test Airplane",
            Cg_GP1_CgP1=(0.0, 0.0, 0.0),
        )

        # Create WingMovements for each Wing in the processed Airplane.
        wing_movements = []
        for wing in base_airplane.wings:
            wing_cross_section_movements = [
                ps.WingCrossSectionMovement(
                    base_wing_cross_section=wing_cross_section,
                    periodLp_Wcsp_Lpp=(0.0, 0.0, 0.0),
                    ampLp_Wcsp_Lpp=(0.0, 0.0, 0.0),
                )
                for wing_cross_section in wing.wing_cross_sections
            ]
            # Set non zero amplitude on tip for motion.
            wing_cross_section_movements[-1] = ps.WingCrossSectionMovement(
                base_wing_cross_section=wing.wing_cross_sections[-1],
                periodLp_Wcsp_Lpp=(2.0, 0.0, 0.0),
                ampLp_Wcsp_Lpp=(0.1, 0.0, 0.0),
            )
            wing_movements.append(
                ps.WingMovement(
                    base_wing=wing,
                    wing_cross_section_movements=wing_cross_section_movements,
                )
            )

        airplane_movement = ps.AirplaneMovement(
            base_airplane=base_airplane,
            wing_movements=wing_movements,
        )

        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        initial_delta_time = 0.01

        optimized_delta_time = analytically_optimize_delta_time(
            airplane_movements=[airplane_movement],
            operating_point_movement=operating_point_movement,
            initial_delta_time=initial_delta_time,
        )

        self.assertIsInstance(optimized_delta_time, float)
        self.assertGreater(optimized_delta_time, 0.0)

    def test_coarse_temporal_resolution_warning(self) -> None:
        """Test that analytically_optimize_delta_time warns when intervals per min
        period is less than 20."""
        import logging

        from pterasoftware._movements.movement import analytically_optimize_delta_time

        # Create an AirplaneMovement with very fast motion (a short period) and few
        # chordwise Panels. This should result in fewer than 20 intervals per min
        # period. The basic fixture has a period of 2.0 s. With few chordwise Panels and
        # fast motion, the trailing edge Panels are large relative to the motion
        # displacement. Create a Wing with only 2 chordwise Panels to make trailing edge
        # Panels large.
        base_airplane = geometry_fixtures.make_2_chordwise_panels_airplane_fixture()
        wing = base_airplane.wings[0]

        wing_cross_section_movements = [
            ps.WingCrossSectionMovement(
                base_wing_cross_section=wing_cross_section,
                periodLp_Wcsp_Lpp=(0.0, 0.0, 0.0),
                ampLp_Wcsp_Lpp=(0.0, 0.0, 0.0),
            )
            for wing_cross_section in wing.wing_cross_sections
        ]
        # Add fast motion with short period to tip.
        wing_cross_section_movements[-1] = ps.WingCrossSectionMovement(
            base_wing_cross_section=wing.wing_cross_sections[-1],
            periodLp_Wcsp_Lpp=(0.1, 0.0, 0.0),
            ampLp_Wcsp_Lpp=(0.01, 0.0, 0.0),
        )

        wing_movement = ps.WingMovement(
            base_wing=wing,
            wing_cross_section_movements=wing_cross_section_movements,
        )

        airplane_movement = ps.AirplaneMovement(
            base_airplane=base_airplane,
            wing_movements=[wing_movement],
        )

        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        initial_delta_time = 0.01

        # Capture warnings.
        with self.assertLogs(
            "pterasoftware.movements.movement", level=logging.WARNING
        ) as log_context:
            analytically_optimize_delta_time(
                airplane_movements=[airplane_movement],
                operating_point_movement=operating_point_movement,
                initial_delta_time=initial_delta_time,
            )

        # Verify the warning was issued.
        warning_found = any(
            "time intervals per minimum motion period" in msg
            for msg in log_context.output
        )
        self.assertTrue(
            warning_found,
            "Expected warning about time intervals per minimum motion period not found.",
        )


class TestComputeWakeAreaMismatchEdgeCases(unittest.TestCase):
    """Tests for edge cases in the compute_wake_area_mismatch function."""

    def test_with_multiple_airplanes(self) -> None:
        """Test compute_wake_area_mismatch works with multiple Airplanes."""
        from pterasoftware._movements.movement import compute_wake_area_mismatch

        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture(),
            airplane_movement_fixtures.make_static_airplane_movement_fixture(),
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Calculate a reasonable delta_time.
        c_ref = airplane_movements[0].base_airplane.c_ref
        assert c_ref is not None
        delta_time = (
            c_ref
            / airplane_movements[0].base_airplane.wings[0].num_chordwise_panels
            / operating_point_movement.base_operating_point.vCg__E
        )

        mismatch = compute_wake_area_mismatch(
            delta_time=delta_time,
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
        )

        self.assertIsInstance(mismatch, float)
        self.assertGreaterEqual(mismatch, 0.0)

    def test_with_multiple_wings_per_airplane(self) -> None:
        """Test compute_wake_area_mismatch works with multiple Wings per Airplane."""
        from pterasoftware._movements.movement import compute_wake_area_mismatch

        # Create a multi wing Airplane with Cg_GP1_CgP1 at origin.
        base_wing_1 = geometry_fixtures.make_simple_tapered_wing_fixture()
        base_wing_2 = geometry_fixtures.make_simple_tapered_wing_fixture()

        base_airplane = ps.Airplane(
            wings=[base_wing_1, base_wing_2],
            name="Multi Wing Test Airplane",
            Cg_GP1_CgP1=(0.0, 0.0, 0.0),
        )

        # Create WingMovements for each Wing.
        wing_movements = []
        for wing in base_airplane.wings:
            wing_cross_section_movements = [
                ps.WingCrossSectionMovement(
                    base_wing_cross_section=wing_cross_section,
                    periodLp_Wcsp_Lpp=(0.0, 0.0, 0.0),
                    ampLp_Wcsp_Lpp=(0.0, 0.0, 0.0),
                )
                for wing_cross_section in wing.wing_cross_sections
            ]
            wing_cross_section_movements[-1] = ps.WingCrossSectionMovement(
                base_wing_cross_section=wing.wing_cross_sections[-1],
                periodLp_Wcsp_Lpp=(2.0, 0.0, 0.0),
                ampLp_Wcsp_Lpp=(0.1, 0.0, 0.0),
            )
            wing_movements.append(
                ps.WingMovement(
                    base_wing=wing,
                    wing_cross_section_movements=wing_cross_section_movements,
                )
            )

        airplane_movement = ps.AirplaneMovement(
            base_airplane=base_airplane,
            wing_movements=wing_movements,
        )

        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        c_ref = base_airplane.c_ref
        assert c_ref is not None
        delta_time = (
            c_ref
            / base_airplane.wings[0].num_chordwise_panels
            / operating_point_movement.base_operating_point.vCg__E
        )

        mismatch = compute_wake_area_mismatch(
            delta_time=delta_time,
            airplane_movements=[airplane_movement],
            operating_point_movement=operating_point_movement,
        )

        self.assertIsInstance(mismatch, float)
        self.assertGreaterEqual(mismatch, 0.0)

    def test_with_non_static_movement_multiple_steps(self) -> None:
        """Test compute_wake_area_mismatch computes correctly over multiple time steps
        for non static movement."""
        from pterasoftware._movements.movement import compute_wake_area_mismatch

        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # Use a delta_time that results in multiple time steps over the max period. The
        # basic fixture has period 2.0 s. With delta_time=0.5, we get 4 intervals, which
        # take 5 time steps.
        delta_time = 0.5

        mismatch = compute_wake_area_mismatch(
            delta_time=delta_time,
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
        )

        # The mismatch should be computed (not zero) since we have multiple steps.
        self.assertIsInstance(mismatch, float)
        self.assertGreaterEqual(mismatch, 0.0)

    def test_default_num_steps_covers_full_period(self) -> None:
        """Test that the default number of time steps for non static movement is one
        more than the number of intervals in the max period, so that every pair of
        consecutive time steps in the period is compared."""
        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # The basic fixture has period 2.0 s. With delta_time=0.5, the period has 4
        # intervals, which take 5 time steps.
        delta_time = 0.5

        default_mismatch = compute_wake_area_mismatch(
            delta_time=delta_time,
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
        )
        explicit_mismatch = compute_wake_area_mismatch(
            delta_time=delta_time,
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            num_steps=5,
        )

        self.assertEqual(default_mismatch, explicit_mismatch)

    def test_default_num_steps_absorbs_float_rounding(self) -> None:
        """Test that float rounding in the number of intervals in the max period doesn't
        add a time step to the default."""
        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # This delta_time divides the basic fixture's 2.0 s period into 49 intervals,
        # which take 50 time steps. In floats, the ratio lands just above 49.
        delta_time = 2.0 / 49
        self.assertGreater(2.0 / delta_time, 49)

        default_mismatch = compute_wake_area_mismatch(
            delta_time=delta_time,
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
        )
        explicit_mismatch = compute_wake_area_mismatch(
            delta_time=delta_time,
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            num_steps=50,
        )

        self.assertEqual(default_mismatch, explicit_mismatch)

    def test_returns_inf_for_num_steps_below_two(self) -> None:
        """Test that compute_wake_area_mismatch returns inf when num_steps is less than
        2, since there is then no pair of consecutive time steps to compare and the
        delta_time must never win a search for the lowest mismatch."""
        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        mismatch = compute_wake_area_mismatch(
            delta_time=0.5,
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            num_steps=1,
        )

        self.assertEqual(mismatch, float("inf"))


class TestComputeWakeAreaMismatchesCachedNonStatic(unittest.TestCase):
    """Tests for the compute_wake_area_mismatches_cached_non_static function."""

    def test_returns_dict_with_all_candidate_keys(self) -> None:
        """Test that the result dict has exactly the input candidates as keys, with non-
        negative float values."""
        from pterasoftware._movements.movement import (
            compute_wake_area_mismatches_cached_non_static,
        )

        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        # The basic fixture has period 2.0 s; the cached helper accepts lcm_period
        # directly rather than rederiving it.
        lcm_period = 2.0
        candidates = [2, 3, 4]

        results = compute_wake_area_mismatches_cached_non_static(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            lcm_period=lcm_period,
            num_intervals_candidates=candidates,
        )

        self.assertEqual(set(results.keys()), set(candidates))
        for value in results.values():
            self.assertIsInstance(value, float)
            self.assertGreaterEqual(value, 0.0)

    def test_does_not_mutate_original_movements(self) -> None:
        """Test that the cached helper does not mutate the original objects."""
        from pterasoftware._movements.movement import (
            compute_wake_area_mismatches_cached_non_static,
        )

        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        original_base_airplane = airplane_movements[0].base_airplane

        compute_wake_area_mismatches_cached_non_static(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            lcm_period=2.0,
            num_intervals_candidates=[2, 4],
        )

        self.assertIs(
            airplane_movements[0].base_airplane,
            original_base_airplane,
        )

    def test_agrees_with_uncached_at_exact_divisor_candidates(self) -> None:
        """Test that the cached helper matches compute_wake_area_mismatch at
        candidates where linear interpolation reduces to a direct lookup.

        With NON_STATIC_CACHE_OVERSAMPLE = 2 and max_candidate = 4, the high
        resolution Movement has 8 intervals. Candidates 2 and 4 both divide 8
        exactly, so their fractional sample indices are all integers and the
        cached evaluator's interpolation weights collapse to a direct lookup.
        Under that condition the cached result must equal the uncached result
        at the same delta_time to within floating-point round-off.

        A candidate counts the time intervals in one LCM period, while the uncached
        function's num_steps counts time steps, so a candidate of n intervals is
        compared against n + 1 time steps.
        """
        from pterasoftware._movements.movement import (
            compute_wake_area_mismatch,
            compute_wake_area_mismatches_cached_non_static,
        )

        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        lcm_period = 2.0
        candidates = [2, 4]

        cached_results = compute_wake_area_mismatches_cached_non_static(
            airplane_movements=airplane_movements,
            operating_point_movement=operating_point_movement,
            lcm_period=lcm_period,
            num_intervals_candidates=candidates,
        )

        for num_intervals in candidates:
            delta_time = lcm_period / num_intervals
            uncached_result = compute_wake_area_mismatch(
                delta_time=delta_time,
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                num_steps=num_intervals + 1,
            )
            self.assertAlmostEqual(
                cached_results[num_intervals], uncached_result, places=10
            )


class TestEvaluateCachedWakeAreaMismatch(unittest.TestCase):
    """Tests for the evaluate_cached_wake_area_mismatch function."""

    def test_returns_inf_for_num_intervals_below_one(self) -> None:
        """Test that the evaluator returns inf when num_intervals is less than 1, since
        there is then no step pair to compare and the candidate must never win a search
        for the lowest mismatch."""
        import numpy as np

        from pterasoftware._movements.movement import evaluate_cached_wake_area_mismatch

        # The function returns early before touching cache_per_wing or v_inf_high_res,
        # so minimal placeholder inputs are sufficient.
        result = evaluate_cached_wake_area_mismatch(
            cache_per_wing=[],
            v_inf_high_res=np.zeros((1, 3)),
            lcm_period=1.0,
            high_res_num_intervals=1,
            num_intervals=0,
        )

        self.assertEqual(result, float("inf"))

    def test_raises_when_there_is_nothing_to_compare(self) -> None:
        """Test that the evaluator raises a RuntimeError when num_intervals is at least
        1 but no bound trailing edge ring vortex has a nonzero area."""
        # With no per wing caches, there are no bound trailing edge ring vortices at
        # all, so the high resolution freestream samples are never read and placeholder
        # values are sufficient.
        with self.assertRaises(RuntimeError):
            evaluate_cached_wake_area_mismatch(
                cache_per_wing=[],
                v_inf_high_res=np.zeros((2, 3)),
                lcm_period=1.0,
                high_res_num_intervals=1,
                num_intervals=1,
            )


class TestOptimizeDeltaTimeNonStaticWarnings(unittest.TestCase):
    """Tests for warnings in optimize_delta_time_non_static."""

    def test_warns_when_at_lower_bound(self) -> None:
        """Test that optimize_delta_time_non_static warns when optimum is at lower
        bound.

        This test uses mocking to avoid running the expensive optimization. We mock
        compute_wake_area_mismatches_cached_non_static to return mismatches that
        increase with num_intervals, forcing the best value to be at min_num_intervals
        (lower bound).
        """
        import logging

        from pterasoftware._movements.movement import optimize_delta_time_non_static

        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        lcm_period = 2.0  # Fixture has period 2.0.
        initial_delta_time = 0.1  # Results in ~20 intervals, search range ~10 to ~40.

        # Mock the cached batch evaluator to return mismatches that increase with
        # num_intervals, so the best is at min_num_intervals (lower bound = largest
        # delta_time). This mirrors the original 1.0 / delta_time shape via delta_time =
        # lcm_period / num_intervals.
        def mock_cached_mismatches(
            airplane_movements: list[ps.AirplaneMovement],
            operating_point_movement: ps.OperatingPointMovement,
            lcm_period: float,
            num_intervals_candidates: list[int],
        ) -> dict[int, float]:
            return {n: float(n) / lcm_period for n in num_intervals_candidates}

        with (
            patch(
                "pterasoftware._movements.movement.compute_wake_area_mismatches_cached_non_static",
                side_effect=mock_cached_mismatches,
            ),
            self.assertLogs(
                "pterasoftware.movements.movement", level=logging.WARNING
            ) as log_context,
        ):
            optimize_delta_time_non_static(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                initial_delta_time=initial_delta_time,
                lcm_period=lcm_period,
            )

        # Check that lower bound warning was issued.
        lower_bound_warning_found = any(
            "lower bound" in msg.lower() for msg in log_context.output
        )
        self.assertTrue(
            lower_bound_warning_found,
            "Expected warning about lower bound not found.",
        )

    def test_warns_when_at_upper_bound(self) -> None:
        """Test that optimize_delta_time_non_static warns when optimum is at upper
        bound.

        This test uses mocking to avoid running the expensive optimization. We mock
        compute_wake_area_mismatches_cached_non_static to return mismatches that
        decrease with num_intervals, forcing the best value to be at max_num_intervals
        (upper bound) no matter how far the search extends. The search therefore doubles
        its upper bound MAX_NON_STATIC_SEARCH_EXTENSIONS times before it gives up and
        warns.
        """
        import logging

        from pterasoftware._movements.movement import optimize_delta_time_non_static

        airplane_movements = [
            airplane_movement_fixtures.make_basic_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        lcm_period = 2.0  # Fixture has period 2.0.
        initial_delta_time = 0.1  # Results in ~20 intervals, search range ~10 to ~40.

        # Mock the cached batch evaluator to return mismatches that decrease with
        # num_intervals, so the best is at max_num_intervals (upper bound = smallest
        # delta_time). Mirrors the original delta_time * 10.0 shape via delta_time =
        # lcm_period / num_intervals. Record the largest candidate each call is given.
        largest_candidate_per_call: list[int] = []

        def mock_cached_mismatches(
            airplane_movements: list[ps.AirplaneMovement],
            operating_point_movement: ps.OperatingPointMovement,
            lcm_period: float,
            num_intervals_candidates: list[int],
        ) -> dict[int, float]:
            largest_candidate_per_call.append(max(num_intervals_candidates))
            return {n: 10.0 * lcm_period / float(n) for n in num_intervals_candidates}

        with (
            patch(
                "pterasoftware._movements.movement.compute_wake_area_mismatches_cached_non_static",
                side_effect=mock_cached_mismatches,
            ),
            self.assertLogs(
                "pterasoftware.movements.movement", level=logging.WARNING
            ) as log_context,
        ):
            optimize_delta_time_non_static(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                initial_delta_time=initial_delta_time,
                lcm_period=lcm_period,
            )

        # Check that upper bound warning was issued.
        upper_bound_warning_found = any(
            "upper bound" in msg.lower() for msg in log_context.output
        )
        self.assertTrue(
            upper_bound_warning_found,
            "Expected warning about upper bound not found.",
        )

        # Check that the search doubled its upper bound up to the extension limit before
        # warning.
        self.assertEqual(
            largest_candidate_per_call,
            [40 * 2**n for n in range(MAX_NON_STATIC_SEARCH_EXTENSIONS + 1)],
        )


class TestOptimizeDeltaTimeStaticWarnings(unittest.TestCase):
    """Tests for warning logic in optimize_delta_time_static.

    scipy's bounded optimizer stops within a tolerance proportional to the initial
    delta_time, so it may not converge exactly to bounds. These tests verify the warning
    logic by mocking the optimizer to return values exactly at the bounds.
    """

    def test_warning_logic_for_lower_bound(self) -> None:
        """Test that optimize_delta_time_static warning logic triggers correctly for
        lower bound.

        This test directly verifies the warning logic by patching the optimizer to
        return a value at the lower bound.
        """
        import logging

        import scipy.optimize as sp_opt

        from pterasoftware._movements.movement import optimize_delta_time_static

        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        initial_delta_time = 0.01
        lower_bound = initial_delta_time / 2.0

        # Mock the optimizer to return a value exactly at the lower bound.
        class MockResult:
            success = True
            x = lower_bound
            fun = 0.25

        with (
            patch(
                "pterasoftware._movements.movement.compute_wake_area_mismatch",
                return_value=0.5,  # Any value above cutoff.
            ),
            patch.object(
                sp_opt,
                "minimize_scalar",
                return_value=MockResult(),
            ),
            self.assertLogs(
                "pterasoftware.movements.movement", level=logging.WARNING
            ) as log_context,
        ):
            optimize_delta_time_static(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                initial_delta_time=initial_delta_time,
                mismatch_cutoff=0.0,
            )

        # Check that lower bound warning was issued.
        lower_bound_warning_found = any(
            "lower bound" in msg.lower() for msg in log_context.output
        )
        self.assertTrue(
            lower_bound_warning_found,
            "Expected warning about lower bound not found.",
        )

    def test_warning_logic_for_upper_bound(self) -> None:
        """Test that optimize_delta_time_static warning logic triggers correctly for
        upper bound.

        This test directly verifies the warning logic by patching the optimizer to
        return a value at the upper bound.
        """
        import logging

        import scipy.optimize as sp_opt

        from pterasoftware._movements.movement import optimize_delta_time_static

        airplane_movements = [
            airplane_movement_fixtures.make_static_airplane_movement_fixture()
        ]
        operating_point_movement = ps.OperatingPointMovement(
            base_operating_point=operating_point_fixtures.make_basic_operating_point_fixture()
        )

        initial_delta_time = 0.01
        upper_bound = initial_delta_time * 2.0

        # Mock the optimizer to return a value exactly at the upper bound.
        class MockResult:
            success = True
            x = upper_bound
            fun = 0.25

        with (
            patch(
                "pterasoftware._movements.movement.compute_wake_area_mismatch",
                return_value=0.5,  # Any value above cutoff.
            ),
            patch.object(
                sp_opt,
                "minimize_scalar",
                return_value=MockResult(),
            ),
            self.assertLogs(
                "pterasoftware.movements.movement", level=logging.WARNING
            ) as log_context,
        ):
            optimize_delta_time_static(
                airplane_movements=airplane_movements,
                operating_point_movement=operating_point_movement,
                initial_delta_time=initial_delta_time,
                mismatch_cutoff=0.0,
            )

        # Check that upper bound warning was issued.
        upper_bound_warning_found = any(
            "upper bound" in msg.lower() for msg in log_context.output
        )
        self.assertTrue(
            upper_bound_warning_found,
            "Expected warning about upper bound not found.",
        )
