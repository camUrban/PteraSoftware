"""This module contains classes to test FreeFlightOperatingPointMovements."""

import unittest

import pterasoftware as ps
from pterasoftware import _core
from tests.unit.fixtures import (
    free_flight_operating_point_movement_fixtures,
    operating_point_fixtures,
)


class TestFreeFlightOperatingPointMovement(unittest.TestCase):
    """This is a class with functions to test FreeFlightOperatingPointMovements."""

    def test_is_subclass_of_core(self) -> None:
        """Test that FreeFlightOperatingPointMovement is a subclass of
        CoreOperatingPointMovement."""
        self.assertTrue(
            issubclass(
                ps.FreeFlightOperatingPointMovement,
                _core.CoreOperatingPointMovement,
            )
        )

    def test_instantiation_returns_correct_type(self) -> None:
        """Test that FreeFlightOperatingPointMovement instantiation returns a
        FreeFlightOperatingPointMovement."""
        base_operating_point = (
            operating_point_fixtures.make_basic_operating_point_fixture()
        )
        free_flight_operating_point_movement = ps.FreeFlightOperatingPointMovement(
            base_operating_point=base_operating_point,
        )
        self.assertIsInstance(
            free_flight_operating_point_movement,
            ps.FreeFlightOperatingPointMovement,
        )

    def test_generate_operating_points_returns_operating_points(self) -> None:
        """Test that _generate_operating_points returns OperatingPoints when called
        through the public class."""
        free_flight_operating_point_movement = (
            free_flight_operating_point_movement_fixtures.make_basic_free_flight_operating_point_movement_fixture()
        )
        operating_points = (
            free_flight_operating_point_movement._generate_operating_points(
                num_steps=5, delta_time=0.01
            )
        )
        self.assertEqual(len(operating_points), 5)
        for operating_point in operating_points:
            self.assertIsInstance(
                operating_point,
                ps.OperatingPoint,
            )
