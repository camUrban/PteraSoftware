"""This module contains classes to test the core classes in _core.py."""

import math
import unittest

from pterasoftware import _core


class TestCeilWithinTolerance(unittest.TestCase):
    """Tests for the ceil_within_tolerance function in _core.py."""

    def test_whole_numbers_are_unchanged(self) -> None:
        """Test ceil_within_tolerance returns whole number ratios unchanged."""
        for ratio in [0.0, 1.0, 49.0, 1000.0]:
            with self.subTest(ratio=ratio):
                result = _core.ceil_within_tolerance(ratio)
                self.assertIsInstance(result, int)
                self.assertEqual(result, ratio)

    def test_ratios_between_whole_numbers_round_up(self) -> None:
        """Test ceil_within_tolerance rounds ratios between whole numbers up."""
        self.assertEqual(_core.ceil_within_tolerance(0.1), 1)
        self.assertEqual(_core.ceil_within_tolerance(6.5), 7)
        self.assertEqual(_core.ceil_within_tolerance(2.0 / 0.3), 7)

    def test_float_rounding_above_a_whole_number_is_absorbed(self) -> None:
        """Test ceil_within_tolerance returns the whole number that a ratio lands just
        above because of float rounding."""
        # These ratios are 49 and 30 in exact arithmetic.
        ratios_and_whole_numbers: list[tuple[float, int]] = [
            (2.0 / (2.0 / 49), 49),
            (0.9 / 0.03, 30),
        ]
        for ratio, whole_number in ratios_and_whole_numbers:
            with self.subTest(ratio=ratio):
                self.assertGreater(ratio, whole_number)
                self.assertEqual(_core.ceil_within_tolerance(ratio), whole_number)

    def test_float_rounding_below_a_whole_number_is_absorbed(self) -> None:
        """Test ceil_within_tolerance returns the whole number that a ratio lands just
        below because of float rounding."""
        # This ratio is 3 in exact arithmetic.
        ratio = 0.3 / 0.1
        self.assertLess(ratio, 3)
        self.assertEqual(_core.ceil_within_tolerance(ratio), 3)

    def test_differences_beyond_the_tolerance_round_up(self) -> None:
        """Test ceil_within_tolerance rounds up a ratio that exceeds a whole number by
        more than the tolerance."""
        ratio = 49.0 * (1.0 + 10.0 * _core.WHOLE_NUMBER_RELATIVE_TOLERANCE)
        self.assertEqual(_core.ceil_within_tolerance(ratio), 50)


class TestLcmFunctions(unittest.TestCase):
    """Tests for the lcm_multiple function in _core.py."""

    def test_lcm_multiple_empty_list(self) -> None:
        """Test _lcm_multiple returns 0.0 for empty list."""
        result = _core.lcm_multiple([])
        self.assertEqual(result, 0.0)

    def test_lcm_multiple_all_zeros(self) -> None:
        """Test _lcm_multiple returns 0.0 when all periods are zero."""
        result = _core.lcm_multiple([0.0, 0.0, 0.0])
        self.assertEqual(result, 0.0)

    def test_lcm_multiple_single_nonzero(self) -> None:
        """Test _lcm_multiple returns the value for a single non zero period."""
        result = _core.lcm_multiple([5.0])
        self.assertEqual(result, 5.0)

    def test_lcm_multiple_single_zero(self) -> None:
        """Test _lcm_multiple returns 0.0 for a single zero period."""
        result = _core.lcm_multiple([0.0])
        self.assertEqual(result, 0.0)

    def test_lcm_multiple_mixed_with_zeros(self) -> None:
        """Test _lcm_multiple correctly ignores zeros in the list."""
        result = _core.lcm_multiple([0.0, 2.0, 0.0, 3.0, 0.0])
        self.assertEqual(result, 6.0)

    def test_lcm_multiple_three_periods(self) -> None:
        """Test _lcm_multiple returns correct LCM for three periods."""
        result = _core.lcm_multiple([2.0, 3.0, 4.0])
        self.assertEqual(result, 12.0)

    def test_lcm_multiple_many_same_periods(self) -> None:
        """Test _lcm_multiple returns the period when all are the same."""
        result = _core.lcm_multiple([5.0, 5.0, 5.0, 5.0])
        self.assertEqual(result, 5.0)

    def test_lcm_multiple_coprime_periods(self) -> None:
        """Test _lcm_multiple of coprime numbers returns their product."""
        # 2, 3, and 5 are coprime, so LCM = 2 * 3 * 5 = 30.
        result = _core.lcm_multiple([2.0, 3.0, 5.0])
        self.assertEqual(result, 30.0)

    def test_lcm_multiple_non_integer_periods(self) -> None:
        """Test _lcm_multiple returns correct LCM for non integer periods."""
        # LCM(1.5, 2.0, 2.5) = 30.0. 30.0/1.5=20, 30.0/2.0=15, 30.0/2.5=12.
        result = _core.lcm_multiple([1.5, 2.0, 2.5])
        self.assertAlmostEqual(result, 30.0, places=6)

    def test_lcm_multiple_small_periods(self) -> None:
        """Test _lcm_multiple handles small periods correctly."""
        # LCM(0.01, 0.02, 0.03) = 0.06.
        result = _core.lcm_multiple([0.01, 0.02, 0.03])
        self.assertAlmostEqual(result, 0.06, places=9)

    def test_lcm_multiple_is_independent_of_order(self) -> None:
        """Test lcm_multiple returns the same LCM for either order of the periods."""
        result = _core.lcm_multiple([3.0, 9.0])
        self.assertEqual(result, 9.0)

        result = _core.lcm_multiple([9.0, 3.0])
        self.assertEqual(result, 9.0)

    def test_lcm_multiple_equal_periods_are_unchanged(self) -> None:
        """Test lcm_multiple returns equal periods unchanged, without rounding them."""
        # 1 / 3 isn't a whole number of microseconds, so rounding would change it.
        result = _core.lcm_multiple([1 / 3, 1 / 3])
        self.assertEqual(result, 1 / 3)

    def test_lcm_multiple_periods_from_division(self) -> None:
        """Test lcm_multiple returns the LCM of periods that aren't tidy decimals."""
        result = _core.lcm_multiple([1 / 3, 2 / 3])
        self.assertEqual(result, 2 / 3)

    def test_lcm_multiple_absorbs_float_rounding(self) -> None:
        """Test lcm_multiple treats periods that differ by float rounding as equal."""
        # In floats, 0.1 + 0.2 is one unit in the last place above 0.3.
        self.assertNotEqual(0.1 + 0.2, 0.3)
        result = _core.lcm_multiple([0.1 + 0.2, 0.3])
        self.assertEqual(result, 0.1 + 0.2)

    def test_lcm_multiple_incommensurate_periods_raise(self) -> None:
        """Test lcm_multiple raises a ValueError for incommensurate periods."""
        incommensurate_periods: list[list[float]] = [
            [1.0, math.sqrt(2.0)],
            [0.333333, 0.666667],
            [2.0, 3.000000001],
        ]
        for periods in incommensurate_periods:
            with self.subTest(periods=periods):
                with self.assertRaises(ValueError):
                    _core.lcm_multiple(periods)

    def test_lcm_multiple_max_cycles_per_lcm_period(self) -> None:
        """Test lcm_multiple raises a ValueError only for periods whose LCM holds more
        than MAX_CYCLES_PER_LCM_PERIOD cycles of one of them."""
        max_cycles = _core.MAX_CYCLES_PER_LCM_PERIOD

        result = _core.lcm_multiple([1.0, float(max_cycles)])
        self.assertEqual(result, float(max_cycles))

        with self.assertRaises(ValueError):
            _core.lcm_multiple([1.0, float(max_cycles + 1)])

        # The LCM of 1.0 and 1.001 is 1001.0, which holds 1001 cycles of the first.
        with self.assertRaises(ValueError):
            _core.lcm_multiple([1.0, 1.001])
