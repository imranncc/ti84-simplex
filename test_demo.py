import unittest
import simplex as s


class DemoTests(unittest.TestCase):
    def test_validate_the_variable_and_constraint_counts(self):
        self.assertEqual(s.dimensions("2 0"), (2, 0))
        for line in ["2", "2 3 4", "1.5 2", "0 1", "1 -1"]:
            self.assertRaises(ValueError, s.dimensions, line)

    def test_reject_nonfinite_coefficients_and_incomplete_rows(self):
        self.assertEqual(s.numbers(" .5  2e1 ", 2), [.5, 20])
        for line in ["1", "1 2 3", "nan 0", "0 inf", "a 1"]:
            self.assertRaises(ValueError, s.numbers, line, 2)
