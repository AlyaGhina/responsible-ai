"""Simple Python test script.

Run directly:   python test_script.py
Or with pytest: pytest test_script.py
"""

import platform
import sys
import unittest


def add(a, b):
    return a + b


def is_even(n):
    return n % 2 == 0


class TestBasics(unittest.TestCase):
    def test_add(self):
        self.assertEqual(add(2, 3), 5)
        self.assertEqual(add(-1, 1), 0)

    def test_is_even(self):
        self.assertTrue(is_even(4))
        self.assertFalse(is_even(7))

    def test_string_ops(self):
        self.assertEqual("hello".upper(), "HELLO")
        self.assertIn("ell", "hello")

    def test_add_edge_cases(self):
        self.assertEqual(add(0, 0), 0)
        self.assertEqual(add(-5, -7), -12)
        self.assertAlmostEqual(add(0.1, 0.2), 0.3)
        self.assertEqual(add("a", "b"), "ab")

    def test_is_even_edge_cases(self):
        self.assertTrue(is_even(0))
        self.assertTrue(is_even(-2))
        self.assertFalse(is_even(-3))
        self.assertTrue(is_even(10**18))


if __name__ == "__main__":
    print(f"Python {sys.version.split()[0]} on {platform.system()}")
    unittest.main(verbosity=2)
