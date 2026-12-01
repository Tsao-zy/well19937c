"""Behavioural tests for the public API."""

import array
import struct
import unittest

from well19937c import Well19937c, gaussians, raw, uniforms

try:
    import numpy as np
except ImportError:  # pragma: no cover
    np = None

requires_numpy = unittest.skipIf(np is None, "numpy is not installed")


def double_bits(value):
    return "%016x" % struct.unpack("<Q", struct.pack("<d", value))[0]


class SeedingTest(unittest.TestCase):
    def test_same_seed_repeats_sequence(self):
        first = [Well19937c(42).next_raw() for _ in range(1)]
        second = [Well19937c(42).next_raw() for _ in range(1)]
        self.assertEqual(first, second)

    def test_different_seeds_diverge(self):
        a = Well19937c(1).next_raw()
        b = Well19937c(2).next_raw()
        self.assertNotEqual(a, b)

    def test_reseed_matches_fresh_instance(self):
        used = Well19937c(7)
        for _ in range(100):
            used.next_raw()

        used.seed(20210616)
        fresh = Well19937c(20210616)

        for _ in range(10):
            self.assertEqual(used.next_raw(), fresh.next_raw())

    def test_default_seed_is_zero(self):
        self.assertEqual(Well19937c().next_raw(), Well19937c(0).next_raw())


class ValueRangeTest(unittest.TestCase):
    def test_raw_is_unsigned_32_bit(self):
        generator = Well19937c(123)
        for _ in range(1000):
            value = generator.next_raw()
            self.assertIsInstance(value, int)
            self.assertGreaterEqual(value, 0)
            self.assertLessEqual(value, 0xFFFFFFFF)

    def test_double_is_in_unit_interval(self):
        generator = Well19937c(123)
        for _ in range(1000):
            value = generator.next_double()
            self.assertGreaterEqual(value, 0.0)
            self.assertLess(value, 1.0)

    def test_gaussian_values_are_finite(self):
        generator = Well19937c(123)
        for _ in range(1000):
            value = generator.next_gaussian()
            self.assertLess(abs(value), 10.0)


class CopyAndStateTest(unittest.TestCase):
    def test_copy_is_independent(self):
        original = Well19937c(5)
        for _ in range(10):
            original.next_raw()

        clone = original.copy()
        self.assertEqual(original.next_raw(), clone.next_raw())
        # advancing the clone must not affect the original
        clone.next_raw()
        self.assertNotEqual(original.next_raw(), clone.next_raw())

    def test_state_roundtrip(self):
        generator = Well19937c(99)
        for _ in range(50):
            generator.next_raw()

        state, index = generator.get_state()
        expected = [generator.next_raw() for _ in range(5)]

        restored = Well19937c(0)
        restored.set_state(state, index)
        self.assertEqual([restored.next_raw() for _ in range(5)], expected)

    def test_state_rejects_wrong_size(self):
        with self.assertRaises(ValueError):
            Well19937c(1).set_state(b"too short", 0)

    def test_state_rejects_bad_index(self):
        generator = Well19937c(1)
        state, _ = generator.get_state()
        with self.assertRaises(ValueError):
            generator.set_state(state, 9999)


class DistributionHelpersTest(unittest.TestCase):
    def test_gauss_scaling(self):
        base = Well19937c(3).next_gaussian()
        scaled = Well19937c(3).gauss(10.0, 2.5)
        self.assertEqual(double_bits(scaled), double_bits(10.0 + 2.5 * base))

    def test_normalvariate_is_alias(self):
        self.assertEqual(
            double_bits(Well19937c(4).gauss(1.0, 3.0)),
            double_bits(Well19937c(4).normalvariate(1.0, 3.0)),
        )

    def test_random_alias_matches_next_double(self):
        self.assertEqual(
            double_bits(Well19937c(8).random()),
            double_bits(Well19937c(8).next_double()),
        )


@requires_numpy
class BatchTest(unittest.TestCase):
    def test_batch_equals_scalar(self):
        n = 64
        scalar = Well19937c(11)
        expected = [double_bits(scalar.next_gaussian()) for _ in range(n)]
        batch = [double_bits(float(v)) for v in Well19937c(11).gaussians(n)]
        self.assertEqual(batch, expected)

    def test_uniforms_equals_scalar(self):
        n = 64
        scalar = Well19937c(12)
        expected = [double_bits(scalar.next_double()) for _ in range(n)]
        batch = [double_bits(float(v)) for v in Well19937c(12).uniforms(n)]
        self.assertEqual(batch, expected)

    def test_raw_batch_equals_scalar(self):
        n = 64
        scalar = Well19937c(13)
        expected = [scalar.next_raw() for _ in range(n)]
        batch = [int(v) for v in Well19937c(13).raw(n)]
        self.assertEqual(batch, expected)

    def test_gaussians_scaling_matches_scalar_gauss(self):
        n = 32
        mu, sigma = 5.0, 0.5
        expected = [double_bits(Well19937c(14).gauss(mu, sigma)) for _ in range(1)]
        batch = Well19937c(14).gaussians(n, mu=mu, sigma=sigma)
        self.assertEqual(double_bits(float(batch[0])), expected[0])

    def test_empty_batch(self):
        self.assertEqual(len(Well19937c(1).gaussians(0)), 0)

    def test_module_level_helpers(self):
        self.assertEqual(
            [double_bits(float(v)) for v in gaussians(15, 4)],
            [double_bits(float(v)) for v in Well19937c(15).gaussians(4)],
        )
        self.assertEqual(len(uniforms(15, 4)), 4)
        self.assertEqual(len(raw(15, 4)), 4)


class BufferTest(unittest.TestCase):
    def test_fill_accepts_array_module(self):
        buffer = array.array("d", bytes(8 * 8))
        Well19937c(21).fill_gaussian(buffer)
        self.assertNotEqual(list(buffer), [0.0] * 8)

    def test_fill_rejects_wrong_item_size(self):
        with self.assertRaises(TypeError):
            Well19937c(21).fill_gaussian(array.array("f", bytes(4 * 8)))

    def test_fill_rejects_readonly_buffer(self):
        with self.assertRaises(BufferError):
            Well19937c(21).fill_gaussian(b"\x00" * 64)


if __name__ == "__main__":
    unittest.main()
