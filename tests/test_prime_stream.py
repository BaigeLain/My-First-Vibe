"""Regression tests for the standalone prime stream."""
from itertools import islice
from math import isqrt
from random import Random
import unittest

from prime_stream import count_primes_in_range, is_prime, iter_primes


def trial(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


class StreamTests(unittest.TestCase):
    def test_ranges(self):
        rng = Random(19)
        ranges = [(-8, 3), (2, 2), (3, 2), (2, 3), (3, 5), (10, 30),
                  (45, 51), (119, 124), (524270, 524321)]
        for _ in range(50):
            a = rng.randrange(10**6)
            ranges.append((a, a + rng.randrange(101)))
        for a, b in ranges:
            expected = [n for n in range(a, b) if trial(n)]
            self.assertEqual([n for n in range(a, b) if is_prime(n)], expected)
            for size in (1, 7, 256):
                with self.subTest(a=a, b=b, size=size):
                    self.assertEqual(list(iter_primes(a, b, size)), expected)
                    self.assertEqual(count_primes_in_range(a, b, size), len(expected))

    def test_pause_and_resume(self):
        stream = iter_primes(0, 10**8, block_size=3)
        self.assertEqual(list(islice(stream, 5)), [2, 3, 5, 7, 11])
        self.assertEqual(next(stream), 13)
        stream.close()
        self.assertEqual(list(stream), [])

    def test_default_block_boundary(self):
        self.assertEqual(count_primes_in_range(1, 10**6), 78498)
        self.assertEqual(sum(1 for _ in iter_primes(1, 10**6)), 78498)

    def test_invalid_block_size(self):
        for size in (0, -1):
            with self.assertRaises(ValueError):
                next(iter_primes(1, 10, size))
            with self.assertRaises(ValueError):
                count_primes_in_range(1, 10, size)


if __name__ == "__main__":
    unittest.main()
