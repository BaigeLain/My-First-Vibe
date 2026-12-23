"""Check the small cases independently of the optimized implementations."""
from collections import Counter
from math import isqrt
from random import Random
import unittest

import goldbach_lab as gold
import prime_experiment_plus as primes


def prime(n):
    return n >= 2 and all(n % j for j in range(2, isqrt(n) + 1))


def first_addend(n):
    return next(p for p in range(2, n // 2 + 1) if prime(p) and prime(n - p))


class LabTests(unittest.TestCase):
    def test_trial(self):
        for n in range(5000):
            self.assertEqual(primes.original_is_prime(n), prime(n), n)
            self.assertEqual(primes.pruned_is_prime(n), prime(n), n)

    def test_half_open_intervals(self):
        rng = Random(57)
        pairs = [(0, 2), (2, 3), (2, 4), (48, 50), (120, 122)]
        for _ in range(60):
            start = rng.randrange(100000)
            pairs.append((start, start + rng.randint(1, 301)))
        for a, b in pairs:
            with self.subTest(a=a, b=b):
                expected = sum(map(prime, range(a, b)))
                for template in (False, True):
                    self.assertEqual(primes.count_presieved(a, b, template), expected)
                self.assertEqual(primes.count_meissel(a, b), expected)

    def test_goldbach_reference(self):
        for end in (4, 5, 6, 13, 128, 1001, 4096):
            counts = Counter()
            examples = {}
            for n in range(4, end + 1, 2):
                p = first_addend(n)
                counts[p] += 1
                examples.setdefault(p, n)
            for method in ("位图批量", "逐个枚举"):
                for block, cutoff in ((1, 3), (67, 13), (gold.BLOCK, 997)):
                    with self.subTest(end=end, method=method, block=block, cutoff=cutoff):
                        r = gold.run(end, method, block=block, cutoff=cutoff)
                        self.assertEqual(r.failed, 0)
                        self.assertEqual(r.counts, counts)
                        self.assertEqual(r.example, examples)

    def test_goldbach_outliers(self):
        for n, p in [(37998938, 1039), (60119912, 1093), (79097318, 1009)]:
            self.assertEqual(first_addend(n), p)


if __name__ == "__main__":
    unittest.main()
