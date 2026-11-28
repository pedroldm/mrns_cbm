import os
import sys
import tempfile
import unittest
from collections import Counter

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import numpy as np

from audit_literature_instances import degree_chi2
from instance_generator import (derive_seed, is_prime, next_prime, random_master_seed, require_prime_seed, file_sha256, generate_grid, generate_instance,
                                instance_name, read_matrix_rows, validate_instance,
                                write_instance)
from validator import Validator


MASTER = 2305843009213693951  # 2^61 - 1, a Mersenne prime


class GeneratorTests(unittest.TestCase):
    def _write(self, tmp, rows, cols, d, seed, name="i"):
        path = os.path.join(tmp, name)
        gen = generate_instance(rows, cols, d, seed)
        return path, gen, write_instance(path, gen)

    def test_same_seed_same_file_different_seed_differs(self):
        with tempfile.TemporaryDirectory() as t:
            _, _, a = self._write(t, 100, 200, .05, 7, "a")
            _, _, b = self._write(t, 100, 200, .05, 7, "b")
            _, _, c = self._write(t, 100, 200, .05, 8, "c")
            self.assertEqual(a, b)
            self.assertNotEqual(a, c)

    def test_invariants_when_repairs_are_frequent(self):
        # 100x500 at 0.5 %: P(empty column)=8 %, P(empty row)=8 % -> many repairs
        with tempfile.TemporaryDirectory() as t:
            for seed in range(20):
                path, gen, _ = self._write(t, 100, 500, .005, seed)
                rep = validate_instance(path, rows=100, cols=500)
                self.assertEqual(rep.n_rows, 100)
            self.assertGreater(gen.repaired_cols, 0)

    def test_validator_roundtrip(self):
        with tempfile.TemporaryDirectory() as t:
            path, gen, _ = self._write(t, 30, 60, .1, 3)
            v = Validator(path)
            self.assertEqual((v.lines, v.columns), (30, 60))
            self.assertEqual(sum(map(sum, v.binary_matrix)), gen.nnz)

    def test_validate_rejects_empty_column_and_row(self):
        with tempfile.TemporaryDirectory() as t:
            p = os.path.join(t, "bad_col")
            open(p, "w").write("2 3\n1 1\n1 2\n")          # column 3 empty
            with self.assertRaises(ValueError):
                validate_instance(p)
            p = os.path.join(t, "bad_row")
            open(p, "w").write("2 2\n0\n2 1 2\n")          # row 1 empty
            with self.assertRaises(ValueError):
                validate_instance(p)

    def test_column_degrees_follow_binomial_with_zero_repair(self):
        counts, total = Counter(), 0
        for seed in range(10):
            g = generate_instance(100, 1000, .02, seed)
            deg = np.zeros(1000, dtype=int)
            for r in g.rows:
                deg[r] += 1
            counts.update(deg.tolist())
            total += 1000
        chi, df, p = degree_chi2(counts, 100, .02, total, True)
        self.assertGreater(p, 0.001, (chi, df, p))

    def test_derive_seed_deterministic_and_distinct(self):
        self.assertEqual(derive_seed(1, 10, 20, .05), derive_seed(1, 10, 20, .05))
        self.assertNotEqual(derive_seed(1, 10, 20, .05), derive_seed(2, 10, 20, .05))
        self.assertNotEqual(derive_seed(1, 10, 20, .05), derive_seed(1, 10, 20, .10))

    def test_seeds_are_large_primes(self):
        for args in [(1, 10, 20, .05), (MASTER, 1000, 10000, .02), (7, 5000, 50000, .10)]:
            s = derive_seed(*args)
            self.assertTrue(is_prime(s) and s >= 1 << 61, s)
        self.assertTrue(is_prime(random_master_seed()))
        self.assertEqual(require_prime_seed(MASTER), MASTER)
        for bad in (99, 2**61, 100):
            with self.assertRaises(ValueError):
                require_prime_seed(bad)

    def test_primality_is_exact(self):
        small = [n for n in range(2, 2000) if all(n % d for d in range(2, int(n ** .5) + 1))]
        self.assertEqual([n for n in range(2, 2000) if is_prime(n)], small)
        self.assertFalse(is_prime(3215031751))        # strong pseudoprime to bases 2,3,5,7
        self.assertTrue(is_prime(18446744073709551557))  # largest prime < 2^64
        self.assertEqual(next_prime(90), 97)

    def test_grid_files_have_no_extension_and_no_leftovers(self):
        with tempfile.TemporaryDirectory() as t:
            e = generate_grid(os.path.join(t, "x"), os.path.join(t, "m.csv"), [30], [40], [.05], master_seed=MASTER)
            self.assertEqual(os.listdir(os.path.join(t, "x")), ["cbm_30_40_d5"])
            self.assertEqual(e[0]["instance"], "cbm_30_40_d5")

    def test_names(self):
        self.assertEqual(instance_name(1000, 10000, .02), "cbm_1000_10000_d2")
        self.assertEqual(instance_name(1000, 10000, .10), "cbm_1000_10000_d10")
        self.assertEqual(instance_name(1000, 10000, .025), "cbm_1000_10000_d2.5")

    def test_grid_reproducible_from_master_seed(self):
        with tempfile.TemporaryDirectory() as t:
            e1 = generate_grid(os.path.join(t, "x"), os.path.join(t, "m1.csv"),
                               [50], [80, 120], [.02, .10], master_seed=MASTER)
            e2 = generate_grid(os.path.join(t, "y"), os.path.join(t, "m2.csv"),
                               [50], [80, 120], [.02, .10], master_seed=MASTER)
            self.assertEqual([r["sha256"] for r in e1], [r["sha256"] for r in e2])
            self.assertEqual(len(e1), 4)
            self.assertTrue(all(r["master_seed"] == MASTER for r in e1))


if __name__ == "__main__":
    unittest.main()
