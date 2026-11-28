"""End-to-end tests of the `mrns` command line.

The cost of every reported solution is recomputed here from the instance file with
code that shares nothing with the C++ (a dense matrix, a plain loop). Skipped when
./mrns or LKH is not built.
"""

import itertools
import json
import os
import random
import subprocess
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
MRNS_DIR = HERE.parent
BINARY = MRNS_DIR / "mrns"
LKH = MRNS_DIR.parent / "third_party" / "lkh" / "LKH"
A1 = MRNS_DIR.parent.parent / "instances" / "a1"
READY = os.access(BINARY, os.X_OK) and os.access(LKH, os.X_OK)


def read_instance(path):
    """Dense matrix a[row][col] from the instance file: 'rows cols', then per row 'k' and k 1-based columns."""
    tokens = Path(path).read_text().split()
    rows, cols = int(tokens[0]), int(tokens[1])
    a = [[0] * cols for _ in range(rows)]
    pos = 2
    for r in range(rows):
        k = int(tokens[pos])
        pos += 1
        for _ in range(k):
            a[r][int(tokens[pos]) - 1] = 1
            pos += 1
    return a


def count_blocks(a, perm0):
    """1-blocks of the column order perm0 (0-based)."""
    return sum(1 for row in a for k, c in enumerate(perm0) if row[c] == 1 and (k == 0 or row[perm0[k - 1]] == 0))


def write_instance(path, a):
    rows, cols = len(a), len(a[0])
    lines = [f"{rows} {cols}"]
    for row in a:
        ones = [c + 1 for c, v in enumerate(row) if v]
        lines.append(" ".join(map(str, [len(ones)] + ones)))
    Path(path).write_text("\n".join(lines) + "\n")


def random_matrix(rows, cols, density, seed):
    rnd = random.Random(seed)
    return [[1 if rnd.random() < density else 0 for _ in range(cols)] for _ in range(rows)]


@unittest.skipUnless(READY, "mrns / LKH not built")
class TestMrnsCli(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory(prefix="mrns-cli-")
        cls.dir = Path(cls.tmp.name)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def run_mrns(self, instance, *args, env=None, check=True):
        out = self.dir / f"out{len(list(self.dir.glob('out*.json')))}.json"
        cmd = [str(BINARY), f"--filePath={instance}", f"--lkhPath={LKH}", f"--outputPath={out}", *args]
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=300, env=env)
        if check:
            self.assertEqual(proc.returncode, 0, proc.stderr)
            return json.loads(out.read_text())
        return proc

    def assert_valid(self, instance, report):
        """The reported permutation is a permutation and its recomputed cost is the reported one."""
        a = read_instance(instance)
        perm = [c - 1 for c in report["permutation"]]
        self.assertEqual(sorted(perm), list(range(len(a[0]))))
        self.assertEqual(count_blocks(a, perm), report["best_blocks"])
        self.assertTrue(report["validated"])

    # --- the report ----------------------------------------------------------

    @unittest.skipUnless(A1.exists(), "instances/a1 not present")
    def test_report_is_consistent(self):
        r = self.run_mrns(A1, "--cities=60", "--iterations=40", "--seed=3")
        self.assert_valid(A1, r)
        self.assertEqual(r["method"], "MRNS")
        self.assertEqual((r["rows"], r["cols"]), (100, 200))
        self.assertEqual(r["stop_reason"], "iterations")
        self.assertEqual(r["iterations_completed"], 40)
        self.assertEqual(r["plan"], {"window_columns": 29, "blocks": 15})  # 1 + 29 + 2 * 15 = 60
        self.assertLessEqual(r["lkh"]["max_cities_used"], 60)
        self.assertEqual(r["lkh"]["calls"], 40)
        self.assertEqual(r["lkh"]["invalid_tours"], 0)
        self.assertEqual(r["lkh"]["worse_results"], 0)
        self.assertLessEqual(r["best_blocks"], r["initial_blocks"])
        history = r["history"]
        self.assertEqual(history[0]["blocks"], r["initial_blocks"])
        self.assertEqual(history[-1]["blocks"], r["best_blocks"])
        self.assertEqual(r["improvements"], len(history) - 1)
        for earlier, later in zip(history, history[1:]):
            self.assertLess(later["blocks"], earlier["blocks"])
            self.assertGreater(later["iteration"], earlier["iteration"])
        self.assertEqual(r["parameters"]["cities"], 60)
        self.assertEqual(r["parameters"]["init"], "greedy")
        # Metrics: every iteration ends in one outcome; the timing parts fit in the elapsed time.
        outcomes = r["outcomes"]
        self.assertEqual(sum(outcomes.values()), r["iterations_completed"])
        self.assertEqual(outcomes["improved"], r["improvements"])
        self.assertEqual(outcomes["invalid"], 0)
        self.assertEqual(outcomes["worse"], 0)
        timing = r["timing_s"]
        self.assertEqual(set(timing), {"init", "units", "write", "lkh", "decode"})
        self.assertTrue(all(v >= 0 for v in timing.values()))
        self.assertLessEqual(sum(timing.values()), r["elapsed_s"] + 1e-3)
        self.assertAlmostEqual(timing["lkh"], r["lkh"]["time_s"])
        self.assertGreater(timing["lkh"], 0.5 * r["elapsed_s"])  # the time is LKH's
        self.assertLessEqual(r["elapsed_s"], r["total_s"] + 1e-6)
        self.assertLessEqual(r["load_s"], r["total_s"])
        self.assertEqual(r["time_to_best_s"], history[-1]["elapsed_s"])
        self.assertEqual(r["iteration_to_best"], history[-1]["iteration"])
        self.assertLessEqual(r["time_to_best_s"], r["elapsed_s"])
        self.assertGreater(r["lkh"]["mean_cities"], 0)
        self.assertLessEqual(r["lkh"]["mean_cities"], r["lkh"]["max_cities_used"])
        self.assertGreater(r["memory_kb"]["process_peak"], 0)
        self.assertGreaterEqual(r["memory_kb"]["children_peak"], 0)

    @unittest.skipUnless(A1.exists(), "instances/a1 not present")
    def test_it_improves_the_starting_solution_a_lot(self):
        r = self.run_mrns(A1, "--cities=60", "--iterations=150", "--seed=1")
        self.assert_valid(A1, r)
        self.assertLess(r["best_blocks"], 0.9 * r["initial_blocks"])  # greedy starts near 270, this ends near 210

    def test_report_goes_to_stdout_without_outputPath(self):
        inst = self.dir / "tiny_stdout"
        write_instance(inst, random_matrix(6, 8, 0.4, 1))
        proc = subprocess.run([str(BINARY), f"--filePath={inst}", f"--lkhPath={LKH}", "--iterations=2"], capture_output=True, text=True, timeout=60)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assert_valid(inst, json.loads(proc.stdout))

    # --- determinism and options -----------------------------------------------------

    def test_same_seed_same_result_and_options_are_accepted(self):
        inst = self.dir / "mid"
        write_instance(inst, random_matrix(25, 90, 0.2, 2))
        args = ["--cities=20", "--iterations=25", "--seed=9"]
        first, second = self.run_mrns(inst, *args), self.run_mrns(inst, *args)
        self.assertEqual(first["permutation"], second["permutation"])
        other = self.run_mrns(inst, *args, "--init=identity", "--cutRule=uniform", "--acceptEqual=1", "--maxTrials=20", "--windowShare=0.3")
        self.assert_valid(inst, other)
        self.assertEqual(other["parameters"]["cut_rule"], "uniform")
        self.assertEqual(other["parameters"]["init"], "identity")
        self.assertTrue(other["parameters"]["accept_equal"])
        self.assertEqual(other["parameters"]["max_trials"], 20)
        self.assertEqual(other["history"][0]["blocks"], other["initial_blocks"])

    # --- stopping --------------------------------------------------------------------

    def test_stopping_rules(self):
        inst = self.dir / "stop"
        write_instance(inst, random_matrix(15, 60, 0.25, 3))
        r = self.run_mrns(inst, "--cities=12", "--iterations=100000", "--noImprovement=6")
        self.assertEqual(r["stop_reason"], "no_improvement")
        self.assertEqual(r["iterations_completed"], r["history"][-1]["iteration"] + 6)
        r = self.run_mrns(inst, "--cities=12", "--iterations=100000", "--timeLimit=0.5")
        self.assertEqual(r["stop_reason"], "time_limit")
        self.assertLess(r["elapsed_s"], 5.0)
        self.assert_valid(inst, r)

    # --- scale -------------------------------------------------------------------------

    def test_city_budget_does_not_grow_with_the_instance(self):
        inst = self.dir / "wide"
        write_instance(inst, random_matrix(40, 4000, 0.04, 4))
        r = self.run_mrns(inst, "--cities=80", "--iterations=4", "--init=identity", "--seed=2")
        self.assert_valid(inst, r)
        self.assertLessEqual(r["lkh"]["max_cities_used"], 80)  # 4000 columns, but at most 80 cities
        self.assertEqual(r["lkh"]["invalid_tours"], 0)
        self.assertLessEqual(r["best_blocks"], r["initial_blocks"])

    # --- exactness on tiny instances -------------------------------------------------------

    def test_tiny_instances_are_solved_to_optimality(self):
        for seed in range(6):
            n = 6 + seed % 2
            inst = self.dir / f"opt{seed}"
            a = random_matrix(5, n, 0.4, 100 + seed)
            write_instance(inst, a)
            best = min(count_blocks(a, list(p)) for p in itertools.permutations(range(n)))
            for init in ("identity", "greedy"):
                r = self.run_mrns(inst, "--cities=50", "--iterations=3", f"--init={init}", f"--seed={seed + 1}")
                self.assertEqual(r["best_blocks"], best)
                self.assert_valid(inst, r)

    def test_degenerate_instances(self):
        for n in (1, 2, 3):
            inst = self.dir / f"degenerate{n}"
            a = random_matrix(3, n, 0.7, 7)
            write_instance(inst, a)
            r = self.run_mrns(inst, "--iterations=2")
            self.assert_valid(inst, r)
            self.assertEqual(r["best_blocks"], min(count_blocks(a, list(p)) for p in itertools.permutations(range(n))))

    # --- housekeeping ----------------------------------------------------------------------------

    def test_the_scratch_directory_is_removed(self):
        inst = self.dir / "scratch"
        write_instance(inst, random_matrix(6, 10, 0.4, 5))
        tmp = self.dir / "tmpdir"
        tmp.mkdir()
        self.run_mrns(inst, "--iterations=2", env={**os.environ, "TMPDIR": str(tmp)})
        self.assertEqual(list(tmp.iterdir()), [])

    def test_a_given_workDir_is_created(self):
        inst = self.dir / "given"
        write_instance(inst, random_matrix(6, 10, 0.4, 6))
        work = self.dir / "a" / "b"
        self.run_mrns(inst, "--iterations=2", f"--workDir={work}")
        self.assertTrue(work.is_dir())

    # --- bad input ----------------------------------------------------------------------------------

    def test_bad_arguments_fail_with_a_message(self):
        inst = self.dir / "args"
        write_instance(inst, random_matrix(4, 6, 0.5, 8))
        cases = [
            ("unknown option", ["--bogus=1"]),
            ("invalid value in --cities=abc", ["--cities=abc"]),
            ("cities must be >= 5", ["--cities=4"]),
            ("windowShare must be in [0, 1)", ["--windowShare=1"]),
            ("invalid value in --cutRule=random", ["--cutRule=random"]),
            ("seed must be", ["--seed=0"]),
            ("iterations must be >= 1", ["--iterations=0"]),
            ("timeLimit must be > 0", ["--timeLimit=0"]),
            ("invalid value in --init=best", ["--init=best"]),
            ("invalid value in --acceptEqual=2", ["--acceptEqual=2"]),
        ]
        for message, extra in cases:
            proc = self.run_mrns(inst, *extra, check=False)
            self.assertNotEqual(proc.returncode, 0, extra)
            self.assertIn("mrns error", proc.stderr)
            self.assertIn(message, proc.stderr, extra)

    def test_missing_inputs_fail(self):
        proc = subprocess.run([str(BINARY), f"--lkhPath={LKH}"], capture_output=True, text=True)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("missing --filePath", proc.stderr)
        proc = subprocess.run([str(BINARY), "--filePath=/nonexistent/instance", f"--lkhPath={LKH}"], capture_output=True, text=True)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("Error opening file", proc.stderr)
        inst = self.dir / "lkh"
        write_instance(inst, random_matrix(4, 6, 0.5, 9))
        proc = subprocess.run([str(BINARY), f"--filePath={inst}", "--lkhPath=/nonexistent/LKH"], capture_output=True, text=True)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("LKH not executable", proc.stderr)


if __name__ == "__main__":
    unittest.main()
