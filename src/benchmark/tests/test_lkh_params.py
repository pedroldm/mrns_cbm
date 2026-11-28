"""The LKH parameters are fixed project-wide and cannot be overridden by an experiment."""

import unittest
from pathlib import Path

import helpers  # noqa: F401  (sets sys.path)

from runner import methods as M
from runner.instances import InstanceInfo
from runner.plan import make_spec

REPO = Path(__file__).resolve().parents[3]
LKH_HEADER = REPO / "src" / "lkh_common" / "lkh_params.h"


def spec(overrides=None, unlock=False):
    inst = InstanceInfo("x", "/x", 10, 100, 1, "0" * 64)
    return make_spec(1, ["lkh", "mrns"], {"lkh": 1, "mrns": 1}, 3600.0, 7200.0, overrides or {}, [inst], "/", True, unlock)


class TestLockedParameters(unittest.TestCase):
    def test_locked_parameters_cannot_be_overridden(self):
        with self.assertRaises(ValueError):
            spec(overrides={"lkh": {"move_type": 3}})
        with self.assertRaises(ValueError):
            spec(overrides={"mrns": {"patching_c": 1}})
        unlocked = spec(overrides={"lkh": {"move_type": 3}}, unlock=True)
        self.assertTrue(unlocked["partial"])
        self.assertTrue(unlocked["locked_params_overridden"])

    def test_free_parameters_can_be_overridden(self):
        s = spec(overrides={"mrns": {"cities": 500}})
        self.assertEqual(s["method_params"]["mrns"]["cities"], 500)

    def test_lkh_parameters_match_the_compiled_header(self):
        header = LKH_HEADER.read_text()
        for key, value in M.LKH_PARAMS.items():
            self.assertRegex(header, rf"#define CBM_LKH_{key.upper()} {value}\b")
        self.assertEqual(M.LKH_PARAMS, {"move_type": 5, "patching_c": 3, "patching_a": 2})


if __name__ == "__main__":
    unittest.main()
