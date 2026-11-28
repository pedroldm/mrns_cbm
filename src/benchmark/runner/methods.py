"""Per-method adapters: defaults, resource estimates, command lines, output parsing.

Audit of internal parallelism (verified in the sources, see README):
  * ENS, ILS: single-threaded; each TSP call is one single-threaded Linkern/LKH
    child process, run sequentially.
  * standalone LKH: one single-threaded LKH process (LKH-3 has no threads).
  * MRNS: single-threaded; each LKH call is one single-threaded child process.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, List, Optional

GIB = 1024**3

METHOD_IDS = ("ens", "ils", "lkh", "mrns")
METHOD_NAMES = {"ens": "ENS", "ils": "ILS", "lkh": "LKH", "mrns": "MRNS"}

# MOVE_TYPE / PATCHING_C / PATCHING_A of every LKH call (src/lkh_common/lkh_params.h,
# compiled into lkh_standalone, ENS, ILS and MRNS). Recorded here for the
# experiment metadata; they cannot be overridden.
LKH_PARAMS = {"move_type": 5, "patching_c": 3, "patching_a": 2}

# Parameters an experiment may not override.
LOCKED_PARAMS = {"lkh": set(LKH_PARAMS) | {"tsp_backend"}, "mrns": set(LKH_PARAMS) | {"tsp_backend"}}


DEFAULT_PARAMS: Dict[str, Dict[str, Any]] = {
    # Haddadi (2021): NB_ITER = 500, p = n/10 (RATIO = 10 in src/ens), Linkern.
    "ens": {"tsp_backend": "linkern", "iterations": 500},
    # ILS defaults of src/ils/ils.cpp: NBITER = 24, phi = 0.2, V = 1; Linkern.
    "ils": {"tsp_backend": "linkern", "iterations": 24, "phi": 0.2, "V": 1, "runs": 1},
    # The whole instance as one TSP, with the project-wide LKH parameters.
    "lkh": {"tsp_backend": "lkh", "runs": 1, **LKH_PARAMS},
    # MRNS (src/mrns): the configuration of the giant-instance benchmark:
    # TSPs of at most 1000 nodes, LKH capped at 50 trials, greedy start. Stops after 200
    # iterations without improvement (small instances converge in seconds; the giant ones
    # never stagnate and use the whole time budget). Single-threaded, like ENS/ILS/LKH.
    "mrns": {"tsp_backend": "lkh", "cities": 1000, "maxTrials": 50, "iterations": 1000000, "noImprovement": 200,
             "init": "greedy", "windowShare": 0.5, "cutRule": "weighted", "acceptEqual": 0, **LKH_PARAMS},
}



@dataclass(frozen=True)
class Estimate:
    mem_bytes: int
    disk_bytes: int


def estimate_resources(method: str, rows: int, cols: int, params: Dict[str, Any], threads: int) -> Estimate:
    """Peak memory and scratch-disk use, from the data structures each code allocates.

    Heuristic but conservative for ENS/ILS/LKH (dominated by explicit distance
    matrices); MRNS is bounded by its `cities`-node TSPs and the bit column store.
    """
    slack = 64 * 1024**2
    n = cols
    if method == "ens":
        # a, a_best, b, orig (chars) + int (n+2)^2 matrix while writing the TSP;
        # Linkern then holds ~2n^2 bytes. File: FULL_MATRIX, 6 bytes per entry.
        return Estimate(4 * rows * (n + 1) + 4 * (n + 2) ** 2 + slack, 6 * (n + 1) ** 2)
    if method == "ils":
        # W and its perturbed copy Wp, both (c+2)^2 ints. File: FULL_MATRIX.
        return Estimate(8 * (n + 2) ** 2 + slack, 6 * (n + 2) ** 2)
    if method == "lkh":
        # LKH's triangular int cost matrix + per-node structures. File: UPPER_ROW.
        return Estimate(2 * (n + 1) ** 2 + 2048 * n + slack, 3 * (n + 1) ** 2)
    if method == "mrns":
        # Column store (bits) with some copies of it, and LKH on at most `cities` nodes
        # (measured: 25 MB resident on 3000 x 50 000, i.e. about 1.3 x rows * n / 8).
        cities = min(int(params.get("cities", 1000)), n + 1)
        return Estimate(2 * rows * n // 8 + 2 * (cities + 1) ** 2 + 2048 * cities + slack, 6 * (cities + 1) ** 2)
    raise ValueError(f"unknown method {method}")


def build_command(job: dict, spec: dict, paths: dict, native_out: str, work_dir: str) -> List[str]:
    """argv for one job attempt."""
    method, params = job["method"], spec["method_params"][job["method"]]
    inst = job["instance"]["path"]
    soft = spec["soft_limit_s"]
    if method in ("ens", "ils"):
        backend = params["tsp_backend"]
        argv = [
            paths[method],
            f"--filePath={inst}",
            f"--algorithm={backend}",
            f"--solverPath={paths['linkern'] if backend == 'linkern' else paths['lkh']}",
            f"--outputPath={native_out}",
            f"--seed={job['seed']}",
            f"--timeLimit={soft:g}",
            f"--iterations={params['iterations']}",
            f"--workDir={work_dir}",
        ]
        if method == "ils":
            argv += [f"--phi={params['phi']}", f"--V={params['V']}", f"--runs={params['runs']}"]
        return argv
    if method == "lkh":
        return [
            paths["lkh_standalone"],
            f"--filePath={inst}",
            f"--lkhPath={paths['lkh']}",
            f"--seed={job['seed']}",
            f"--timeLimit={soft:g}",
            f"--outputPath={native_out}",
            f"--workDir={work_dir}",
            f"--runs={params['runs']}",
        ]
    if method == "mrns":
        return [
            paths["mrns"],
            f"--filePath={inst}",
            f"--lkhPath={paths['lkh']}",
            f"--seed={job['seed']}",
            f"--timeLimit={soft:g}",
            f"--iterations={params['iterations']}",
            f"--noImprovement={params['noImprovement']}",
            f"--cities={params['cities']}",
            f"--windowShare={params['windowShare']}",
            f"--cutRule={params['cutRule']}",
            f"--init={params['init']}",
            f"--acceptEqual={params['acceptEqual']}",
            f"--maxTrials={params['maxTrials']}",
            f"--outputPath={native_out}",
            f"--workDir={work_dir}",
        ]
    raise ValueError(method)


def _num(value: Any) -> Optional[float]:
    return float(value) if isinstance(value, (int, float)) and not isinstance(value, bool) else None


def parse_native(job: dict, native: dict) -> Dict[int, dict]:
    """Normalize a solver's own JSON into per-repetition partial records.

    Returns {repetition: {...}} with the fields the record builder expects.
    Raises ValueError if the output is inconsistent with the job.
    """
    method = job["method"]
    if method in ("ens", "ils"):
        tsp = native["tsp"]
        derived = {"tsp_call_seeds": tsp["seeds"], "tsp_call_seed_rule": "cbm_derive_seed(run_seed, call_index); call 0 = initial tour"}
        if method == "ils":
            derived["perturbation_seed"] = native["perturbation_seed"]
        if int(native["seed"]) != job["seed"]:
            raise ValueError(f"solver ran with seed {native['seed']}, expected {job['seed']}")
        rep = job["repetitions"][0]
        return {
            rep: {
                "value": native["best_blocks"],
                "initial_value": native["initial_blocks"],
                "permutation": native["permutation"],
                "method_time_s": _num(native["elapsed_s"]),
                "time_to_best_s": _num(native["time_to_best_s"]),
                "iterations": native["iterations_completed"],
                "improvements": max(0, len(native["history"]) - 1),
                "stop_reason": native["stop_reason"],
                "method_time_limit_reached": bool(native["time_limit_reached"]),
                "tsp": {"calls": tsp["calls"], "time_s": tsp["time_s"], "time_limit_hits": tsp["time_limit_hits"], "invalid_tours": tsp["invalid_tours"]},
                "derived_seeds": derived,
                "method_stats": {k: native[k] for k in ("parameters", "history", "validated")},
            }
        }
    if method == "lkh":
        if int(native["seed"]) != job["seed"]:
            raise ValueError(f"solver ran with seed {native['seed']}, expected {job['seed']}")
        parts = [native.get("tsp_build_time_s"), native.get("lkh_preprocessing_time_s"), native.get("lkh_time_to_best_s")]
        time_to_best = sum(parts) if all(isinstance(p, (int, float)) for p in parts) else None
        hit = bool(native["time_limit_reached"])
        rep = job["repetitions"][0]
        return {
            rep: {
                "value": native["best_blocks"],
                "initial_value": None,
                "permutation": native["permutation"],
                "method_time_s": _num(native["elapsed_s"]),
                "time_to_best_s": time_to_best,
                "iterations": None,
                "improvements": native.get("lkh_improvements"),
                "stop_reason": native["stop_reason"],
                "method_time_limit_reached": hit,
                "tsp": {"calls": 1, "time_s": native["lkh_time_s"], "time_limit_hits": int(hit), "invalid_tours": 0},
                "derived_seeds": {"lkh_seed": job["seed"]},
                "method_stats": {
                    k: native.get(k)
                    for k in ("parameters", "tsp_build_time_s", "lkh_time_s", "lkh_preprocessing_time_s", "lkh_run_time_s", "lkh_time_to_best_s", "lkh_improvements")
                },
            }
        }
    if method == "mrns":
        if int(native["seed"]) != job["seed"]:
            raise ValueError(f"solver ran with seed {native['seed']}, expected {job['seed']}")
        lkh = native["lkh"]
        rep = job["repetitions"][0]
        return {
            rep: {
                "value": native["best_blocks"],
                "initial_value": native["initial_blocks"],
                "permutation": native["permutation"],
                "method_time_s": _num(native["elapsed_s"]),
                "time_to_best_s": _num(native["time_to_best_s"]),
                "iterations": native["iterations_completed"],
                "improvements": native["improvements"],
                "stop_reason": native["stop_reason"],
                "method_time_limit_reached": native["stop_reason"] == "time_limit",
                "tsp": {"calls": lkh["calls"], "time_s": lkh["time_s"], "time_limit_hits": lkh["time_limit_hits"], "invalid_tours": lkh["invalid_tours"]},
                "derived_seeds": {"lkh_call_seed_rule": "cbm_derive_seed(run_seed, iteration); the perturbation stream is splitmix64(run_seed)"},
                "method_stats": {
                    **{k: native.get(k) for k in ("parameters", "history", "validated", "plan", "outcomes", "timing_s", "memory_kb", "load_s", "iteration_to_best")},
                    "lkh": lkh,
                },
            }
        }
    raise ValueError(method)
