# MRNS: Mixed-Resolution Neighborhood Search

A heuristic for consecutive block minimization (CBM) that combines the two ideas the
other methods use separately:

* **ENS / ILS** cut the whole column order into blocks and solve a TSP over the blocks'
  end columns: global reach, but the order inside a block is frozen.
* A **window method** re-solves a window of columns one by one: fine resolution, but only a window.

One MRNS iteration cuts the current order into *units*: a **window** of columns, each its
own unit, and **blocks** everywhere else (left and right of the window). One TSP is built
with one city per window column, two cities (first and last column) per block, and a depot
(a column of zeros). Distances are Hamming distances; the two ends of a block are tied by a
fixed edge. LKH starts from the current arrangement; its tour is read back as a new column
order (blocks reordered and possibly flipped, window columns reordered freely).

**Why it is exact.** For any column order, the number of 1-blocks is half the sum of the
Hamming distances between adjacent columns with a zero column at both ends. Inside a block
the adjacent pairs never change, so the tour length equals twice the cost up to a constant.
The code computes the new cost twice (from the TSP and by recounting the new order) and
aborts if they ever differ.

**Scale.** The TSP has at most `--cities` nodes whatever the instance size: on a huge
instance the blocks just get longer. Nothing is quadratic in the number of columns except the
optional greedy start (`--init=greedy`, O(n^2); use `--init=identity` on huge instances).

It uses only the shared code in `../lkh_common` (column store, seeds, process spawning, LKH parameters, JSON).

## Build, test, run

```bash
make            # ./mrns
make test       # C++ unit tests (tests/test_mrns.cpp) + command-line tests (tests/test_cli.py); needs ../LKH/LKH
./mrns --filePath=../../instances/a1 --lkhPath=../LKH/LKH --cities=60 --timeLimit=60
```

## Options

| option | default | meaning |
|---|---|---|
| `--filePath` | required | instance (`rows cols`, then per row its number of ones and their 1-based columns) |
| `--lkhPath` | `$LKH_PATH` | LKH executable |
| `--seed` | 1 | in [1, 2^31 - 1]; a seed fixes the whole run |
| `--timeLimit` | 3600 | seconds; checked between iterations and passed to every LKH call as the time left |
| `--iterations` | 1000 | maximum iterations |
| `--noImprovement` | 0 | stop after this many iterations without improvement (0 = off) |
| `--cities` | 1000 | maximum TSP nodes per iteration (>= 5) |
| `--windowShare` | 0.5 | share of the city budget given to the fine window, in [0, 1) |
| `--cutRule` | weighted | `weighted`: weak junctions (large Hamming distance) are cut first; `uniform` |
| `--init` | greedy | `greedy` (nearest neighbour) or `identity` |
| `--acceptEqual` | 0 | also accept a different arrangement of equal cost |
| `--maxTrials` | 0 | LKH `MAX_TRIALS` per call (0 = LKH's default) |
| `--outputPath`, `--workDir` | stdout, temporary | |

With `n + 1 <= cities` the window covers every column and the TSP is the whole instance
(LKH alone). The JSON report uses the names of the other solvers (`best_blocks`, 1-based
`permutation`, `history`, ...) plus:

* `time_to_best_s`, `iteration_to_best`: when the final solution was found;
* `elapsed_s` (search only), `load_s` (reading the instance), `total_s` (whole process);
* `timing_s`: where the search time goes (`init`, `units`, `write`, `lkh`, `decode`);
* `outcomes`: every iteration is `improved`, `equal`, `worse` (never expected) or `invalid`;
* `lkh`: calls, time, time-limit hits, `max_cities_used`, `mean_cities`;
* `memory_kb`: `process_peak` and `children_peak` (the largest LKH run; on Linux it is never
  below the parent's size at spawn time, so for small LKH runs it repeats `process_peak`);
* `plan`: columns in the window and number of blocks.

## Tests

`tests/test_mrns.cpp` checks, against independent oracles (a dense evaluator, brute force
over every arrangement of the units): the cost identity for random matrices and random
arrangements, the city budget, the cut sampling, the decoding of tours, that LKH on the
reduced TSP finds the best of all `p! * 2^p` rearrangements, that a window over every column
solves tiny instances to optimality, and the stopping rules. `tests/test_cli.py` runs the
binary and recomputes every reported cost in Python.
