"""Reproducible generator of CBM (Consecutive Block Minimization) instances.

Scientific basis
----------------
The literature benchmark (a1-i5, Haddadi et al. 2015 / Haddadi 2021; scpa-scph from the
OR-Library, costs dropped) was reverse-engineered from the files themselves. Every group
is statistically compatible with:

1. every entry of the R x C matrix is an independent Bernoulli(p) draw;
2. repair, so that **no column is empty** (the column receives a single 1 in a uniformly
   random row) and **no row is empty** (the row receives a single 1 in a uniformly random
   column).

Evidence (see ``audit_literature_instances.py``): column degrees follow Binomial(R, p) with
the P(0) mass moved to 1 (chi-square ~ degrees of freedom in all nine groups), row lengths
follow Binomial(C, p) shifted by the column repairs, and no file has an empty row or column
although P(empty column) reaches 13 % for 100 rows at p = 2 %. Many columns have degree 1
(consequence of the repair) and some rows have a single 1 (a1-a5, b3), so the effective rule
is ">= 1 per row" (the paper's text says ">= 2"; the files do not obey it).

Reproducibility
---------------
All randomness comes from ``numpy.random.default_rng(seed)`` (PCG64). ``derive_seed`` maps a
single master seed plus the instance parameters to a per-instance seed, so one master seed
reproduces a whole grid. Seeds, versions and the SHA-256 of each file go to a manifest CSV.
"""
from __future__ import annotations

import csv
import hashlib
import os
from dataclasses import dataclass
from datetime import datetime

import numpy as np

# Bump whenever the sampling procedure changes (different output for the same seed).
GENERATOR_VERSION = "2.1"  # 2.1: master and per-instance seeds are large primes

MANIFEST_FIELDS = [
    "timestamp", "instance", "rows", "cols", "density", "master_seed", "seed",
    "generator_version", "numpy_version", "repaired_cols", "repaired_rows", "nnz", "sha256",
]


@dataclass
class Generated:
    rows: list[np.ndarray]      # sorted 0-based column indices of each row
    n_rows: int
    n_cols: int
    repaired_cols: int          # empty columns that received a 1
    repaired_rows: int          # empty rows that received a 1

    @property
    def nnz(self) -> int:
        return int(sum(len(r) for r in self.rows))


_MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)  # deterministic for n < 3.3e24


def is_prime(n: int) -> bool:
    """Deterministic Miller-Rabin (exact for every n < 3.3e24, so for all 64-bit seeds)."""
    if n < 2:
        return False
    for p in _MR_BASES:
        if n % p == 0:
            return n == p
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in _MR_BASES:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def next_prime(n: int) -> int:
    """Smallest prime >= n."""
    n = max(n, 2)
    if n > 2 and n % 2 == 0:
        n += 1
    while not is_prime(n):
        n += 1 if n == 2 else 2
    return n


def random_master_seed() -> int:
    """A fresh large prime (62 bits) from OS entropy, for when the user gives no seed."""
    import secrets
    return next_prime((1 << 61) | secrets.randbits(61))


def require_prime_seed(seed: int) -> int:
    if not is_prime(seed) or seed < (1 << 31):
        raise ValueError(f"seed {seed} must be a large prime (>= 2^31)")
    return seed


def derive_seed(master_seed: int, rows: int, cols: int, density: float) -> int:
    """Deterministic per-instance seed: a large prime (in [2^61, 2^62)) derived from
    (master_seed, rows, cols, density).

    Density enters as an integer number of parts per million so that float formatting
    cannot change the seed.
    """
    ppm = int(round(density * 1_000_000))
    ss = np.random.SeedSequence([int(master_seed), rows, cols, ppm])
    raw = int(ss.generate_state(1, dtype=np.uint64)[0]) >> 3        # 61 bits
    return next_prime((1 << 61) | raw)


def instance_name(rows: int, cols: int, density: float) -> str:
    """``cbm_{rows}_{cols}_d{pct}`` with the density as a percentage (2.5 % -> ``d2.5``)."""
    pct = round(density * 100, 6)
    pct_s = str(int(pct)) if pct == int(pct) else f"{pct:g}"
    return f"cbm_{rows}_{cols}_d{pct_s}"


def generate_instance(rows: int, cols: int, density: float, seed: int) -> Generated:
    if rows < 1 or cols < 1:
        raise ValueError("rows and cols must be >= 1")
    if not (0 < density < 1):
        raise ValueError("density must be in (0, 1)")
    rng = np.random.default_rng(seed)

    # 1) Bernoulli(p) matrix, sampled row by row: |row| ~ Binomial(cols, p), then a uniform
    #    subset of that size. Equivalent to i.i.d. entries, but O(nnz) memory.
    sizes = rng.binomial(cols, density, size=rows)
    data = [np.sort(rng.choice(cols, size=int(k), replace=False)).astype(np.int64)
            for k in sizes]

    # 2) Columns first: every empty column gets a single 1 in a uniform random row.
    degree = np.zeros(cols, dtype=np.int64)
    for r in data:
        degree[r] += 1
    empty_cols = np.flatnonzero(degree == 0)
    if len(empty_cols):
        targets = rng.integers(0, rows, size=len(empty_cols))
        add: dict[int, list[int]] = {}
        for c, r in zip(empty_cols.tolist(), targets.tolist()):
            add.setdefault(r, []).append(c)
        for r, cs in add.items():
            data[r] = np.sort(np.concatenate([data[r], np.array(cs, dtype=np.int64)]))

    # 3) Rows second: an empty row gets a single 1 in a uniform random column. This cannot
    #    empty any column.
    empty_rows = [i for i, r in enumerate(data) if len(r) == 0]
    if empty_rows:
        picks = rng.integers(0, cols, size=len(empty_rows))
        for i, c in zip(empty_rows, picks.tolist()):
            data[i] = np.array([c], dtype=np.int64)

    return Generated(data, rows, cols, len(empty_cols), len(empty_rows))


def write_instance(path: str, gen: Generated) -> str:
    """Write in the repository format (``R C`` then ``k c1 .. ck`` per row, 1-based).

    Written to a temporary file and renamed, so an interrupted run leaves no truncated
    instance. Returns the SHA-256 of the file.
    """
    # Hidden temporary name: the runner skips dot-files, so an interrupted write is never
    # mistaken for an instance.
    tmp = os.path.join(os.path.dirname(path), "." + os.path.basename(path) + ".tmp")
    with open(tmp, "w") as f:
        f.write(f"{gen.n_rows} {gen.n_cols}\n")
        for r in gen.rows:
            f.write(str(len(r)))
            f.write(" " + " ".join(map(str, (r + 1).tolist())) + "\n")
    os.replace(tmp, path)
    return file_sha256(path)


def file_sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_matrix_rows(path: str) -> tuple[int, int, list[list[int]]]:
    """Parse an instance (CBM format; also the cost-less SCP files). 1-based indices."""
    with open(path) as f:
        tokens = f.read().split()
    n_rows, n_cols = int(tokens[0]), int(tokens[1])
    pos, rows = 2, []
    for _ in range(n_rows):
        k = int(tokens[pos])
        rows.append([int(x) for x in tokens[pos + 1:pos + 1 + k]])
        pos += 1 + k
    if pos != len(tokens):
        raise ValueError(f"{path}: {len(tokens) - pos} trailing tokens")
    return n_rows, n_cols, rows


@dataclass
class Report:
    n_rows: int
    n_cols: int
    nnz: int
    empty_rows: int
    empty_cols: int
    single_one_rows: int
    single_one_cols: int
    duplicate_rows: int
    density: float


def validate_instance(path: str, *, rows: int | None = None, cols: int | None = None,
                      density: float | None = None, sigmas: float = 6.0) -> Report:
    """Check the structural invariants; raise ``ValueError`` on any violation.

    Hard invariants: header matches, ``k == len(row)``, indices in [1, C] and strictly
    increasing (so no duplicates), every row has >= 1 one, every column has >= 1 one.
    With ``density`` it also checks nnz within ``sigmas`` standard deviations of the expected
    value (Bernoulli mass plus expected repairs; repairs only ever add ones).
    """
    n_rows, n_cols, data = read_matrix_rows(path)
    if rows is not None and n_rows != rows or cols is not None and n_cols != cols:
        raise ValueError(f"{path}: header {n_rows}x{n_cols} != expected {rows}x{cols}")
    degree = np.zeros(n_cols, dtype=np.int64)
    seen = set()
    for i, r in enumerate(data):
        if not r:
            raise ValueError(f"{path}: row {i + 1} is empty")
        if r[0] < 1 or r[-1] > n_cols or any(b <= a for a, b in zip(r, r[1:])):
            raise ValueError(f"{path}: row {i + 1} has out-of-range, repeated or unsorted indices")
        degree[np.array(r) - 1] += 1
        seen.add(tuple(r))
    if (degree == 0).any():
        raise ValueError(f"{path}: {(degree == 0).sum()} empty column(s)")
    nnz = int(degree.sum())
    d = nnz / (n_rows * n_cols)
    if density is not None:
        # E[nnz] = Bernoulli mass + expected column repairs + expected row repairs.
        exp_nnz = (n_rows * n_cols * density + n_cols * (1 - density) ** n_rows
                   + n_rows * (1 - density) ** n_cols)
        sd = (n_rows * n_cols * density * (1 - density)) ** 0.5
        if abs(nnz - exp_nnz) > sigmas * sd:
            raise ValueError(f"{path}: nnz {nnz} is more than {sigmas} sd from the expected "
                             f"{exp_nnz:.0f} for density {density}")
    return Report(n_rows, n_cols, nnz, 0, 0,
                  sum(len(r) == 1 for r in data), int((degree == 1).sum()),
                  n_rows - len(seen), d)


def generate_grid(out_dir: str, manifest_path: str, rows_list, cols_list, density_list,
                  master_seed: int, overwrite: bool = False) -> list[dict]:
    """Generate every (rows, cols, density) combination, validate it and log it.

    The manifest is opened in append mode and flushed per instance, so an interrupted run
    still records all instances already written. If an instance is regenerated, the last
    manifest row wins.
    """
    require_prime_seed(master_seed)
    os.makedirs(out_dir, exist_ok=True)
    new_log = not os.path.exists(manifest_path) or os.path.getsize(manifest_path) == 0
    entries = []
    with open(manifest_path, "a", newline="") as mf:
        log = csv.DictWriter(mf, fieldnames=MANIFEST_FIELDS)
        if new_log:
            log.writeheader()
        for r in rows_list:
            for c in cols_list:
                for d in density_list:
                    name = instance_name(r, c, d)
                    path = os.path.join(out_dir, name)
                    if os.path.exists(path) and not overwrite:
                        print(f"skip {name} (exists)")
                        continue
                    seed = derive_seed(master_seed, r, c, d)
                    print(f"Generating {name} (master_seed={master_seed}, seed={seed})...")
                    gen = generate_instance(r, c, d, seed)
                    sha = write_instance(path, gen)
                    validate_instance(path, rows=r, cols=c, density=d)
                    row = {
                        "timestamp": datetime.now().isoformat(timespec="seconds"),
                        "instance": name, "rows": r, "cols": c, "density": d,
                        "master_seed": master_seed, "seed": seed,
                        "generator_version": GENERATOR_VERSION,
                        "numpy_version": np.__version__,
                        "repaired_cols": gen.repaired_cols,
                        "repaired_rows": gen.repaired_rows,
                        "nnz": gen.nnz, "sha256": sha,
                    }
                    log.writerow(row)
                    mf.flush()
                    entries.append(row)
    return entries
