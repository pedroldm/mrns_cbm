"""Audit of the literature instances (a1-i5, scpa1-scph5) against the generative model.

Usage: python src/instance_generator/audit_literature_instances.py [instances_dir]

For each group prints structural properties (empty rows/columns, degree-1 rows/columns,
density) and chi-square goodness-of-fit of the column degrees against Binomial(R, p) with
the P(0) mass moved to 1 (repair), and of the row lengths against Binomial(C, p).
Variance/Binomial ratios close to 1 confirm the dispersion even where the chi-square is
inflated by the huge sample (scpg/scph pool 50 000 columns: tiny mean shifts become significant).
Also exposes ``degree_chi2`` for tests and the generator notebook.
"""
from __future__ import annotations

import math
import os
import sys
from collections import Counter

from instance_generator import read_matrix_rows

# group -> (nominal density, instance name prefix)
GROUPS = {**{g: p for g, p in zip("abcdefghi", [.02, .05, .10] * 3)},
          **{f"scp{g}": p for g, p in zip("abcdgh", [.02, .05, .02, .05, .02, .05])}}


def _binom_pmf(n: int, p: float, k: int) -> float:
    return math.exp(math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
                    + k * math.log(p) + (n - k) * math.log1p(-p))


def _chi2_sf(x: float, df: int) -> float:
    """Wilson-Hilferty approximation of the chi-square survival function."""
    if df <= 0:
        return float("nan")
    z = ((x / df) ** (1 / 3) - (1 - 2 / (9 * df))) / math.sqrt(2 / (9 * df))
    return 0.5 * math.erfc(z / math.sqrt(2))


def degree_chi2(observed: Counter, n: int, p: float, total: int, zero_to_one: bool):
    """Chi-square of observed degree counts vs Binomial(n, p). Bins with expected < 5 are
    merged left to right. Returns (chi2, df, approx p-value)."""
    exp = {k: total * _binom_pmf(n, p, k) for k in range(n + 1)}
    if zero_to_one:
        exp[1] += exp[0]
        exp[0] = 0.0
    bins, cur = [], [0.0, 0]
    for k in range(n + 1):
        cur[0] += exp[k]
        cur[1] += observed.get(k, 0)
        if cur[0] >= 5:
            bins.append(tuple(cur))
            cur = [0.0, 0]
    if cur[0] > 0 or cur[1] > 0:
        if bins:
            bins[-1] = (bins[-1][0] + cur[0], bins[-1][1] + cur[1])
        else:
            bins.append(tuple(cur))
    chi = sum((o - e) ** 2 / e for e, o in bins if e > 0)
    df = len(bins) - 1
    return chi, df, _chi2_sf(chi, df)


def _var(xs) -> float:
    m = sum(xs) / len(xs)
    return sum((x - m) ** 2 for x in xs) / len(xs)


def audit_group(inst_dir: str, group: str, p: float):
    col_obs, row_obs = Counter(), Counter()
    col_all, row_all = [], []
    n_cols_tot = n_rows_tot = nnz = ec = er = r1 = c1 = 0
    for k in range(1, 6):
        R, C, data = read_matrix_rows(os.path.join(inst_dir, f"{group}{k}"))
        deg = Counter(c for r in data for c in r)
        for c in range(1, C + 1):
            col_obs[deg[c]] += 1
            col_all.append(deg[c])
        for r in data:
            row_obs[len(r)] += 1
            row_all.append(len(r))
        n_cols_tot += C; n_rows_tot += R
        nnz += sum(len(r) for r in data)
        er += sum(len(r) == 0 for r in data)
        ec += sum(deg[c] == 0 for c in range(1, C + 1))
        r1 += sum(len(r) == 1 for r in data)
        c1 += sum(deg[c] == 1 for c in range(1, C + 1))
    return dict(R=R, C=C, density=nnz / (5 * R * C), empty_rows=er, empty_cols=ec,
                rows_deg1=r1, cols_deg1=c1,
                col_var_ratio=_var(col_all) / (R * p * (1 - p)),
                row_var_ratio=_var(row_all) / (C * p * (1 - p)),
                col_chi2=degree_chi2(col_obs, R, p, n_cols_tot, True),
                row_chi2=degree_chi2(row_obs, C, p, n_rows_tot, True))


def main(inst_dir: str) -> None:
    print(f"{'group':6} {'RxC':>10} {'dens':>6} {'emptyR':>6} {'emptyC':>6} {'r=1':>5} {'c=1':>6}"
          f"  col chi2/df (p)        row chi2/df (p)    var/Binom col,row")
    for g, p in GROUPS.items():
        a = audit_group(inst_dir, g, p)
        cc, rr = a["col_chi2"], a["row_chi2"]
        print(f"{g:6} {a['R']}x{a['C']:>5} {a['density']:6.4f} {a['empty_rows']:6d} "
              f"{a['empty_cols']:6d} {a['rows_deg1']:5d} {a['cols_deg1']:6d}  "
              f"{cc[0]:6.1f}/{cc[1]:<3d} ({cc[2]:.2f})   {rr[0]:6.1f}/{rr[1]:<3d} ({rr[2]:.2f})   "
              f"{a['col_var_ratio']:.2f} {a['row_var_ratio']:.2f}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else
         os.path.join(os.path.dirname(__file__), "..", "..", "instances"))
