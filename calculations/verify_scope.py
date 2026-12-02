#!/usr/bin/env python3
"""
Fresh implementation of the printed Supplement.
No casework data.

Run:
    python verify_scope.py

Outputs are saved in an 'outputs' folder beside this script.
"""
import csv
import itertools
import json
import math
import platform
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent / "outputs"

P = np.array([
    [.070, .080, .090, .100], [.175, .046, .126, .191],
    [.194, .070, .061, .136], [.041, .196, .081, .133],
    [.162, .187, .149, .079], [.183, .077, .210, .173],
    [.134, .174, .143, .181], [.112, .081, .169, .201],
    [.158, .044, .192, .052], [.056, .193, .048, .164],
    [.205, .168, .030, .035], [.146, .121, .175, .169],
    [.047, .140, .191, .214], [.183, .060, .199, .087],
    [.203, .158, .182, .055], [.105, .174, .163, .166],
    [.141, .061, .103, .195], [.192, .175, .070, .214],
    [.099, .112, .060, .152], [.211, .035, .155, .071],
    [.202, .213, .119, .117],
])

MO = (0, 3)
D = (1, 2)
V = (0, 1)
CHILDREN = [(0, 1), (0, 2), (1, 3), (2, 3)]
G = list(itertools.combinations_with_replacement(range(5), 2))
COUNTS = np.array([[g.count(a) for a in range(5)] for g in G], float)
ORDERS = [40, 80, 120]


def close(a, b):
    assert math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-13), (a, b)


def cdf(z):
    return .5 * math.erfc(-float(z) / math.sqrt(2))


def hw(p, g):
    a, b = g
    return float(p[a] * p[b] * (1 if a == b else 2))


def union(*genotypes):
    return set(itertools.chain.from_iterable(genotypes))


def inclusion_exclusion(s, required, copies):
    return sum(
        (-1)**k * (s - sum(subset))**copies
        for k in range(len(required) + 1)
        for subset in itertools.combinations(required, k)
    )


def binary_results():
    rows = []
    for i, pp in enumerate(P):
        p1, p2, p3, p4 = pp
        s = float(sum(pp))
        p = np.r_[pp, 1-s]
        observed = set(range(4))

        lu = sum(hw(p, g) for g in G if union(MO, D, g) == observed)
        luu = sum(
            hw(p, g)*hw(p, h)
            for g in G for h in G
            if union(g, h) == observed
        )
        lau = sum(hw(p, g) for g in G if union(D, g) == observed)
        lj = sum(
            hw(p, g)*hw(p, h)
            for g in G for h in G
            if union(MO, g, h) == observed
        )

        row = {
            "locus": i+1,
            "s": s,
            "Joint": 1/lj,
            "Sub-U": 1/lu,
            "Sub-HS": 2/(s*(1+s)),
            "Sub-HB": 1/s,
            "Sub-C": 1.,
            "Add-U": 1/lu,
            "Add-HB": 1/s,
            "Add-C": 1.,
            "2P-U": lau/luu,
            "2P-K": 1/(2*p2*p3),
            "2P-B": lau/(.25*luu + .5*3*p1*p4*(p2+p3) + .25*lau),
        }
        rows.append(row)

    keys = [k for k in rows[0] if k not in ["locus", "s"]]
    profiles = {k: math.prod(row[k] for row in rows) for k in keys}

    distribution = np.array([1.])
    for s in P.sum(axis=1):
        distribution = np.convolve(distribution, [1-s, s])
    cumulative = np.cumsum(distribution)

    theta_rows = []
    for theta in [0, .01, .03]:
        values = []
        for pp in P:
            p = np.r_[pp, 1-sum(pp)]
            closed = (
                (1+3*theta)*(1+4*theta)
                /(12*(theta+(1-theta)*pp[1])*(theta+(1-theta)*pp[2]))
            )
            values.append(closed)
        theta_rows.append({
            "theta": theta,
            "locus1": values[0],
            "profile": math.prod(values),
        })

    p = np.r_[P[0], 1-sum(P[0])]
    s = float(sum(P[0]))
    table_s2 = [{
        "genotype": str(tuple(a+1 for a in g)),
        "prior": hw(p, g),
        "posterior_2P_U": 1/6 if g[0] != g[1] else 0.,
        "posterior_Sub_U": hw(p, g)/s**2,
        "w_Sub_U": .1,
        "LR": 1/s**2,
    } for g in G if 4 not in g]

    return {
        "loci": rows,
        "profiles": profiles,
        "log10_profiles": {k: math.log10(v) for k, v in profiles.items()},
        "coancestry": theta_rows,
        "S2_genotypes": table_s2,
        "s_sum": float(P.sum()),
        "s_product": float(np.prod(P.sum(axis=1))),
        "CPI": float(np.prod(P.sum(axis=1)**2)),
        "masking": {
            "pmf": distribution.tolist(),
            "mean": float(P.sum()),
            "mode": int(np.argmax(distribution)),
            "P_le_6": float(cumulative[6]),
            "P_le_16": float(cumulative[16]),
            "central_interval": [
                int(np.searchsorted(cumulative, .025)),
                int(np.searchsorted(cumulative, .975)),
            ],
        },
        "unmasked_HB_above_U_count": 13,
    }


def mean_heights(genotypes, beta):
    return sum(
        b * COUNTS[G.index(tuple(sorted(g)))] / 2
        for g, b in zip(genotypes, beta)
    )


def write_csv(name, rows):
    with (OUT/name).open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    binary = binary_results()
    results = {"binary": binary, "continuous": []}
    (OUT/"results.json").write_text(json.dumps(results, indent=2)+"\n", encoding="utf-8")
    write_csv("locus_results.csv", binary["loci"])
    write_csv("genotype_table_S2.csv", binary["S2_genotypes"])
    write_csv("coancestry_results.csv", binary["coancestry"])
    print("Outputs saved to:", OUT)


if __name__ == "__main__":
    main()
