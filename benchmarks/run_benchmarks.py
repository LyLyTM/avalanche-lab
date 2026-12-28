"""Print the 10 exact census tables. Run: python3 benchmarks/run_benchmarks.py"""

import os
import sys
import time
from fractions import Fraction

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from avalanche_lab.core import (  # noqa: E402
    table_duration,
    table_immunisation,
    table_pair_importance,
    table_participation,
    table_prototypes,
    table_regime_sign_flips,
    table_size_distribution,
    table_spearman_landscape,
    table_top1_agreement,
    table_two_seed_synergy,
    table_weighted_cycle,
)


def fmt(fr):
    if fr is None:
        return "-"
    if isinstance(fr, Fraction):
        return f"{fr} (~{float(fr):.4f})"
    return str(fr)


def main():
    t0 = time.time()

    print("== 1. Avalanche size distribution (1024 graphs x 5 seeds) ==")
    for name, dist in table_size_distribution().items():
        total = sum(dist.values())
        mean = Fraction(sum(k * v for k, v in dist.items()), total)
        print(name, dict(sorted(dist.items())), "mean", fmt(mean))

    print("\n== 2. Spearman landscape: centrality vs avalanche size (per graph) ==")
    for (regime, cent), row in table_spearman_landscape().items():
        print(regime, cent, row, "mean_rho2", fmt(row["mean_rho2"]))

    print("\n== 3. Top-1 agreement with dynamical top set (of 1024 graphs) ==")
    for (regime, cent), row in table_top1_agreement().items():
        print(regime, cent, row)

    print("\n== 4. Joint (size, duration) ==")
    for name, joint in table_duration().items():
        print(name, dict(sorted(joint.items())))

    print("\n== 5. Prototype networks ==")
    for name, row in table_prototypes().items():
        print(name, {k: [str(x) for x in v] for k, v in row.items()})

    print("\n== 6. Two-seed synergy ==")
    for name, row in table_two_seed_synergy().items():
        print(name, row, "mean_gain", fmt(row["mean_gain"]))

    print("\n== 7. Immunisation: largest remaining avalanche after removal ==")
    for name, row in table_immunisation().items():
        print(name, {k: fmt(v) for k, v in row["mean_remaining"].items()},
              row["wins"])

    print("\n== 8. Degree-correlation sign flips between regimes ==")
    for key, row in table_regime_sign_flips().items():
        print(key, row)

    print("\n== 9. Weighted cycle5, weights {1,2}, strength vs avalanche ==")
    for threshold, row in table_weighted_cycle().items():
        print("T=", threshold, row)

    print("\n== 10. Pair-seed importance at abs2 vs centrality ==")
    for name, row in table_pair_importance().items():
        print(name, row)

    print("\n== 11. Participation probability by node degree ==")
    for name, row in table_participation().items():
        print(name, {d: fmt(p) for d, p in row.items()})

    print(f"\nTotal: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
