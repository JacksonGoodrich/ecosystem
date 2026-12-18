"""Project 4 demo: oracle case 17 through worst case, RSS and Monte Carlo.

Spec: docs/specs/project-04-tolerance-stackup.md, Part C. Not tested; run by hand
from the repo root:
    C:\\Users\\jacks\\anaconda3\\envs\\ecosystem\\python.exe studies\\project-04-stackup-demo.py

Prints a comparison table in mm and saves the histogram to
outputs/project-04/case17_histogram.png (outputs/ is git-ignored).

Case 17: gap = A - B - C, limits 0.50 to 0.80 mm (case 19).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
# No packaging yet (pyproject.toml only configures pytest), so put src on the path.
sys.path.insert(0, str(REPO / "src"))

from ecosystem.tolerances import Contributor, rss, worst_case  # noqa: E402
from ecosystem.tolerances_mc import monte_carlo  # noqa: E402
from ecosystem.tolerances_plot import plot_stack_histogram  # noqa: E402
from ecosystem.units import Q_  # noqa: E402

N_SAMPLES = 200_000
SEED = 20261216
LOWER = Q_(0.50, "mm")
UPPER = Q_(0.80, "mm")


def mm(x):
    return Q_(x, "mm")


def to_mm(q) -> float:
    return q.to("mm").magnitude


def main() -> None:
    parts = [
        Contributor("A housing", mm(50.00), mm(0.20), mm(0.00), +1),
        Contributor("B spacer", mm(20.00), mm(0.05), mm(-0.10), -1),
        Contributor.symmetric("C bearing", mm(29.50), mm(0.10), -1),
    ]
    limits = dict(lower_limit=LOWER, upper_limit=UPPER)
    wc = worst_case(parts, **limits)
    rs = rss(parts, **limits)
    mc = monte_carlo(parts, n_samples=N_SAMPLES, seed=SEED, keep_samples=True, **limits)

    print(f"Case 17 gap stack, limits {to_mm(LOWER):.3f} to {to_mm(UPPER):.3f} mm")
    print(f"Monte Carlo: n = {N_SAMPLES:,}, seed {SEED}, NumPy {np.__version__}\n")
    print(f"{'Method':<12}{'mean':>9}{'low':>9}{'high':>9}{'sigma':>9}   out of spec")
    print(f"{'Worst case':<12}{to_mm(wc.mean):9.4f}{to_mm(wc.minimum):9.4f}"
          f"{to_mm(wc.maximum):9.4f}{'':>9}   passes = {wc.passes}")
    print(f"{'RSS':<12}{to_mm(rs.mean):9.4f}{to_mm(rs.minimum):9.4f}"
          f"{to_mm(rs.maximum):9.4f}{to_mm(rs.sigma):9.5f}   {rs.fraction_out:.4%}")
    ci_lo, ci_hi = mc.fraction_out_ci
    print(f"{'Monte Carlo':<12}{to_mm(mc.mean):9.4f}{to_mm(mc.p_low):9.4f}"
          f"{to_mm(mc.p_high):9.4f}{to_mm(mc.std):9.5f}   {mc.fraction_out:.4%} "
          f"(95% {ci_lo:.4%} to {ci_hi:.4%})")
    print("\nlow/high: worst-case limits, RSS mean -/+ half band, "
          "MC 0.135/99.865 percentiles.")
    print(f"MC sampling error: se_mean {to_mm(mc.se_mean) * 1e3:.3f} um, "
          f"se_std {to_mm(mc.se_std) * 1e3:.3f} um.")

    out_dir = REPO / "outputs" / "project-04"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "case17_histogram.png"
    fig = plot_stack_histogram(mc, rss_result=rs, **limits)
    fig.savefig(out_path, dpi=150)
    print(f"\nHistogram saved to {out_path}")


if __name__ == "__main__":
    main()
