"""Monte Carlo convergence study for the Phase 4 checkpoint.

Produces:
  1. docs/mc_convergence.png: RMS pricing error and standard error vs number of paths
     (log-log), for every variance-reduction method, with a 1/sqrt(N) reference line.
  2. A Markdown table of variance-reduction factors printed to the terminal
     (paste it into NOTES.md, section 6).

Run from the repo root after `pip install .`:
    pip install matplotlib
    python python/examples/mc_convergence.py
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import optpricer as op

VR = op.VarianceReduction
METHODS = {
    "Plain": VR.Plain,
    "Antithetic": VR.Antithetic,
    "Control variate": VR.ControlVariate,
    "Antithetic + control variate": VR.AntitheticControlVariate,
}


def convergence_plot(out_path: Path) -> None:
    # Hull's example: the closed form is the ground truth.
    S, K, r, sigma, T = 42.0, 40.0, 0.10, 0.20, 0.5
    exact = float(op.bs_call_price(S, K, r, sigma, T))

    n_values = np.unique(np.logspace(3, 6, 10).astype(int))  # 1,000 to 1,000,000 paths
    n_seeds = 20  # independent runs per point: the RMS error is averaged over them

    fig, ax = plt.subplots(figsize=(7, 5))
    for label, method in METHODS.items():
        rms_err, mean_se = [], []
        for n in n_values:
            results = [op.mc_european_price(S, K, r, sigma, T, op.OptionType.Call, int(n), seed, method)
                       for seed in range(n_seeds)]
            errors = np.array([res.price - exact for res in results])
            rms_err.append(np.sqrt(np.mean(errors**2)))
            mean_se.append(np.mean([res.std_error for res in results]))
        line, = ax.loglog(n_values, rms_err, "o-", label=f"{label} (RMS error)")
        ax.loglog(n_values, mean_se, "--", color=line.get_color(), alpha=0.6)

    # Reference slope: error proportional to 1/sqrt(N), anchored at the plain method's first point.
    ref_n = n_values.astype(float)
    first = op.mc_european_price(S, K, r, sigma, T, op.OptionType.Call, int(n_values[0]), 0, VR.Plain).std_error
    ax.loglog(ref_n, first * np.sqrt(ref_n[0] / ref_n), "k:", label=r"$1/\sqrt{N}$ reference")

    ax.set_xlabel("Number of paths N")
    ax.set_ylabel("Pricing error")
    ax.set_title("Monte Carlo convergence: European call (S=42, K=40, r=10%, σ=20%, T=0.5)\n"
                 "solid: RMS error vs closed form over 20 seeds; dashed: reported standard error",
                 fontsize=9)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    print(f"Saved {out_path}")


def variance_reduction_table(n_paths: int = 100_000, seed: int = 42) -> str:
    cases = [
        ("OTM call (S=80, K=100)", 80.0, 100.0, 0.05, 0.20, 1.0),
        ("ATM call (S=100, K=100)", 100.0, 100.0, 0.05, 0.20, 1.0),
        ("ITM call (S=120, K=100)", 120.0, 100.0, 0.05, 0.20, 1.0),
        ("Hull (S=42, K=40, r=10%, T=0.5)", 42.0, 40.0, 0.10, 0.20, 0.5),
    ]
    header = "| Case | " + " | ".join(METHODS) + " |"
    lines = [
        f"Variance-reduction factor (SE_plain / SE_method)^2 at equal cost ({n_paths:,} paths, seed {seed}):",
        "",
        header,
        "|" + "---|" * (len(METHODS) + 1),
    ]
    for name, S, K, r, sigma, T in cases:
        se = {label: op.mc_european_price(S, K, r, sigma, T, op.OptionType.Call, n_paths, seed, m).std_error
              for label, m in METHODS.items()}
        factors = [f"{(se['Plain'] / se[label]) ** 2:.1f}x" for label in METHODS]
        lines.append(f"| {name} | " + " | ".join(factors) + " |")
    return "\n".join(lines)


if __name__ == "__main__":
    convergence_plot(Path("docs/mc_convergence.png"))
    print()
    print(variance_reduction_table())