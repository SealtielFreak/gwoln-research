"""Plot GWOLN power-logarithmic decay schedule vs. canonical GWO linear decay."""

import argparse
import numpy as np
import matplotlib.pyplot as plt

from plot_style import apply_science_style, save_svg


def compute_schedules(max_epoch: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute epoch array, GWOLN 'a', and canonical GWO 'a'."""
    epochs = np.arange(1, max_epoch + 1, dtype=float)
    t_gwoln = (epochs / max_epoch) ** np.log(np.maximum(epochs, 2.0))
    a_gwoln = 2.0 * (1.0 - t_gwoln)
    a_gwo = 2.0 * (1.0 - epochs / max_epoch)
    return epochs, a_gwoln, a_gwo


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot GWOLN vs GWO parameter schedule (SVG).")
    parser.add_argument("--max-epoch", type=int, default=1000, help="Maximum epochs (default: 1000).")
    parser.add_argument("--out", default="figures/gwoln_schedule.svg", help="Output SVG path.")
    parser.add_argument("--no-latex", action="store_true", help="Disable TeX text rendering.")
    args = parser.parse_args()

    apply_science_style(use_latex=not args.no_latex)
    epochs, a_gwoln, a_gwo = compute_schedules(args.max_epoch)

    fig, ax = plt.subplots()
    ax.plot(epochs, a_gwo, linestyle="--", label=r"Canonical GWO: $a = 2(1 - t/T)$")
    ax.plot(epochs, a_gwoln, linestyle="-", label=r"GWOLN: $a = 2(1 - (t/T)^{\ln t})$")
    ax.axhline(1.0, linestyle=":", linewidth=0.8, color="gray", label=r"Transition ($a = 1$)")

    ax.set_xlabel("Iteration ($t$)")
    ax.set_ylabel("Control Parameter ($a$)")
    ax.set_xlim(1, args.max_epoch)
    ax.set_ylim(0.0, 2.05)
    ax.legend(loc="upper right", frameon=True)

    out_path = save_svg(fig, args.out)
    print(f"Saved: {out_path}")


if __name__ == "__main__":
    main()
