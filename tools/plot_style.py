"""Shared SciencePlots styling and SVG export helpers for GWOLN Research."""

from pathlib import Path
import matplotlib
import matplotlib.pyplot as plt
import scienceplots  # noqa: F401  (registers 'science' and 'ieee' styles)


def apply_science_style(use_latex: bool = True, svg_fonttype: str = "path") -> None:
    """Apply garrettj403/SciencePlots IEEE theme with SVG-safe defaults.

    Parameters
    ----------
    use_latex : bool, default=True
        Use full LaTeX typography ('science', 'ieee'). Falls back to 'no-latex'
        if TeX is unavailable or disabled.
    svg_fonttype : {'path', 'none'}, default='path'
        'path' converts glyphs to vector paths for identical cross-platform rendering;
        'none' keeps editable text nodes in SVG.
    """
    styles = ["science", "ieee"] if use_latex else ["science", "ieee", "no-latex"]
    try:
        plt.style.use(styles)
    except OSError:
        plt.style.use(["science", "ieee", "no-latex"])

    matplotlib.rcParams["svg.fonttype"] = svg_fonttype
    matplotlib.rcParams["axes.grid"] = True
    matplotlib.rcParams["grid.alpha"] = 0.3
    matplotlib.rcParams["grid.linestyle"] = "--"


def save_svg(fig: plt.Figure, output_path: str | Path) -> Path:
    """Save figure as a tight-bounded SVG vector file."""
    path = Path(output_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix.lower() != ".svg":
        path = path.with_suffix(".svg")
    fig.savefig(path, format="svg", bbox_inches="tight")
    plt.close(fig)
    return path
