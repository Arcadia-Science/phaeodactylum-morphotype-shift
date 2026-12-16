"""pubfig: helpers for Arcadia pub figures on The Stacks, built on arcadia-pycolor.

Every helper draws on a Matplotlib Axes you pass in; nothing here hides plt calls
you can't see. Requires arcadia-pycolor >= 0.8 (tested with 0.8.0, Matplotlib 3.11).
"""

from __future__ import annotations
from collections.abc import Iterable, Sequence
from pathlib import Path

import arcadia_pycolor as apc
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

# One style-guide pixel in inches. apc sets figure.dpi = 72, so 1 pt == 1 artboard px.
PX = 1 / 72
ARTBOARD_PX = {"full_wide": 1000, "float": 650, "half_square": 490}

# Text roles from the 2026 Arcadia Style Guide ("Text styles" page).
PANEL_LETTER = dict(fontsize=38, fontweight="regular", color=str(apc.chateau))
ANNOTATION = dict(fontsize=15, fontweight="ultralight", color=str(apc.charcoal))
NUMBER_NOTE = dict(
    fontfamily="Atkinson Hyperlegible Mono",
    fontsize=14.5,
    color=str(apc.charcoal),
)

MINUS = "−"


# --------------------------------------------------------------------------- setup


def setup(screen_dpi: int = 144, font_dirpath: str | None = None) -> None:
    """apc.mpl.setup() plus two fixes seen in pub repos.

    - Keep 72 dpi as the layout unit (1 pt = 1 artboard px) but draw inline previews
      at `screen_dpi` so they are not soft.
    - Stop Jupyter's inline backend from cropping to "tight", which silently rescales
      a 1000 px panel into something else.
    """
    apc.mpl.setup(font_dirpath=font_dirpath)
    plt.rcParams["figure.dpi"] = screen_dpi
    plt.rcParams["axes.unicode_minus"] = True  # true minus sign on ticks
    if getattr(apc.mpl, "_is_arcadia_font_set_available", lambda: False)():
        plt.rcParams["mathtext.fontset"] = "custom"
        plt.rcParams["mathtext.rm"] = "Atkinson Hyperlegible Next"
        plt.rcParams["mathtext.it"] = "Atkinson Hyperlegible Next:italic"
        plt.rcParams["mathtext.bf"] = "Atkinson Hyperlegible Next:bold"
        plt.rcParams["mathtext.sf"] = "Atkinson Hyperlegible Next"
        plt.rcParams["mathtext.tt"] = "Atkinson Hyperlegible Mono"
    try:  # only inside IPython
        from IPython import get_ipython

        ip = get_ipython()
        if ip is not None:
            ip.run_line_magic("config", 'InlineBackend.print_figure_kwargs = {"bbox_inches": None}')
    except Exception:
        pass


def figure(
    size: str = "float",
    height_px: float | None = None,
    nrows: int = 1,
    ncols: int = 1,
    **subplots_kw,
) -> tuple[Figure, np.ndarray | Axes]:
    """Figure sized to an Arcadia artboard width (1000, 650, or 490 px).

    height_px defaults to the apc panel height (420 px, or 490 for half_square).
    Uses constrained layout so labels never clip.
    """
    w = ARTBOARD_PX[size]
    h = height_px if height_px is not None else (490 if size == "half_square" else 420)
    subplots_kw.setdefault("layout", "constrained")
    return plt.subplots(nrows, ncols, figsize=(w * PX, h * PX), **subplots_kw)


# --------------------------------------------------------------------------- labels


def panel_letter(ax: Axes, letter: str, dx: float = -46, dy: float = 12) -> None:
    """Panel letter (A, B, ...) above the top-left corner: Next Regular 38 pt, chateau.

    Offsets are in points from the axes corner.
    """
    ax.annotate(
        letter,
        xy=(0, 1),
        xycoords="axes fraction",
        xytext=(dx, dy),
        textcoords="offset points",
        ha="left",
        va="bottom",
        annotation_clip=False,
        **PANEL_LETTER,
    )


def key(ax: Axes, handles: Sequence, title: str | None = None, **kw):
    """Frameless key (legend), styled per the guide.

    Call apc.mpl.style_plot(ax, ...) BEFORE this. style_plot re-styles any legend it
    finds and adds the chateau title rule a second time if the legend already exists.
    """
    kw.setdefault("frameon", False)
    kw.setdefault("loc", "upper left")
    kw.setdefault("bbox_to_anchor", (1.02, 1))
    leg = ax.legend(handles=handles, title=title, alignment="left", **kw)
    if title:
        apc.mpl.style_legend(leg)  # capitalize + 1.5 pt chateau rule under the title
    else:
        apc.mpl.capitalize_legend_text(leg)
    return leg


def swatch(color, label: str, kind: str = "patch", **kw):
    """Legend handle: kind = 'patch' (bars/areas), 'dot' (points), or 'line'."""
    if kind == "patch":
        return Patch(
            facecolor=color,
            edgecolor=kw.get("edgecolor", "none"),
            linewidth=kw.get("linewidth", 0),
            label=label,
        )
    if kind == "dot":
        return Line2D(
            [],
            [],
            marker=kw.get("marker", "o"),
            ls="none",
            color=color,
            markeredgecolor=kw.get("markeredgecolor", "none"),
            markeredgewidth=kw.get("markeredgewidth", 0),
            markersize=kw.get("ms", 8),
            label=label,
        )
    return Line2D(
        [],
        [],
        color=color,
        lw=kw.get("lw", 2),
        ls=kw.get("ls", "-"),
        label=label,
    )


def italicize(texts: Iterable, names: Iterable[str]) -> None:
    """Italicize tick or legend labels that are species or gene names."""
    name_set = set(names)
    for t in texts:
        if t.get_text().split(" (")[0] in name_set:
            t.set_fontstyle("italic")


def direct_label(ax: Axes, x: float, y: float, text: str, color=None, **kw) -> None:
    """Label a series next to its data instead of in a key. Text stays black/charcoal;
    the color goes in the mark, so pass color only for a small swatch dot.
    """
    if color is not None:
        ax.plot([x], [y], marker="o", ms=6, color=color, ls="none", clip_on=False)
        kw.setdefault("xytext", (6, 0))
    ax.annotate(
        text,
        (x, y),
        textcoords="offset points",
        xytext=kw.pop("xytext", (0, 0)),
        va="center",
        ha=kw.pop("ha", "left"),
        color=kw.pop("color_text", str(apc.charcoal)),
        **kw,
    )


def p_to_stars(p: float) -> str:
    """* p<0.05, ** p<0.01, *** p<0.001. State the test and correction in the legend."""
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""


def sig_bracket(
    ax: Axes,
    x1: float,
    x2: float,
    y: float,
    label: str,
    h: float | None = None,
    pad: float | None = None,
) -> None:
    """Bracket between two groups with a star or mono p-value label above it."""
    yspan = float(np.diff(ax.get_ylim())[0])
    h = h if h is not None else 0.02 * yspan
    pad = pad if pad is not None else 0.012 * yspan
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], color=str(apc.charcoal), lw=1, clip_on=False)
    ax.text(
        (x1 + x2) / 2,
        y + h + pad,
        label,
        ha="center",
        va="bottom",
        **NUMBER_NOTE,
    )


def ref_line(ax: Axes, value: float = 1.0, axis: str = "y", label: str | None = None) -> None:
    """Dashed reference line (null model = 1, y = x handled by identity_line, thresholds)."""
    f = ax.axhline if axis == "y" else ax.axvline
    f(value, color=str(apc.bark), lw=1, ls=(0, (4, 3)), zorder=0)
    if label:
        if axis == "y":
            ax.text(
                1.0,
                value,
                f" {label}",
                transform=ax.get_yaxis_transform(),
                va="center",
                ha="left",
                **ANNOTATION,
            )
        else:
            ax.text(
                value,
                1.0,
                label,
                transform=ax.get_xaxis_transform(),
                ha="center",
                va="bottom",
                **ANNOTATION,
            )


def identity_line(ax: Axes) -> None:
    """y = x line for parity / predicted-vs-observed scatters."""
    lo = min(ax.get_xlim()[0], ax.get_ylim()[0])
    hi = max(ax.get_xlim()[1], ax.get_ylim()[1])
    ax.plot([lo, hi], [lo, hi], color=str(apc.bark), lw=1, ls=(0, (4, 3)), zorder=0)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)


# --------------------------------------------------------------------------- recipes


def points_mean_sd(
    ax: Axes,
    groups: Sequence[tuple[str, Sequence[float], str]],
    ylabel: str,
    jitter: float = 0.13,
    point_alpha: float = 0.55,
    whisker: str = "sd",
    ylim_zero: bool = True,
) -> None:
    """Every replicate as a point, a black mean crossbar, and a colored ±SD (or SEM) whisker."""
    for i, (_lab, v, col) in enumerate(groups):
        arr = np.asarray(v, float)
        finite = arr[np.isfinite(arr)]
        off = np.linspace(-jitter, jitter, len(arr)) if len(arr) > 1 else np.zeros(1)
        ax.scatter(i + off, arr, color=col, alpha=point_alpha, s=30, lw=0, zorder=2, clip_on=False)
        m = finite.mean()
        err = finite.std(ddof=1) if whisker == "sd" else finite.std(ddof=1) / np.sqrt(len(finite))
        ax.errorbar(
            [i], [m], yerr=[err], fmt="none", ecolor=col, elinewidth=1.6, capsize=4, zorder=3
        )
        ax.plot(
            [i - 0.19, i + 0.19],
            [m, m],
            color=str(apc.crow),
            lw=2.4,
            zorder=4,
            solid_capstyle="butt",
        )
    ax.set_xlim(-0.5, len(groups) - 0.5)
    ax.set_xticks(range(len(groups)), [g[0] for g in groups])
    ax.set_ylabel(ylabel)
    if ylim_zero:
        ax.set_ylim(bottom=0)


def bars_points_ci(
    ax: Axes,
    labels: Sequence[str],
    data: Sequence[Sequence[float]],
    colors: Sequence[str],
    ylabel: str,
    ci: float = 0.95,
    show_points: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """Mean bars with a t-based confidence interval and the replicate points on top."""
    from scipy import stats

    means, hw = [], []
    for i, (v, col) in enumerate(zip(data, colors, strict=True)):
        arr = np.asarray(v, float)
        arr = arr[np.isfinite(arr)]
        m = arr.mean()
        h = stats.sem(arr) * stats.t.ppf((1 + ci) / 2, len(arr) - 1) if len(arr) > 1 else 0
        ax.bar(i, m, color=col, width=0.7, zorder=1)
        ax.errorbar(
            i,
            m,
            yerr=h,
            fmt="none",
            ecolor=str(apc.crow),
            elinewidth=1.2,
            capsize=3,
            zorder=3,
        )
        if show_points:
            ax.scatter(
                i + np.random.default_rng(i).uniform(-0.15, 0.15, len(arr)),
                arr,
                color=str(apc.crow),
                s=10,
                alpha=0.5,
                lw=0,
                zorder=2,
            )
        means.append(m)
        hw.append(h)
    ax.set_xticks(range(len(labels)), labels)
    ax.set_ylabel(ylabel)
    return np.array(means), np.array(hw)


def box_strip(
    ax: Axes,
    labels: Sequence[str],
    data: Sequence[Sequence[float]],
    colors: Sequence[str],
    ylabel: str,
    max_points: int = 2000,
    show_mean: bool = False,
) -> None:
    """Box (IQR, median, whiskers 1.5 x IQR) with all points jittered behind it."""
    rng = np.random.default_rng(0)
    for i, (v, col) in enumerate(zip(data, colors, strict=True)):
        arr = np.asarray(v, float)
        arr = arr[np.isfinite(arr)]
        pts = arr if len(arr) <= max_points else rng.choice(arr, max_points, replace=False)
        ax.scatter(
            i + rng.uniform(-0.18, 0.18, len(pts)),
            pts,
            color=col,
            s=8,
            alpha=0.35,
            lw=0,
            zorder=1,
            rasterized=len(pts) > 500,
        )
    bp = ax.boxplot(
        [np.asarray(d, float)[np.isfinite(d)] for d in data],
        positions=range(len(data)),
        widths=0.5,
        showfliers=False,
        patch_artist=True,
        showmeans=show_mean,
        meanline=show_mean,
        zorder=2,
        medianprops=dict(color=str(apc.crow), lw=1.6),
        meanprops=dict(color=str(apc.crow), lw=1.2, ls="--"),
        whiskerprops=dict(color=str(apc.crow), lw=1),
        capprops=dict(color=str(apc.crow), lw=1),
        boxprops=dict(edgecolor=str(apc.crow), lw=1),
    )
    for patch, col in zip(bp["boxes"], colors, strict=True):
        patch.set_facecolor(col)
        patch.set_alpha(0.55)
    ax.set_xticks(range(len(labels)), labels)
    ax.set_ylabel(ylabel)


def violins(
    ax: Axes,
    labels: Sequence[str],
    data: Sequence[Sequence[float]],
    colors: Sequence[str],
    ylabel: str,
) -> None:
    """Filled violins with a median dot and IQR bar."""
    clean = [np.asarray(d, float)[np.isfinite(d)] for d in data]
    vp = ax.violinplot(clean, positions=range(len(clean)), widths=0.8, showextrema=False)
    for body, col in zip(vp["bodies"], colors, strict=True):
        body.set_facecolor(col)
        body.set_edgecolor("none")
        body.set_alpha(0.9)
    for i, v in enumerate(clean):
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        ax.vlines(i, q1, q3, color=str(apc.crow), lw=2)
        ax.scatter([i], [med], color="white", edgecolor=str(apc.crow), s=22, zorder=3, lw=1)
    ax.set_xticks(range(len(labels)), labels)
    ax.set_ylabel(ylabel)


def line_band(
    ax: Axes,
    x,
    y_mean,
    y_err,
    color: str,
    label: str | None = None,
    markers: bool = True,
    ls: str = "-",
) -> None:
    """Mean line with a shaded ±SD / SEM / CI band."""
    x_arr, y_arr, err_arr = map(np.asarray, (x, y_mean, y_err))
    ax.fill_between(x_arr, y_arr - err_arr, y_arr + err_arr, color=color, alpha=0.25, lw=0)
    ax.plot(x_arr, y_arr, color=color, ls=ls, marker="o" if markers else None, ms=4, label=label)


def highlight_lines(
    ax: Axes,
    x,
    ys: dict[str, Sequence[float]],
    highlight: dict[str, str],
    context_color=None,
) -> None:
    """Draw every series faint gray, then the few that matter in color on top."""
    context_color = context_color or str(apc.chateau)
    for name, y in ys.items():
        if name not in highlight:
            ax.plot(x, y, color=context_color, lw=1, alpha=0.6, zorder=1)
    for name, col in highlight.items():
        ax.plot(x, ys[name], color=col, lw=2.2, zorder=3)


def embedding_scatter(
    ax: Axes,
    xy: np.ndarray,
    labels: Sequence[str] | None = None,
    values: Sequence[float] | None = None,
    palette=None,
    cmap: str = "apc:magma",
    s: float = 6,
    alpha: float = 0.8,
    hide_axes: bool = True,
    axis_names: tuple[str, str] = ("UMAP 1", "UMAP 2"),
):
    """UMAP / t-SNE / PCA scatter colored by category or by a continuous value."""
    xy = np.asarray(xy)
    order = np.random.default_rng(0).permutation(len(xy))
    mappable = None
    if labels is not None:
        lab_arr = np.asarray(labels)
        cats = list(dict.fromkeys(lab_arr))
        palette = palette or apc.palettes.primary_ordered
        cmap_d = {c: palette[i % len(palette)] for i, c in enumerate(cats)}
        ax.scatter(
            xy[order, 0],
            xy[order, 1],
            c=[cmap_d[lbl] for lbl in lab_arr[order]],
            s=s,
            alpha=alpha,
            lw=0,
            rasterized=len(xy) > 2000,
        )
    else:
        v = np.asarray(values)
        mappable = ax.scatter(
            xy[order, 0],
            xy[order, 1],
            c=v[order],
            cmap=cmap,
            s=s,
            alpha=alpha,
            lw=0,
            rasterized=len(xy) > 2000,
        )
    if hide_axes:
        ax.set_axis_off()
    else:
        ax.set_xlabel(axis_names[0])
        ax.set_ylabel(axis_names[1])
    return mappable


def heatmap(
    ax: Axes,
    mat: np.ndarray,
    row_labels=None,
    col_labels=None,
    cmap: str = "apc:magma",
    center: float | None = None,
    vmin=None,
    vmax=None,
    annotate: bool = False,
    fmt: str = "{:.2f}",
    cbar_label: str | None = None,
):
    """Heatmap with an apc gradient."""
    from matplotlib.colors import TwoSlopeNorm

    norm = None
    if center is not None:
        cmap = cmap if cmap != "apc:magma" else "apc:red_blue"
        lim = np.nanmax(np.abs(mat - center))
        norm = TwoSlopeNorm(
            vcenter=center,
            vmin=vmin if vmin is not None else center - lim,
            vmax=vmax if vmax is not None else center + lim,
        )
        vmin = vmax = None
    im = ax.imshow(
        mat,
        cmap=cmap,
        norm=norm,
        vmin=vmin,
        vmax=vmax,
        aspect="auto",
        interpolation="nearest",
    )
    if row_labels is not None:
        ax.set_yticks(range(len(row_labels)), row_labels)
    if col_labels is not None:
        ax.set_xticks(range(len(col_labels)), col_labels, rotation=45, ha="right")
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    if annotate:
        for (r, c), v in np.ndenumerate(mat):
            if np.isfinite(v):
                rgb = np.array(im.cmap(im.norm(v))[:3])
                lum = rgb @ np.array([0.2126, 0.7152, 0.0722])
                ax.text(
                    c,
                    r,
                    fmt.format(v).replace("-", MINUS),
                    ha="center",
                    va="center",
                    fontfamily="Atkinson Hyperlegible Mono",
                    fontsize=14.5,
                    color="white" if lum < 0.5 else str(apc.crow),
                )
    cb = ax.figure.colorbar(im, ax=ax, shrink=0.8, pad=0.02)
    cb.outline.set_visible(False)
    if cbar_label:
        cb.set_label(cbar_label)
    for t in cb.ax.get_yticklabels():
        t.set_fontfamily("Atkinson Hyperlegible Mono")
    return im, cb


def plate_map(
    ax: Axes,
    values: np.ndarray,
    cmap: str = "apc:blues_r",
    cbar_label: str | None = None,
):
    """96- or 384-well plate heatmap with A-H / 1-12 labels."""
    rows, cols = values.shape
    im = ax.imshow(values, cmap=cmap, aspect="equal")
    ax.set_xticks(range(cols), [str(i + 1) for i in range(cols)])
    ax.set_yticks(range(rows), [chr(65 + i) for i in range(rows)])
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    cb = ax.figure.colorbar(im, ax=ax, shrink=0.8, pad=0.02)
    cb.outline.set_visible(False)
    if cbar_label:
        cb.set_label(cbar_label)
    return im


def paired_shades(n_pairs: int = 3):
    """Light/dark pairs from one color family, for condition x treatment."""
    families = [
        apc.palettes.red_shades,
        apc.palettes.blue_shades,
        apc.palettes.yellow_shades,
        apc.palettes.teal_shades,
        apc.palettes.purple_shades,
        apc.palettes.green_shades,
    ]
    return [(str(f[3]), str(f[1])) for f in families[:n_pairs]]


# --------------------------------------------------------------------------- export


def save(
    fig: Figure,
    stem: str | Path,
    background: str = "transparent",
    formats: Sequence[str] = ("svg", "pdf", "png"),
    png_dpi: int = 300,
    png_background: str | None = None,
) -> list[Path]:
    """Save a panel for Illustrator assembly or for The Stacks.

    background:
      "transparent"  default; parchment gets added behind the panel in Illustrator,
                     matching apc.mpl.save_figure.
      "parchment"    bake the parchment panel fill in.
      "white"        for UMAPs, micrograph composites, and screenshots that sit on white.
    png_background:
      Optional override background specifically for PNG output (e.g. "white" or
      "parchment" so local PNG previews are readable while SVG/PDF remain transparent).
    """
    stem = Path(stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    bg_map = {"transparent": "none", "parchment": str(apc.parchment), "white": str(apc.white)}

    orig_fig_face = fig.patch.get_facecolor()
    orig_ax_faces = [ax.get_facecolor() for ax in fig.axes]

    out: list[Path] = []
    for ext in formats:
        fmt_bg = png_background if (ext == "png" and png_background is not None) else background
        face = bg_map[fmt_bg]
        is_transparent = fmt_bg == "transparent"
        if is_transparent:
            fig.patch.set_facecolor("none")
            for ax, orig in zip(fig.axes, orig_ax_faces, strict=True):
                ax.set_facecolor(orig)
        else:
            fig.patch.set_facecolor(face)
            for ax, orig in zip(fig.axes, orig_ax_faces, strict=True):
                ax.set_facecolor(face if orig[3] == 0 else orig)

        p = stem.with_name(f"{stem.name}.{ext}")
        fig.savefig(
            p,
            dpi=png_dpi if ext == "png" else 72,
            facecolor=face,
            transparent=is_transparent,
            bbox_inches=None,
        )
        if ext == "svg":
            fixer = getattr(apc.mpl, "_fix_svg_fonts_for_illustrator", None)
            if fixer is not None:
                fixer(str(p))
        out.append(p)

    fig.patch.set_facecolor(orig_fig_face)
    for ax, orig in zip(fig.axes, orig_ax_faces, strict=True):
        ax.set_facecolor(orig)
    return out


def plotly_for_stacks(
    fig,
    path: str | Path,
    size: str = "float",
    height_px: int | None = None,
    parchment: bool = True,
) -> Path:
    """Export an interactive Plotly figure as a self-contained HTML file."""
    w = ARTBOARD_PX[size]
    h = height_px or (490 if size == "half_square" else 420)
    fig.update_layout(width=w, height=h)
    if parchment:
        fig.update_layout(paper_bgcolor=str(apc.parchment), plot_bgcolor=str(apc.parchment))
    out_path = Path(path).with_suffix(".html")
    apc.plotly.export_to_html(fig, str(out_path))
    return out_path
