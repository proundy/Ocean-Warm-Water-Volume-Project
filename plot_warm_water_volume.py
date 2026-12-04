"""
plot_warm_water_volume.py

Load the monthly warm-water-volume CSV produced by
oras5_warm_water_volume.py and plot each region's time series (one figure
per region, one line per temperature threshold) with matplotlib. Also fits
a Fourier (harmonic) regression -- a constant mean plus 4 annual harmonics
-- to each series, subtracts it, and plots the resulting anomaly (the
long-term mean and the recurring seasonal cycle removed, leaving trend +
interannual variability) as a second set of figures, with a dashed linear
trend line (least-squares fit of the anomaly itself, printed to the
console in km³/yr and km³/decade) overlaid on each anomaly series.
Finally, it computes the centered time finite difference of each anomaly
series (a discrete approximation of d(anomaly)/dt, in km³/month) and plots
that as a third set of figures; that same derivative series is also
written to wwv_anomaly_centered_diff.csv, since it's the quantity used as
the regression target in the companion script ersst_wwv_regression.py.

Expects columns named like "WWV_10C_60S-60N_m3" (the exact naming scheme
oras5_warm_water_volume.py writes) -- everything below is discovered from
those column names automatically, so it stays in sync even if you change
THRESHOLDS_C / REGIONS in that script.

FOURIER REGRESSION -- WHAT IT REMOVES
--------------------------------------
For each series y(t) (t = months since the record's first month), we fit
by ordinary least squares:

    y(t) ~ a0 + sum_{k=1}^{N_HARMONICS} [ a_k*cos(2*pi*k*t/12) + b_k*sin(2*pi*k*t/12) ]

a0 is the long-term mean; the k=1 term is the annual cycle, k=2 the
semi-annual, k=3 the 4-month, k=4 the 3-month harmonic -- together a
smooth, flexible fit of the recurring seasonal cycle. The anomaly plotted
is y(t) minus that fit, i.e. what's left after removing the mean and the
seasonal cycle: the long-term trend plus interannual variability (e.g. a
warming trend, ENSO-like swings). This deliberately does NOT remove a
linear trend -- if you also want the trend gone, add a `t` column to the
design matrix in fit_fourier_seasonal().

VOLCANIC-ERUPTION MARKERS
--------------------------
Every time-series figure (absolute volume, anomaly, and anomaly
derivative) draws a thin dotted vertical line, labelled with the volcano's
name, at each eruption in VOLCANIC_ERUPTIONS that falls inside the plotted
date range, plus a legend entry. The list and styling are the same as in
ersst_wwv_regression_detrended_projection.py (kept as a copy here so this
script stays standalone); set SHOW_VOLCANIC_MARKERS = False to switch the
lines off.

SETUP
-----
pip install pandas numpy matplotlib

USAGE
-----
python plot_warm_water_volume.py
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# --------------------------------------------------------------------------
# CONFIGURATION -- edit these
# --------------------------------------------------------------------------

CSV_PATH = Path("./oras5_warm_water_volume.csv")
OUTPUT_DIR = Path("/pr11/roundy/public_html/wwv_figures")  # PNGs only

# CSV data products (anomaly series + its centered-time-derivative) go here
# instead -- kept separate from OUTPUT_DIR so the data outputs aren't mixed
# in with the figure PNGs.
DATA_OUTPUT_DIR = Path("/roundylab_rit/roundy/warmvolume")

N_HARMONICS = 4  # annual, semi-annual, 4-month, 3-month cycles

# VOLCANIC-ERUPTION MARKERS: a thin dotted vertical line at each date below
# that falls inside a figure's own date range (so eruptions before the record
# starts never stretch an axis), labelled with the volcano's name. Explosive
# tropical eruptions load the stratosphere with sulfate aerosol and have been
# linked to a cooler upper ocean and reduced warm water volume, but El Nino
# events coincided with El Chichon (1982) and Pinatubo (1991), so the two are
# hard to separate by eye. Edit the list freely: (date, name, latitude in
# degrees N). Dates are the climactic (stratosphere-reaching) eruption: El
# Chichon 4 April 1982 (first major event 28 March), Pinatubo 15 June 1991,
# Hunga Tonga-Hunga Ha'apai 15 January 2022, Agung 17 March 1963, Santa Maria
# 24 October 1902, Krakatau 27 August 1883.
SHOW_VOLCANIC_MARKERS = True
VOLCANIC_ERUPTIONS = (
    ("1883-08-27", "Krakatau", -6.1),
    ("1902-10-24", "Santa María", 14.8),
    ("1963-03-17", "Agung", -8.3),
    ("1982-04-04", "El Chichón", 17.4),
    ("1991-06-15", "Pinatubo", 15.1),
    ("2022-01-15", "Hunga Tonga", -20.5),
)
VOLCANO_COLOR = "#7a4a1c"
VOLCANO_LINESTYLE = (0, (1, 2.2))

# Pop up interactive windows in addition to saving PNGs. Leave False on a
# headless machine (e.g. an HPC login node with no display) -- it forces a
# non-interactive backend so the script can't crash trying to open a window.
SHOW_PLOTS = False

if not SHOW_PLOTS:
    import matplotlib
    matplotlib.use("Agg")
import matplotlib.dates as mdates  # noqa: E402  (must follow the backend selection above)
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

# --------------------------------------------------------------------------
# Style -- neutral chart chrome plus a blue -> red threshold scale: the
# coolest threshold's line is blue, the warmest is red, and the thresholds in
# between are evenly spaced along the scale (through teal and amber, so
# adjacent lines stay easy to tell apart on this light surface -- a plain
# blue-to-red ramp would give two similar purples in the middle, and a ramp
# through pale yellow/white would wash out).
# --------------------------------------------------------------------------

CHART_SURFACE = "#fcfcfb"
INK_PRIMARY = "#0b0b0b"
INK_SECONDARY = "#52514e"
INK_MUTED = "#898781"
GRIDLINE = "#e1e0d9"
AXIS_LINE = "#c3c2b7"

# Anchor colors of the threshold scale, coolest -> warmest. Edit freely.
THRESHOLD_COLOR_STOPS = ["#1f5fc4", "#1b9aa6", "#e08a1e", "#d7301f"]  # blue -> teal -> amber -> red


def threshold_colors(n: int) -> list[str]:
    """`n` colors evenly spaced along THRESHOLD_COLOR_STOPS (blue for the
    first/coolest threshold, red for the last/warmest). n=1 returns the
    coolest color; works for any number of thresholds."""
    from matplotlib.colors import LinearSegmentedColormap, to_hex

    cmap = LinearSegmentedColormap.from_list("wwv_thresholds", THRESHOLD_COLOR_STOPS)
    if n <= 1:
        return [to_hex(cmap(0.0))]
    return [to_hex(cmap(i / (n - 1))) for i in range(n)]


COLUMN_RE = re.compile(r"^WWV_(\d+)C_(.+)_m3$")


def _prettify_region(code: str) -> str:
    """'60S-60N' -> '60°S to 60°N'; '30N-60N' -> '30°N to 60°N'."""
    code = re.sub(r"(\d+)([NS])", r"\1°\2", code)
    return code.replace("-", " to ")


def _slugify(code: str) -> str:
    return code.lower().replace("°", "").replace(" ", "_")


def add_volcano_markers(ax, label: bool = True) -> int:
    """Draw a dotted vertical line (and, if `label`, a small rotated name) for every eruption in
    VOLCANIC_ERUPTIONS lying inside the axes' CURRENT x-limits. Call it AFTER the data have been
    plotted on `ax`. Returns the number of markers drawn. No-op if SHOW_VOLCANIC_MARKERS is False."""
    if not SHOW_VOLCANIC_MARKERS:
        return 0
    x0, x1 = ax.get_xlim()
    drawn = 0
    for date, name, _lat in VOLCANIC_ERUPTIONS:
        x = mdates.date2num(pd.Timestamp(date))
        if not (x0 <= x <= x1):
            continue
        ax.axvline(x, color=VOLCANO_COLOR, linewidth=1.3, linestyle=VOLCANO_LINESTYLE, alpha=0.9, zorder=2)
        if label:
            ax.text(x, 0.985, name, transform=ax.get_xaxis_transform(), rotation=90, ha="right", va="top",
                    fontsize=7, color=VOLCANO_COLOR, zorder=6, clip_on=True,
                    bbox=dict(facecolor=CHART_SURFACE, edgecolor="none", alpha=0.75, pad=0.8))
        drawn += 1
    ax.set_xlim(x0, x1)
    return drawn


def volcano_legend_handle() -> Line2D:
    """Legend entry matching add_volcano_markers()."""
    return Line2D([0], [0], color=VOLCANO_COLOR, linewidth=1.3, linestyle=VOLCANO_LINESTYLE,
                  label="Major tropical volcanic eruption")


def load_wwv_csv(csv_path: Path) -> pd.DataFrame:
    if not csv_path.exists():
        sys.exit(
            f"Couldn't find {csv_path.resolve()}. Set CSV_PATH at the top "
            "of this script to wherever oras5_warm_water_volume.py wrote "
            "its output."
        )
    df = pd.read_csv(csv_path, index_col="date", parse_dates=["date"])
    df = df.sort_index()
    # Reindex to a continuous monthly grid so any missing months show up as
    # a genuine gap in the line rather than silently connecting straight
    # across a period with no data (e.g. months that failed to download).
    full_index = pd.date_range(df.index.min(), df.index.max(), freq="MS")
    df = df.reindex(full_index)
    df.index.name = "date"
    return df


def group_columns_by_region(df: pd.DataFrame) -> dict[str, list[tuple[int, str]]]:
    """Return {region_code: [(threshold_C, column_name), ...]} sorted by
    threshold, discovered from column names matching WWV_<N>C_<region>_m3.
    """
    by_region: dict[str, list[tuple[int, str]]] = {}
    unmatched = []
    for col in df.columns:
        m = COLUMN_RE.match(col)
        if not m:
            unmatched.append(col)
            continue
        threshold, region = int(m.group(1)), m.group(2)
        by_region.setdefault(region, []).append((threshold, col))

    if unmatched:
        print(
            f"Note: {len(unmatched)} column(s) didn't match the expected "
            f"WWV_<N>C_<region>_m3 naming and will be skipped: {unmatched}"
        )
    if not by_region:
        sys.exit(
            f"None of the columns in {CSV_PATH} matched the expected "
            "WWV_<N>C_<region>_m3 pattern. Available columns: "
            f"{list(df.columns)}"
        )

    for region in by_region:
        by_region[region].sort(key=lambda pair: pair[0])
    return by_region


def fit_fourier_seasonal(
    series: pd.Series, n_harmonics: int = N_HARMONICS
) -> tuple[pd.Series, pd.Series, dict[str, float]]:
    """Fit `series` (monthly, may contain NaN gaps) as a constant plus
    `n_harmonics` annual Fourier harmonics via ordinary least squares, and
    return (fitted, residual, coefficients).

    `fitted` and `residual` are indexed like `series` (residual = series -
    fitted); NaN months in `series` stay NaN in both, and NaN months are
    excluded from the fit itself so gaps don't bias the coefficients.
    `t` is months elapsed since series.index[0], so the fit is anchored to
    that start date -- comparing coefficients across two series fit with
    different start dates isn't meaningful, but the residual/anomaly is
    exactly this series' own mean+seasonal cycle removed, which is what's
    plotted.
    """
    t = np.arange(len(series), dtype=float)
    cols = [np.ones_like(t)]
    names = ["mean"]
    for k in range(1, n_harmonics + 1):
        omega = 2.0 * np.pi * k / 12.0  # 12-month annual period
        cols.append(np.cos(omega * t))
        cols.append(np.sin(omega * t))
        names.append(f"cos{k}")
        names.append(f"sin{k}")
    design = np.column_stack(cols)  # (n_months, 1 + 2*n_harmonics)

    y = series.to_numpy(dtype=float)
    valid = ~np.isnan(y)
    n_params = design.shape[1]
    if valid.sum() < n_params:
        raise ValueError(
            f"{series.name!r}: only {int(valid.sum())} non-missing months, "
            f"not enough to fit {n_params} Fourier regression coefficients "
            f"(mean + {n_harmonics} harmonics needs at least {n_params})."
        )

    coeffs, *_ = np.linalg.lstsq(design[valid], y[valid], rcond=None)

    fitted = pd.Series(design @ coeffs, index=series.index, name=f"{series.name}_fit")
    residual = (series - fitted).rename(f"{series.name}_anom")
    return fitted, residual, dict(zip(names, coeffs))


def compute_anomalies(df_km3: pd.DataFrame, n_harmonics: int = N_HARMONICS) -> pd.DataFrame:
    """Apply fit_fourier_seasonal to every column and return a DataFrame of
    residuals (mean + seasonal cycle removed), same shape/columns as input.
    """
    anomalies = {}
    for col in df_km3.columns:
        _, residual, _ = fit_fourier_seasonal(df_km3[col], n_harmonics=n_harmonics)
        anomalies[col] = residual
    return pd.DataFrame(anomalies, index=df_km3.index)


def fit_linear_trend(series: pd.Series) -> tuple[pd.Series, float, float]:
    """OLS fit of `series` ~ intercept + slope*t (t = months since
    series.index[0]). NaN months are excluded from the fit. Returns
    (trend_line, slope_per_month, intercept) -- `trend_line` is evaluated
    at every month, including gap months, since it's a fitted line rather
    than data (so it draws as a continuous line across any gaps).
    """
    t = np.arange(len(series), dtype=float)
    y = series.to_numpy(dtype=float)
    valid = ~np.isnan(y)
    if valid.sum() < 2:
        raise ValueError(
            f"{series.name!r}: only {int(valid.sum())} non-missing months, "
            "not enough to fit a linear trend (need at least 2)."
        )
    slope, intercept = np.polyfit(t[valid], y[valid], deg=1)
    trend_line = pd.Series(intercept + slope * t, index=series.index, name=f"{series.name}_trend")
    return trend_line, slope, intercept


def compute_trends(anomaly_km3: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, float]]:
    """Apply fit_linear_trend to every column of the anomaly DataFrame.
    Returns (trend_lines_df, {column: slope_km3_per_month}).
    """
    trend_lines = {}
    slopes = {}
    for col in anomaly_km3.columns:
        trend_line, slope, _ = fit_linear_trend(anomaly_km3[col])
        trend_lines[col] = trend_line
        slopes[col] = slope
    return pd.DataFrame(trend_lines, index=anomaly_km3.index), slopes


def compute_centered_diff(anomaly_km3: pd.DataFrame, dt_months: float = 1.0) -> pd.DataFrame:
    """Centered time finite difference of each anomaly column:

        d/dt x(t) ~= [x(t+1) - x(t-1)] / (2*dt)

    dt_months is the spacing between consecutive monthly samples (1 month by
    default), so the result is in km^3/month. The first and last month of
    the record, and any month adjacent to a data gap, can't be centered-
    differenced and are left NaN.
    """
    diffs = {}
    for col in anomaly_km3.columns:
        y = anomaly_km3[col].to_numpy(dtype=float)
        d = np.full_like(y, np.nan)
        d[1:-1] = (y[2:] - y[:-2]) / (2.0 * dt_months)
        diffs[col] = pd.Series(d, index=anomaly_km3.index, name=f"{col}_ddt")
    return pd.DataFrame(diffs, index=anomaly_km3.index)


def _plot_lines(
    df_km3: pd.DataFrame,
    region_code: str,
    threshold_cols: list[tuple[int, str]],
    output_dir: Path,
    *,
    filename_prefix: str,
    title: str,
    y_label: str,
    zero_line: bool = False,
    trend_km3: pd.DataFrame | None = None,
) -> Path:
    """Shared figure builder for both the absolute-volume plots and the
    anomaly plots -- `df_km3` must already be in km^3 (or anomaly km^3),
    one line per (threshold, column) pair, colored blue (coolest) to red (warmest).
    If `trend_km3` is given (same columns as df_km3), each series also
    gets a dashed linear-trend overlay in the same color. Volcanic-eruption
    markers (add_volcano_markers()) are drawn after the data so only
    eruptions inside the plotted date range appear.
    """
    fig, ax = plt.subplots(figsize=(11, 5), dpi=150)
    fig.patch.set_facecolor(CHART_SURFACE)
    ax.set_facecolor(CHART_SURFACE)

    # Year ticks: major every 5 years (labeled), minor every 1 year
    # (unlabeled -- no minor formatter is set, so matplotlib draws the tick
    # mark with no text). Ticks point inward, into the plot area.
    ax.xaxis.set_major_locator(mdates.YearLocator(base=5))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax.xaxis.set_minor_locator(mdates.YearLocator(base=1))

    ax.grid(True, which="major", axis="both", color=GRIDLINE, linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_color(AXIS_LINE)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(axis="y", which="major", colors=INK_SECONDARY, labelsize=9)
    ax.tick_params(axis="x", which="major", colors=INK_SECONDARY, labelsize=9,
                    direction="in", length=5)
    ax.tick_params(axis="x", which="minor", colors=AXIS_LINE, direction="in", length=3)

    if zero_line:
        ax.axhline(0.0, color=AXIS_LINE, linewidth=1.0, zorder=1)

    colors = threshold_colors(len(threshold_cols))
    for i, (threshold, col) in enumerate(threshold_cols):
        color = colors[i]
        ax.plot(
            df_km3.index,
            df_km3[col],
            label=f"> {threshold}°C",
            color=color,
            linewidth=2.0,
            solid_capstyle="round",
            zorder=2,
        )
        if trend_km3 is not None:
            ax.plot(
                trend_km3.index,
                trend_km3[col],
                color=color,
                linewidth=1.5,
                linestyle=(0, (6, 3)),  # dashed
                zorder=3,
            )

    n_volcanoes = add_volcano_markers(ax)

    ax.set_title(title, fontsize=13, color=INK_PRIMARY, fontweight="bold", pad=12, loc="left")
    ax.set_xlabel("Date", color=INK_SECONDARY, fontsize=10)
    ax.set_ylabel(y_label, color=INK_SECONDARY, fontsize=10)
    ax.ticklabel_format(style="sci", axis="y", scilimits=(0, 0), useMathText=True)
    ax.yaxis.get_offset_text().set_color(INK_MUTED)

    handles, labels = ax.get_legend_handles_labels()
    if trend_km3 is not None:
        # One extra proxy entry explaining the dashed-line convention,
        # rather than a redundant "<threshold> trend" entry per series --
        # color already ties each dashed line to its solid counterpart.
        handles.append(
            Line2D([0], [0], color=INK_SECONDARY, linewidth=1.5, linestyle=(0, (6, 3)))
        )
        labels.append("Linear trend")
    if n_volcanoes:
        handle = volcano_legend_handle()
        handles.append(handle)
        labels.append(handle.get_label())

    legend = ax.legend(
        handles,
        labels,
        frameon=False,
        loc="upper left",
        bbox_to_anchor=(1.01, 1.0),
        title="Threshold",
    )
    legend.get_title().set_color(INK_SECONDARY)
    for text in legend.get_texts():
        text.set_color(INK_PRIMARY)

    fig.tight_layout()

    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / f"{filename_prefix}{_slugify(region_code)}.png"
    fig.savefig(out_path, facecolor=fig.get_facecolor())

    if SHOW_PLOTS:
        plt.show()
    plt.close(fig)
    return out_path


def plot_region(
    df_km3: pd.DataFrame,
    region_code: str,
    threshold_cols: list[tuple[int, str]],
    output_dir: Path,
) -> Path:
    pretty_region = _prettify_region(region_code)
    return _plot_lines(
        df_km3,
        region_code,
        threshold_cols,
        output_dir,
        filename_prefix="wwv_",
        title=f"Warm Water Volume — {pretty_region}",
        y_label="Volume (km³)",
    )


def plot_region_anomaly(
    anomaly_km3: pd.DataFrame,
    region_code: str,
    threshold_cols: list[tuple[int, str]],
    output_dir: Path,
    n_harmonics: int = N_HARMONICS,
    trend_km3: pd.DataFrame | None = None,
) -> Path:
    pretty_region = _prettify_region(region_code)
    return _plot_lines(
        anomaly_km3,
        region_code,
        threshold_cols,
        output_dir,
        filename_prefix="wwv_anomaly_",
        title=(
            f"Warm Water Volume Anomaly — {pretty_region}\n"
            f"(mean & {n_harmonics}-harmonic seasonal cycle removed)"
        ),
        y_label="Volume anomaly (km³)",
        zero_line=True,
        trend_km3=trend_km3,
    )


def plot_region_diff(
    diff_km3: pd.DataFrame,
    region_code: str,
    threshold_cols: list[tuple[int, str]],
    output_dir: Path,
) -> Path:
    pretty_region = _prettify_region(region_code)
    return _plot_lines(
        diff_km3,
        region_code,
        threshold_cols,
        output_dir,
        filename_prefix="wwv_anomaly_ddt_",
        title=(
            f"Warm Water Volume Anomaly — Centered Time Derivative — {pretty_region}"
        ),
        y_label="d(Volume anomaly)/dt (km³/month)",
        zero_line=True,
    )


def main():
    df = load_wwv_csv(CSV_PATH)
    df_km3 = df / 1e9  # m^3 -> km^3, once, up front
    df_km3.columns = df.columns
    by_region = group_columns_by_region(df)

    print(f"Loaded {len(df)} months from {CSV_PATH.resolve()}")
    print(f"Regions found: {list(by_region.keys())}")

    print("\nFitting Fourier regression (mean + "
          f"{N_HARMONICS} harmonics) and computing anomalies...")
    anomaly_km3 = compute_anomalies(df_km3, n_harmonics=N_HARMONICS)

    print("Fitting linear trend of each anomaly series...")
    trend_km3, slopes_per_month = compute_trends(anomaly_km3)
    print("  trend estimates (of the anomaly, i.e. mean & seasonal cycle already removed):")
    for col, slope_per_month in slopes_per_month.items():
        print(f"    {col}: {slope_per_month * 12:+.4g} km³/yr  ({slope_per_month * 120:+.4g} km³/decade)")

    print("\nAbsolute-volume figures:")
    for region_code, threshold_cols in by_region.items():
        out_path = plot_region(df_km3, region_code, threshold_cols, OUTPUT_DIR)
        print(f"  wrote {out_path}")

    print("\nAnomaly figures (mean & seasonal cycle removed, dashed linear trend overlaid):")
    for region_code, threshold_cols in by_region.items():
        out_path = plot_region_anomaly(
            anomaly_km3,
            region_code,
            threshold_cols,
            OUTPUT_DIR,
            n_harmonics=N_HARMONICS,
            trend_km3=trend_km3,
        )
        print(f"  wrote {out_path}")

    # Save the anomaly series itself to CSV (km^3, mean & seasonal cycle
    # removed, same column names as the input CSV) -- useful on its own for
    # further analysis, and independent of the derivative CSV written below.
    DATA_OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    anomaly_csv_path = DATA_OUTPUT_DIR / "wwv_anomaly.csv"
    anomaly_km3.to_csv(anomaly_csv_path)
    print(f"Wrote anomaly series to {anomaly_csv_path}")

    print("\nComputing centered time finite difference of the anomalies "
          "(d(volume anomaly)/dt)...")
    diff_km3 = compute_centered_diff(anomaly_km3)

    print("Anomaly-derivative figures (d(anomaly)/dt, km³/month):")
    for region_code, threshold_cols in by_region.items():
        out_path = plot_region_diff(diff_km3, region_code, threshold_cols, OUTPUT_DIR)
        print(f"  wrote {out_path}")

    # Also save the derivative series to CSV -- this is the quantity used as
    # the regression target in the companion SST-regression-map script
    # (ersst_wwv_regression.py), so it's convenient to have on disk rather
    # than recomputed there from scratch. Columns get an explicit "_ddt"
    # suffix here (diff_km3 itself keeps the original column names
    # internally, to match plot_region_diff's threshold_cols lookups) so
    # they're never confused with the plain-anomaly columns in
    # wwv_anomaly.csv, which otherwise share the exact same names.
    diff_csv_path = DATA_OUTPUT_DIR / "wwv_anomaly_centered_diff.csv"
    diff_km3.rename(columns=lambda c: f"{c}_ddt").to_csv(diff_csv_path)
    print(f"\nWrote centered-difference series to {diff_csv_path}")


if __name__ == "__main__":
    main()
