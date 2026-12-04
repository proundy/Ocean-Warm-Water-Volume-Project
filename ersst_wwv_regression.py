"""
ersst_wwv_regression.py

Companion script to oras5_warm_water_volume.py / plot_warm_water_volume.py.

Downloads NOAA's Extended Reconstructed SST v5 (ERSSTv5, monthly, 2°x2°,
1854-present), removes each grid cell's seasonal cycle plus linear and
quadratic trend (design fit over a 1930-2020 reference period, then applied
across the full record), and uses the resulting SST anomaly field to
diagnose, then test, spatial SST patterns associated with the *rate of
change* (centered time derivative -- build-up/draw-down) of the
warm-water-volume (WWV) anomalies produced by plot_warm_water_volume.py.

WHY THE FINITE DIFFERENCE, NOT WWV ITSELF
-------------------------------------------
Regressing SST against the *level* of a WWV anomaly answers "what SST
pattern goes with the recharged/discharged state." Regressing against its
*centered time derivative* (this script) answers the different, and the
requested, question: "what SST pattern is present while WWV is actively
building up or drawing down" -- the recharge/discharge oscillator mechanism
itself, closer in spirit to regressing SST onto the tendency of an ENSO
recharge index than onto the index's level.

FOUR-STEP METHODOLOGY (diagnose on detrended data, test on the real thing)
----------------------------------------------------------------------------
The point of detrending before diagnosing the spatial pattern is to keep a
generic climate-change-scale warming trend (which is spatially broad and
would otherwise dominate any regression map) from masquerading as the
recharge/discharge SST signature. But the pattern's actual usefulness --
whether it explains real WWV variability, trend included -- has to be
judged against the real, undetrended data. So:

  1. DIAGNOSE THE STRUCTURE ON DETRENDED DATA. Take the WWV anomaly
     series (mean + seasonal cycle already removed by
     plot_warm_water_volume.py -- see wwv_anomaly.csv), remove a linear +
     quadratic trend in time from it (detrend_linear_quadratic()), take
     ITS centered time derivative (centered_diff()), standardize to unit
     std, and regress the (already seasonal+trend-removed, i.e.
     "unfiltered" in the sense of not further detrended for this step)
     ERSST anomaly field onto that detrended-tendency predictor at every
     grid cell (regression_map()). This produces one spatial "structure"
     (a slope map) per WWV region/threshold series, hatched where the
     local regression coefficient isn't significant at ALPHA.

  2. PROJECT THE UNFILTERED SST FIELD ONTO THE STRUCTURE. At every month,
     find the least-squares amplitude of that structure present in the
     (undetrended) SST anomaly field that month -- project_onto_pattern().
     This is exactly how a Principal Component time series is built by
     projecting data onto an EOF pattern, and it produces one PC-like time
     series per structure, in units of "predictor standard deviations."

  3. REGRESS THE ORIGINAL, UNDETRENDED WWV TENDENCY ONTO THAT PC. Take the
     WWV tendency series exactly as plot_warm_water_volume.py wrote it to
     wwv_anomaly_centered_diff.csv -- seasonal cycle removed, but NOT
     detrended, trend and all -- and regress it against the PC time series
     from step 2 (regress_timeseries()).

  4. REPORT THE FRACTION OF VARIANCE EXPLAINED. The r^2 of that regression
     is the fraction of the real (undetrended) WWV tendency's variance the
     diagnosed structure can predict; its p-value tests whether that's
     distinguishable from chance. Both are annotated on each map's subplot
     title and written to ersst_pattern_variance_explained.csv.

CUMULATIVE RECONSTRUCTION (a complementary check on the same r^2)
---------------------------------------------------------------------
r^2 alone doesn't show WHERE in time a pattern's predictive skill comes
from -- a pattern that only tracks the slow secular trend could still post
a nontrivial r^2 even if it says nothing about interannual variability.
build_implied_cumulative() (called from main() right after step 4) takes
the running cumulative sum of the real, undetrended tendency ("actual")
and of the tendency IMPLIED by the fitted PC relationship, intercept +
slope*PC(t) ("implied"), both zeroed at t=0 (their first common month).
Since both curves accumulate the long-term trend contribution too,
comparing their SHAPES -- not just their endpoints -- shows how much of
the real WWV variability *riding on top of* that trend the pattern
actually reconstructs. Plotted by plot_region_cumulative() (one figure per
region, one panel per threshold, actual solid / implied dashed) and the
underlying series written to ersst_cumulative_reconstruction.csv.

WHAT "REMOVE SEASONAL CYCLE + LINEAR + QUADRATIC TREND" MEANS FOR SST
------------------------------------------------------------------------
For every grid cell independently, SST(t) is fit by ordinary least squares
against a design matrix of:
  - 12 monthly-climatology indicator columns (this *is* the seasonal cycle
    -- no smoothing/harmonics assumed, unlike the Fourier fit used for WWV)
  - a linear-in-time term (years since the full record's first month, see
    build_design_matrix())
  - a quadratic-in-time term
fit using ONLY the 1930-01-01 to 2020-12-31 reference period, then
evaluated across the *entire* record and subtracted -- so a 2021-2026
warm/cool spell is judged an anomaly relative to the 1930-2020 climatology
and trend, not against its own withheld data. This mirrors "based on the
period 1930-2020" in the request as literally as possible. This SST
anomaly field is what's meant by "unfiltered" in steps 1 and 2 above: it
is NOT detrended a second time for this analysis, only the WWV predictor
is (step 1) -- this is the "unfiltered SST anomalies" the projection in
step 2 uses.

REGRESSION MAPS
----------------
Both the step-1 predictor (the detrended WWV tendency) and, by
construction, the step-2 PC time series come out in units of "standard
deviations of the detrended WWV tendency," so every map is in the standard
climate-science convention of "SST anomaly (degC) per one standard
deviation of the predictor" -- directly comparable in magnitude across all
region x threshold WWV series, the same convention used for e.g.
Nino3.4-regressed SST maps.

DEFAULT SCOPE: every WWV series found in WWV_DIFF_CSV is regressed (one
column per region x threshold combination -- currently 3 regions x 4
thresholds, 10/15/20/30 degC, from THRESHOLDS_C in
oras5_warm_water_volume.py), one figure per region with one subplot row
per threshold, since the compute cost is trivial and it's not obvious in
advance which region/threshold combination will show the cleanest tropical
pattern -- inspect all of them and keep whichever the paper needs. Nothing
here needs editing if THRESHOLDS_C changes again -- thresholds are
discovered from the CSV's column names, and the figure layout sizes itself
to however many are found.

SETUP
-----
Needs the same environment as oras5_warm_water_volume.py (xarray + a
NetCDF backend: netCDF4 or h5netcdf), plus scipy (for the significance
test) and, optionally, cartopy (for coastlines/map projection -- if it
isn't installed the script still runs and produces the same maps, just
without a proper map projection or coastlines; ERSST's land cells are NaN
so continents still show up as blank gaps in the pcolormesh either way):

    pip install xarray netCDF4 scipy matplotlib pandas numpy
    pip install cartopy   # optional, recommended

USAGE
-----
Run this *after* both oras5_warm_water_volume.py and
plot_warm_water_volume.py have produced both
/roundylab_rit/roundy/warmvolume/wwv_anomaly.csv (see WWV_ANOMALY_CSV
below) and .../wwv_anomaly_centered_diff.csv (see WWV_DIFF_CSV below):

    python ersst_wwv_regression.py

The ERSST file (~155 MB) is downloaded once to ERSST_LOCAL_PATH and reused
on subsequent runs.
"""

from __future__ import annotations

import sys
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

# --------------------------------------------------------------------------
# CONFIGURATION -- edit these
# --------------------------------------------------------------------------

# Canonical NOAA PSL direct-download URL for ERSSTv5 monthly mean SST --
# only used as a fallback if ERSST_LOCAL_PATH doesn't already exist.
# (Mirrored at https://psl.noaa.gov/thredds/fileServer/Datasets/noaa.ersst.v5/sst.mnmean.nc
# if this one is ever unreachable.)
ERSST_URL = "https://downloads.psl.noaa.gov/Datasets/noaa.ersst.v5/sst.mnmean.nc"

# You already have an ERSST copy locally -- point this at it (adjust the
# filename below if it's not called sst.mnmean.nc) and nothing will be
# downloaded; _ensure_ersst_download() only fetches ERSST_URL when this
# path doesn't exist yet.
ERSST_LOCAL_PATH = Path("/roundylab_rit/roundy/era5/sst.mnmean.nc")
FORCE_REDOWNLOAD = False

WWV_DIFF_CSV = Path("/roundylab_rit/roundy/warmvolume/wwv_anomaly_centered_diff.csv")
# Plain WWV anomaly (seasonal cycle removed, NOT detrended) -- this script
# detrends it itself (step 1 of the methodology above) rather than reusing
# the already-undetrended tendency in WWV_DIFF_CSV for that step.
WWV_ANOMALY_CSV = Path("/roundylab_rit/roundy/warmvolume/wwv_anomaly.csv")
OUTPUT_DIR = Path("./ersst_wwv_regression_figures")

REFERENCE_START = "1930-01-01"
REFERENCE_END = "2020-12-31"

ALPHA = 0.05  # significance level for hatching non-significant regions

SHOW_PLOTS = False
if not SHOW_PLOTS:
    import matplotlib
    matplotlib.use("Agg")
import matplotlib.dates as mdates  # noqa: E402  (must follow the backend selection above)
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

try:
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature
    HAVE_CARTOPY = True
except ImportError:
    HAVE_CARTOPY = False

# --------------------------------------------------------------------------
# Style -- diverging blue<->red from the project's dataviz palette, plus
# neutral chart chrome, matching plot_warm_water_volume.py.
# --------------------------------------------------------------------------

CHART_SURFACE = "#fcfcfb"
INK_PRIMARY = "#0b0b0b"
INK_SECONDARY = "#52514e"
INK_MUTED = "#898781"
GRIDLINE = "#e1e0d9"
AXIS_LINE = "#c3c2b7"
DIVERGING_CMAP = "RdBu_r"  # blue (cold/draw-down side) <-> red (warm/build-up side)
IMPLIED_COLOR = "#2a78d6"  # categorical slot 1 blue, for the SST-pattern-implied line


# --------------------------------------------------------------------------
# Download / load ERSST
# --------------------------------------------------------------------------


def _ensure_ersst_download(path: Path, url: str, force: bool = False) -> None:
    """Download `url` to `path` if it isn't already there (or force=True),
    with the same defensive checks used for the ORAS5 downloads: reject an
    empty response, auto-detect an HTML error page saved with a .nc name,
    and verify the NetCDF magic bytes before trusting the file.
    """
    if path.exists() and not force:
        size_mb = path.stat().st_size / 1e6
        print(f"Found existing {path} ({size_mb:.1f} MB) -- skipping download "
              f"(set FORCE_REDOWNLOAD=True to re-fetch).")
    else:
        print(f"Downloading {url} -> {path} (~155 MB, may take a few minutes)...")
        try:
            urllib.request.urlretrieve(url, path)
        except urllib.error.URLError as exc:
            sys.exit(
                f"Failed to download {url}: {exc}\n"
                "If your network blocks this host, download sst.mnmean.nc "
                "manually from https://psl.noaa.gov/data/gridded/data.noaa.ersst.v5.html "
                f"and place it at {path}."
            )
        print(f"Downloaded {path.stat().st_size / 1e6:.1f} MB.")

    with open(path, "rb") as f:
        head = f.read(8)

    if head == b"":
        sys.exit(f"{path} is empty (0 bytes) -- the download never retrieved any content.")
    if head.lstrip().startswith(b"<"):
        sys.exit(
            f"{path} looks like an HTML/XML error page, not NetCDF -- the "
            "download URL likely returned an error page. Try downloading "
            "sst.mnmean.nc manually (see the URL in the error above)."
        )
    is_classic = head[:3] == b"CDF"
    is_hdf5 = head[:8] == b"\x89HDF\r\n\x1a\n"
    if not (is_classic or is_hdf5):
        sys.exit(
            f"{path} doesn't start with a recognized NetCDF header "
            f"(got bytes {head!r}) -- the download is likely corrupt or "
            "truncated. Delete it and re-run, or set FORCE_REDOWNLOAD=True."
        )


def _check_netcdf_backends() -> None:
    missing = []
    try:
        import netCDF4  # noqa: F401
    except ImportError:
        missing.append("netCDF4")
    try:
        import h5netcdf  # noqa: F401
    except ImportError:
        missing.append("h5netcdf")
    if len(missing) == 2:
        sys.exit(
            "Neither netCDF4 nor h5netcdf is installed in "
            f"{sys.executable} -- xarray needs at least one NetCDF backend. "
            f"Install one with: {sys.executable} -m pip install netCDF4"
        )


def load_ersst(path: Path) -> tuple[np.ndarray, np.ndarray, pd.DatetimeIndex, np.ndarray]:
    """Return (lon[nx], lat[ny], time[nt], sst[nt, ny, nx]) with lat sorted
    ascending (south to north) and any singleton leftover dimension (ERSST's
    files carry a length-1 'zlev' dimension for historical reasons) squeezed
    out. `sst` is in degC, NaN over land (ERSST's own fill value, which
    xarray converts to NaN automatically on open).
    """
    import xarray as xr

    ds = xr.open_dataset(path)
    if "zlev" in ds.dims:
        ds = ds.squeeze("zlev", drop=True)

    sst_var = "sst"
    if sst_var not in ds.data_vars:
        candidates = [v for v in ds.data_vars if ds[v].ndim >= 3]
        ds.close()
        sys.exit(
            f"{path} has no 'sst' variable (this script expects NOAA "
            "ERSSTv5's standard sst.mnmean.nc layout: a variable named "
            f"'sst' with dims time/lat/lon). Variables with >=3 dims found "
            f"in this file: {candidates or list(ds.data_vars)}. If your "
            "local copy uses a different variable name, change sst_var in "
            "load_ersst()."
        )

    ds = ds.sortby("lat")
    lon = ds["lon"].values
    lat = ds["lat"].values
    time = pd.DatetimeIndex(ds["time"].values)
    sst = ds[sst_var].values.astype(float)  # (time, lat, lon)
    ds.close()
    return lon, lat, time, sst


# --------------------------------------------------------------------------
# Core numeric routines (unit-tested against synthetic data separately --
# see the accompanying test in the development notes; identical logic here)
# --------------------------------------------------------------------------


def build_design_matrix(time_index: pd.DatetimeIndex) -> tuple[np.ndarray, list[str]]:
    """12 monthly-climatology indicator columns + linear + quadratic trend
    (in years elapsed since time_index[0], so the trend terms are in
    degC/yr and degC/yr^2)."""
    n = len(time_index)
    months = time_index.month.to_numpy()
    monthly = np.zeros((n, 12))
    for m in range(1, 13):
        monthly[:, m - 1] = (months == m).astype(float)
    years_elapsed = np.asarray((time_index - time_index[0]).days / 365.25)
    design = np.column_stack([monthly, years_elapsed, years_elapsed**2])
    names = [f"month_{m}" for m in range(1, 13)] + ["linear_yr", "quad_yr2"]
    return design, names


def fit_seasonal_trend(
    full_time: pd.DatetimeIndex,
    data_2d: np.ndarray,
    ref_start: str,
    ref_end: str,
) -> tuple[np.ndarray, np.ndarray]:
    """OLS-fit each column of `data_2d` (n_time, n_grid) against the
    seasonal+trend design matrix, using only rows within [ref_start,
    ref_end], then evaluate that fit across the FULL record and return
    (fitted_full, residual_full). Grid cells with a complete reference-
    period record are fit in one vectorized lstsq call; cells with a
    partial reference-period record (some but not all months present) fall
    back to an individual per-cell fit so a few missing months don't
    discard an otherwise-good ocean point; cells with no reference-period
    data at all (land) stay NaN throughout.
    """
    design_full, _ = build_design_matrix(full_time)
    in_ref = np.asarray(
        (full_time >= pd.Timestamp(ref_start)) & (full_time <= pd.Timestamp(ref_end))
    )
    design_ref = design_full[in_ref]
    data_ref = data_2d[in_ref]

    fitted_full = np.full_like(data_2d, np.nan)

    valid_ref = ~np.isnan(data_ref)
    any_valid_ref = valid_ref.any(axis=0)
    complete_ref = valid_ref.all(axis=0)

    if complete_ref.any():
        coeffs, *_ = np.linalg.lstsq(design_ref, data_ref[:, complete_ref], rcond=None)
        fitted_full[:, complete_ref] = design_full @ coeffs

    partial = any_valid_ref & ~complete_ref
    n_params = design_ref.shape[1]
    for j in np.flatnonzero(partial):
        rows = valid_ref[:, j]
        if rows.sum() < n_params:
            continue
        coeffs_j, *_ = np.linalg.lstsq(design_ref[rows], data_ref[rows, j], rcond=None)
        fitted_full[:, j] = design_full @ coeffs_j

    residual_full = data_2d - fitted_full
    return fitted_full, residual_full


def regression_map(
    predictor: pd.Series,
    sst_anom_2d: np.ndarray,
    sst_time: pd.DatetimeIndex,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, int]:
    """Regress every column (grid cell) of `sst_anom_2d` (n_time, n_grid)
    onto `predictor` (a date-indexed Series, already standardized to unit
    std by the caller) over their common, non-missing months. Returns
    (slope_map, pvalue_map, n_used_map, n_common_predictor_months) -- NaN
    (land) columns and cells with <10 valid overlapping months stay NaN.
    """
    common_idx = predictor.index.intersection(sst_time)
    if len(common_idx) < 10:
        raise ValueError(f"Only {len(common_idx)} months of overlap between the predictor and SST record.")

    pred_aligned = predictor.reindex(common_idx).to_numpy(dtype=float)
    time_pos = sst_time.get_indexer(common_idx)
    sst_common = sst_anom_2d[time_pos, :]

    valid_pred = ~np.isnan(pred_aligned)
    pred_aligned = pred_aligned[valid_pred]
    sst_common = sst_common[valid_pred, :]
    x_full = pred_aligned - pred_aligned.mean()

    n_grid = sst_common.shape[1]
    slope_map = np.full(n_grid, np.nan)
    pvalue_map = np.full(n_grid, np.nan)
    n_used_map = np.zeros(n_grid, dtype=int)

    for j in range(n_grid):
        y = sst_common[:, j]
        valid = ~np.isnan(y)
        n = int(valid.sum())
        if n < 10:
            continue
        xj = x_full[valid]
        xj = xj - xj.mean()
        yj = y[valid] - y[valid].mean()
        sxxj = np.sum(xj**2)
        if sxxj == 0:
            continue
        slope = np.sum(xj * yj) / sxxj
        resid = yj - slope * xj
        dof = n - 2
        if dof < 1:
            continue
        s2 = np.sum(resid**2) / dof
        se_slope = np.sqrt(s2 / sxxj) if s2 > 0 else 0.0
        tval = slope / se_slope if se_slope > 0 else np.inf
        pval = 2 * stats.t.sf(np.abs(tval), dof)
        slope_map[j] = slope
        pvalue_map[j] = pval
        n_used_map[j] = n

    return slope_map, pvalue_map, n_used_map, len(pred_aligned)


def detrend_linear_quadratic(series: pd.Series) -> pd.Series:
    """Remove a linear + quadratic trend in time from `series` (step 1 of
    the methodology above). Unlike fit_seasonal_trend's SST detrending,
    there's no separate reference period here -- WWV's own record (ORAS5,
    1979-present) is short enough that the trend is fit over the series'
    own non-missing months and evaluated at those same months. Returns the
    residual (same index as `series`, NaN where `series` was NaN).
    """
    t = np.asarray((series.index - series.index[0]).days / 365.25)
    design = np.column_stack([np.ones_like(t), t, t**2])
    y = series.to_numpy(dtype=float)
    valid = ~np.isnan(y)
    if valid.sum() < design.shape[1] + 1:
        raise ValueError(
            f"{series.name!r}: only {int(valid.sum())} non-missing months, "
            "not enough to fit a linear+quadratic trend."
        )
    coeffs, *_ = np.linalg.lstsq(design[valid], y[valid], rcond=None)
    fitted = design @ coeffs
    return pd.Series(y - fitted, index=series.index, name=f"{series.name}_detrended")


def centered_diff(series: pd.Series, dt_months: float = 1.0) -> pd.Series:
    """Centered time finite difference of `series` -- identical logic to
    plot_warm_water_volume.compute_centered_diff, duplicated here (applied
    to a single Series rather than a whole DataFrame) so this script stays
    runnable on its own. `series` must already be on a continuous monthly
    grid (see main() -- it's reindexed before this is called) so positional
    neighbors really are 1 month apart.
    """
    y = series.to_numpy(dtype=float)
    d = np.full_like(y, np.nan)
    d[1:-1] = (y[2:] - y[:-2]) / (2.0 * dt_months)
    return pd.Series(d, index=series.index, name=f"{series.name}_ddt")


def project_onto_pattern(pattern_flat: np.ndarray, sst_anom_2d: np.ndarray) -> np.ndarray:
    """Step 2 of the methodology above: at every month t, find the
    least-squares scalar amplitude PC(t) that best reconstructs
    sst_anom_2d[t, :] as PC(t) * pattern_flat, restricted to the grid
    cells where pattern_flat is defined (non-NaN -- i.e. ocean cells the
    regression map actually fit). This is exactly the projection used to
    build a Principal Component time series from an EOF spatial pattern:

        PC(t) = sum_x[pattern(x) * SST(t,x)] / sum_x[pattern(x)^2]

    with the sums restricted, per month, to grid cells valid in both the
    pattern and that month's SST field (handles any stray missing SST
    months without discarding the whole month). Since pattern_flat is in
    degC per 1 predictor-std, PC(t) comes out in the same "predictor
    std-equivalent" units.
    """
    valid_pattern = ~np.isnan(pattern_flat)
    p = np.where(valid_pattern, pattern_flat, 0.0)
    row_valid = (~np.isnan(sst_anom_2d)) & valid_pattern[None, :]
    data = np.where(np.isnan(sst_anom_2d), 0.0, sst_anom_2d)

    numer = (data * p[None, :]).sum(axis=1)
    denom = (row_valid * (p[None, :] ** 2)).sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        pc = numer / denom
    pc[denom == 0] = np.nan
    return pc


def regress_timeseries(predictor: pd.Series, target: pd.Series) -> dict:
    """Step 3 of the methodology above: simple OLS of target ~ a +
    b*predictor over their common, non-missing months. Returns a dict with
    slope, intercept, correlation r, r-squared (fraction of the TARGET's
    variance explained -- step 4), a two-sided p-value on the slope
    (t-test), and n.
    """
    common = predictor.index.intersection(target.index)
    x = predictor.reindex(common).to_numpy(dtype=float)
    y = target.reindex(common).to_numpy(dtype=float)
    valid = ~np.isnan(x) & ~np.isnan(y)
    x, y = x[valid], y[valid]
    n = len(x)
    if n < 10:
        raise ValueError(f"Only {n} overlapping non-missing months between predictor and target.")

    xc = x - x.mean()
    yc = y - y.mean()
    sxx = np.sum(xc**2)
    slope = np.sum(xc * yc) / sxx
    intercept = y.mean() - slope * x.mean()
    resid = yc - slope * xc
    dof = n - 2
    s2 = np.sum(resid**2) / dof if dof > 0 else np.nan
    se_slope = np.sqrt(s2 / sxx) if s2 > 0 else 0.0
    tval = slope / se_slope if se_slope > 0 else np.inf
    pval = 2 * stats.t.sf(np.abs(tval), dof) if dof > 0 else np.nan
    r = float(np.corrcoef(x, y)[0, 1])
    return {"slope": slope, "intercept": intercept, "r": r, "r2": r**2, "pvalue": pval, "n": n}


def build_implied_cumulative(
    pc_series: pd.Series,
    original_tendency: pd.Series,
    fit: dict,
) -> tuple[pd.Series, pd.Series]:
    """Reconstruct two directly comparable cumulative time series, both
    zeroed at t=0 (their first common, non-missing month):

      - 'actual': running cumulative sum of the real, undetrended WWV
        tendency itself -- re-integrating the observed tendency back into
        an anomaly-like trajectory (up to the additive constant fixed by
        the t=0 zeroing).
      - 'implied': running cumulative sum of the tendency IMPLIED by the
        SST pattern's projection time series -- intercept + slope*PC(t),
        using the slope/intercept from `fit` (the same
        regress_timeseries(pc_series, original_tendency) result used for
        r^2). Since that regression is in the real tendency's own units
        (km^3/month), this is directly comparable to 'actual'.

    Both series are cumulative sums over their common index (a handful of
    interior missing months, if any, are treated as "no accumulated
    change" that month rather than breaking the running sum). Comparing
    the two shows how much of the real WWV variability -- including its
    long-term trend, since both curves accumulate that too, but especially
    the shorter-term wiggles riding on top of it -- the diagnosed SST
    pattern's projection can reconstruct on its own.
    """
    common = pc_series.index.intersection(original_tendency.index).sort_values()
    pc = pc_series.reindex(common)
    actual_tendency = original_tendency.reindex(common)
    implied_tendency = fit["intercept"] + fit["slope"] * pc

    actual_cum = actual_tendency.fillna(0.0).cumsum()
    implied_cum = implied_tendency.fillna(0.0).cumsum()

    # Zero both at t=0 (the first common month) per the request, rather
    # than leaving in whatever that first month's own tendency value was.
    actual_cum = actual_cum - actual_cum.iloc[0]
    implied_cum = implied_cum - implied_cum.iloc[0]

    actual_cum.name = "actual_cumulative"
    implied_cum.name = "implied_cumulative"
    return actual_cum, implied_cum


# --------------------------------------------------------------------------
# WWV predictor series
# --------------------------------------------------------------------------


def load_wwv_diff_csv(csv_path: Path) -> pd.DataFrame:
    if not csv_path.exists():
        sys.exit(
            f"Couldn't find {csv_path.resolve()}. Run oras5_warm_water_volume.py "
            "and then plot_warm_water_volume.py first -- the latter writes "
            "this file as part of its centered-time-finite-difference step."
        )
    df = pd.read_csv(csv_path, index_col="date", parse_dates=["date"])
    return df.sort_index()


def load_wwv_anomaly_csv(csv_path: Path) -> pd.DataFrame:
    if not csv_path.exists():
        sys.exit(
            f"Couldn't find {csv_path.resolve()}. Run oras5_warm_water_volume.py "
            "and then plot_warm_water_volume.py first -- the latter writes "
            "this file (the plain anomaly, before differencing)."
        )
    df = pd.read_csv(csv_path, index_col="date", parse_dates=["date"])
    return df.sort_index()


def _prettify_region(code: str) -> str:
    import re
    code = re.sub(r"(\d+)([NS])", r"\1°\2", code)
    return code.replace("-", " to ")


def _parse_wwv_diff_column(col: str) -> tuple[int, str] | None:
    import re
    m = re.match(r"^WWV_(\d+)C_(.+)_m3_ddt$", col)
    if not m:
        return None
    return int(m.group(1)), m.group(2)


# --------------------------------------------------------------------------
# Plotting
# --------------------------------------------------------------------------


def plot_region_regression(
    lon: np.ndarray,
    lat: np.ndarray,
    slope_maps: dict[int, np.ndarray],  # {threshold: (ny, nx) slope map}
    pvalue_maps: dict[int, np.ndarray],
    region_code: str,
    output_dir: Path,
    vmax: float,
    skill: dict[int, dict] | None = None,  # {threshold: regress_timeseries() result}
) -> Path:
    """One figure per region: one stacked map per temperature threshold
    found for that region, showing SST anomaly (degC) regressed onto that
    threshold's standardized, DETRENDED WWV-tendency series (step 1),
    hatched where not significant at alpha=%.2f. If `skill` is given, each
    subplot's title is annotated with r^2 and p-value from regressing the
    real, undetrended WWV tendency onto the pattern's projection time
    series (steps 2-4) -- the fraction of real WWV-tendency variance this
    structure actually explains.
    """ % ALPHA
    thresholds = sorted(slope_maps.keys())
    pretty_region = _prettify_region(region_code)

    subplot_kw = {}
    if HAVE_CARTOPY:
        proj = ccrs.PlateCarree(central_longitude=180)
        subplot_kw = {"projection": proj}
        transform = ccrs.PlateCarree()
    else:
        transform = None

    # 2-column grid (1 column only if there's just a single threshold) --
    # keeps each panel roughly square instead of one long stack, which is
    # also why the title is split into two short lines below rather than
    # one line that would overflow a narrower panel.
    ncols = 2 if len(thresholds) > 1 else 1
    nrows = (len(thresholds) + ncols - 1) // ncols

    fig, axes = plt.subplots(
        nrows, ncols, figsize=(6.5 * ncols, 3.8 * nrows), dpi=150,
        subplot_kw=subplot_kw, squeeze=False,
    )
    axes_flat = axes.flatten()
    fig.patch.set_facecolor(CHART_SURFACE)

    mesh = None
    for idx, threshold in enumerate(thresholds):
        row, col = divmod(idx, ncols)
        ax = axes_flat[idx]
        ax.set_facecolor(CHART_SURFACE)
        slope = slope_maps[threshold]
        pval = pvalue_maps[threshold]

        plot_kwargs = dict(cmap=DIVERGING_CMAP, vmin=-vmax, vmax=vmax, shading="auto")
        if HAVE_CARTOPY:
            mesh = ax.pcolormesh(lon, lat, slope, transform=transform, **plot_kwargs)
            ax.add_feature(cfeature.LAND, facecolor=INK_MUTED, zorder=2, alpha=0.25)
            ax.coastlines(color=INK_SECONDARY, linewidth=0.6, zorder=3)
            nonsig = pval >= ALPHA
            if nonsig.any():
                ax.contourf(
                    lon, lat, nonsig.astype(float), levels=[0.5, 1.5],
                    colors="none", hatches=["....."], transform=transform, zorder=4,
                )
            # cartopy's GeoAxes.axhline forbids a `transform` kwarg -- it
            # always draws in the axes' own projected data coordinates,
            # which for PlateCarree means the y-value IS degrees latitude
            # regardless of central_longitude, so this still lands the
            # lines at the correct 20 degN/20 degS.
            ax.axhline(20, color=INK_SECONDARY, linewidth=0.8, linestyle=(0, (4, 3)), zorder=3)
            ax.axhline(-20, color=INK_SECONDARY, linewidth=0.8, linestyle=(0, (4, 3)), zorder=3)
            ax.set_global()
        else:
            mesh = ax.pcolormesh(lon, lat, slope, **plot_kwargs)
            nonsig = pval >= ALPHA
            if nonsig.any():
                ax.contourf(lon, lat, nonsig.astype(float), levels=[0.5, 1.5],
                            colors="none", hatches=["....."], zorder=4)
            ax.axhline(20, color=INK_SECONDARY, linewidth=0.8, linestyle=(0, (4, 3)))
            ax.axhline(-20, color=INK_SECONDARY, linewidth=0.8, linestyle=(0, (4, 3)))
            # Only label the bottom row / left column of the grid so the
            # small multiples don't repeat the same axis label on every
            # panel.
            if row == nrows - 1:
                ax.set_xlabel("Longitude (°E)", color=INK_SECONDARY, fontsize=9)
            if col == 0:
                ax.set_ylabel("Latitude", color=INK_SECONDARY, fontsize=9)
            ax.tick_params(colors=INK_SECONDARY, labelsize=8)
            for spine in ax.spines.values():
                spine.set_color(AXIS_LINE)

        # Two short lines instead of one long one -- with 2 columns each
        # panel is roughly half as wide, so a single "> 10°C -- pattern
        # explains ..." line would overflow.
        title = f"> {threshold}°C"
        if skill is not None and threshold in skill:
            fit = skill[threshold]
            title += f"\nR² = {fit['r2'] * 100:.1f}%  (p = {fit['pvalue']:.1e}, n = {fit['n']})"
        ax.set_title(title, fontsize=10, color=INK_PRIMARY, loc="left", pad=6, linespacing=1.4)

    # Hide any unused trailing panels (e.g. an odd number of thresholds
    # leaves one empty cell in the last row).
    for idx in range(len(thresholds), len(axes_flat)):
        axes_flat[idx].axis("off")

    fig.suptitle(
        f"SST Anomaly Regressed onto Detrended d(WWV Anomaly)/dt — {pretty_region}\n"
        "(°C per 1σ of standardized, detrended WWV tendency; hatching = local "
        f"coefficient not significant at p<{ALPHA}; dashed lines mark 20°N/20°S;\n"
        "per-panel r² is the real, undetrended WWV tendency's variance explained "
        "by projecting unfiltered SST onto this pattern)",
        fontsize=12, color=INK_PRIMARY, fontweight="bold", y=1.0,
    )

    used_axes = axes_flat[: len(thresholds)].tolist()
    cbar = fig.colorbar(mesh, ax=used_axes, orientation="vertical",
                         fraction=0.035, pad=0.03)
    cbar.set_label("Regression coefficient (°C per 1σ, detrended predictor)",
                   color=INK_SECONDARY, fontsize=9)
    cbar.ax.tick_params(colors=INK_SECONDARY, labelsize=8)
    cbar.outline.set_edgecolor(AXIS_LINE)

    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / f"ersst_regression_{region_code.lower().replace('-', '_')}.png"
    fig.savefig(out_path, facecolor=fig.get_facecolor(), bbox_inches="tight")
    if SHOW_PLOTS:
        plt.show()
    plt.close(fig)
    return out_path


def plot_region_cumulative(
    cumulative_by_threshold: dict[int, tuple[pd.Series, pd.Series]],  # {threshold: (actual_cum, implied_cum)}
    skill: dict[int, dict],
    region_code: str,
    output_dir: Path,
) -> Path:
    """One figure per region: one panel per temperature threshold (same
    2-column small-multiple layout as plot_region_regression), each
    showing the actual (solid) vs. SST-pattern-implied (dashed) cumulative
    WWV tendency from build_implied_cumulative(), both zeroed at t=0. This
    is the direct visual test of how much real WWV variability -- trend
    included, since both curves accumulate it, but especially the
    shorter-term wiggles on top of it -- the diagnosed SST pattern can
    reconstruct on its own, complementing the r^2 numbers already
    annotated on the regression maps.
    """
    thresholds = sorted(cumulative_by_threshold.keys())
    pretty_region = _prettify_region(region_code)

    ncols = 2 if len(thresholds) > 1 else 1
    nrows = (len(thresholds) + ncols - 1) // ncols

    fig, axes = plt.subplots(
        nrows, ncols, figsize=(6.5 * ncols, 3.6 * nrows), dpi=150, squeeze=False,
    )
    axes_flat = axes.flatten()
    fig.patch.set_facecolor(CHART_SURFACE)

    for idx, threshold in enumerate(thresholds):
        row, col = divmod(idx, ncols)
        ax = axes_flat[idx]
        ax.set_facecolor(CHART_SURFACE)
        actual_cum, implied_cum = cumulative_by_threshold[threshold]

        ax.xaxis.set_major_locator(mdates.YearLocator(base=5))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
        ax.xaxis.set_minor_locator(mdates.YearLocator(base=1))
        ax.grid(True, which="major", axis="both", color=GRIDLINE, linewidth=0.8, zorder=0)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color(AXIS_LINE)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(axis="y", which="major", colors=INK_SECONDARY, labelsize=8)
        ax.tick_params(axis="x", which="major", colors=INK_SECONDARY, labelsize=8,
                        direction="in", length=5)
        ax.tick_params(axis="x", which="minor", colors=AXIS_LINE, direction="in", length=3)
        ax.axhline(0.0, color=AXIS_LINE, linewidth=1.0, zorder=1)

        ax.plot(actual_cum.index, actual_cum.to_numpy(), color=INK_PRIMARY,
                 linewidth=1.8, solid_capstyle="round", zorder=3)
        ax.plot(implied_cum.index, implied_cum.to_numpy(), color=IMPLIED_COLOR,
                 linewidth=1.8, linestyle=(0, (6, 3)), zorder=3)

        if row == nrows - 1:
            ax.set_xlabel("Date", color=INK_SECONDARY, fontsize=9)
        if col == 0:
            ax.set_ylabel("Cumulative tendency (km³)", color=INK_SECONDARY, fontsize=9)

        title = f"> {threshold}°C"
        fit = skill.get(threshold)
        if fit is not None:
            title += f"\nR² = {fit['r2'] * 100:.1f}%  (p = {fit['pvalue']:.1e}, n = {fit['n']})"
        ax.set_title(title, fontsize=10, color=INK_PRIMARY, loc="left", pad=6, linespacing=1.4)

    for idx in range(len(thresholds), len(axes_flat)):
        axes_flat[idx].axis("off")

    legend_handles = [
        Line2D([0], [0], color=INK_PRIMARY, linewidth=1.8, label="Actual (undetrended tendency)"),
        Line2D([0], [0], color=IMPLIED_COLOR, linewidth=1.8, linestyle=(0, (6, 3)),
               label="Implied by SST pattern"),
    ]
    # Below the grid rather than in a corner -- a top-corner legend collides
    # with that panel's own two-line title once there's more than one row.
    fig.legend(handles=legend_handles, loc="lower center", bbox_to_anchor=(0.5, -0.02),
               ncol=2, frameon=False, fontsize=9, labelcolor=INK_PRIMARY)

    fig.suptitle(
        f"Cumulative WWV Tendency: Actual vs. SST-Pattern-Implied — {pretty_region}\n"
        "(both series are cumulative sums, zeroed at t=0 / first common month; "
        "comparing their shapes shows how much real WWV variability the pattern reconstructs)",
        fontsize=12, color=INK_PRIMARY, fontweight="bold", y=1.0,
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / f"ersst_cumulative_{region_code.lower().replace('-', '_')}.png"
    fig.savefig(out_path, facecolor=fig.get_facecolor(), bbox_inches="tight")
    if SHOW_PLOTS:
        plt.show()
    plt.close(fig)
    return out_path


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------


def main():
    _check_netcdf_backends()

    wwv_diff = load_wwv_diff_csv(WWV_DIFF_CSV)
    wwv_anomaly = load_wwv_anomaly_csv(WWV_ANOMALY_CSV)

    by_region: dict[str, dict[int, str]] = {}
    for col in wwv_diff.columns:
        parsed = _parse_wwv_diff_column(col)
        if parsed is None:
            continue
        threshold, region = parsed
        by_region.setdefault(region, {})[threshold] = col
    if not by_region:
        sys.exit(
            f"No WWV_<N>C_<region>_m3_ddt columns found in {WWV_DIFF_CSV}. "
            "Re-run the updated plot_warm_water_volume.py to regenerate it."
        )
    print(f"Loaded WWV tendency series for regions: {list(by_region.keys())}")

    _ensure_ersst_download(ERSST_LOCAL_PATH, ERSST_URL, force=FORCE_REDOWNLOAD)
    print(f"Loading {ERSST_LOCAL_PATH}...")
    lon, lat, sst_time, sst = load_ersst(ERSST_LOCAL_PATH)
    ny, nx = len(lat), len(lon)
    print(f"ERSST grid: {ny} lat x {nx} lon, {len(sst_time)} months "
          f"({sst_time[0].date()} to {sst_time[-1].date()})")

    sst_2d = sst.reshape(len(sst_time), ny * nx)

    print(f"\nFitting seasonal cycle + linear + quadratic trend over "
          f"{REFERENCE_START} to {REFERENCE_END}, applying across the full record...")
    _, sst_anom_2d = fit_seasonal_trend(sst_time, sst_2d, REFERENCE_START, REFERENCE_END)
    print("(this is the 'unfiltered' SST anomaly field used below -- seasonal "
          "cycle + 1930-2020 trend removed, but NOT detrended a second time)")

    print("\nFor each WWV series: detrending (linear+quadratic) its anomaly, "
          "re-differencing to get a detrended tendency, regressing SST onto "
          "it (step 1), projecting unfiltered SST back onto that pattern "
          "(step 2), and regressing the REAL undetrended tendency onto that "
          "projection to get variance explained (steps 3-4)...")

    summary_rows = []
    cumulative_series_by_col: dict[str, pd.Series] = {}
    for region_code, thresholds in by_region.items():
        slope_maps, pvalue_maps, skill, cumulative_by_threshold = {}, {}, {}, {}
        for threshold, ddt_col in thresholds.items():
            anomaly_col = ddt_col[: -len("_ddt")]
            if anomaly_col not in wwv_anomaly.columns:
                sys.exit(
                    f"Expected a matching column {anomaly_col!r} in "
                    f"{WWV_ANOMALY_CSV} for {ddt_col!r} in {WWV_DIFF_CSV}, "
                    "but it wasn't found. Re-run plot_warm_water_volume.py "
                    "to regenerate both CSVs together."
                )

            # --- Step 1: diagnose the structure on DETRENDED data ---
            anomaly_series = wwv_anomaly[anomaly_col].dropna()
            anomaly_detrended = detrend_linear_quadratic(anomaly_series)
            # reindex back onto the full continuous monthly grid before
            # differencing, so centered_diff's positional neighbors really
            # are 1 month apart (gap months, and now the trend-fit months
            # dropped by dropna(), come back as NaN, which centered_diff
            # already propagates correctly around).
            anomaly_detrended_full = anomaly_detrended.reindex(wwv_anomaly.index)
            tendency_detrended = centered_diff(anomaly_detrended_full).dropna()
            predictor_std = (tendency_detrended - tendency_detrended.mean()) / tendency_detrended.std()

            slope_flat, pvalue_flat, n_used_flat, n_common = regression_map(
                predictor_std, sst_anom_2d, sst_time
            )
            print(f"  {ddt_col}: {n_common} detrended-predictor months, "
                  f"{np.sum(~np.isnan(slope_flat))} ocean cells regressed "
                  f"(median n per cell: {np.median(n_used_flat[n_used_flat > 0]):.0f})")

            slope_maps[threshold] = slope_flat.reshape(ny, nx)
            pvalue_maps[threshold] = pvalue_flat.reshape(ny, nx)

            # --- Step 2: project the UNFILTERED SST field onto the pattern ---
            pc = project_onto_pattern(slope_flat, sst_anom_2d)
            pc_series = pd.Series(pc, index=sst_time, name=f"PC_{ddt_col}")

            # --- Step 3-4: regress the REAL, undetrended tendency onto the
            # PC, and report the fraction of its variance explained ---
            original_tendency = wwv_diff[ddt_col].dropna()
            fit = regress_timeseries(pc_series, original_tendency)
            skill[threshold] = fit
            print(f"    -> pattern explains {fit['r2'] * 100:.1f}% of the "
                  f"variance in the real (undetrended) WWV tendency "
                  f"(r={fit['r']:+.3f}, p={fit['pvalue']:.2e}, n={fit['n']})")

            summary_rows.append({
                "region": region_code,
                "threshold_C": threshold,
                "r2": fit["r2"],
                "r": fit["r"],
                "slope": fit["slope"],
                "intercept": fit["intercept"],
                "pvalue": fit["pvalue"],
                "n": fit["n"],
            })

            # Cumulative reconstruction: how much of the real WWV
            # variability does this pattern's projection add up to,
            # starting from t=0?
            actual_cum, implied_cum = build_implied_cumulative(pc_series, original_tendency, fit)
            cumulative_by_threshold[threshold] = (actual_cum, implied_cum)
            cumulative_series_by_col[f"{ddt_col}_actual_cum"] = actual_cum
            cumulative_series_by_col[f"{ddt_col}_implied_cum"] = implied_cum

        # Shared color scale across the thresholds within a region, robust
        # to outliers, so the panels are visually comparable.
        all_slopes = np.concatenate([m[~np.isnan(m)].ravel() for m in slope_maps.values()])
        vmax = np.nanpercentile(np.abs(all_slopes), 99) if all_slopes.size else 1.0
        vmax = max(vmax, 1e-6)

        out_path = plot_region_regression(
            lon, lat, slope_maps, pvalue_maps, region_code, OUTPUT_DIR, vmax, skill=skill
        )
        print(f"  wrote {out_path}")

        out_path = plot_region_cumulative(cumulative_by_threshold, skill, region_code, OUTPUT_DIR)
        print(f"  wrote {out_path}")

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    summary_path = OUTPUT_DIR / "ersst_pattern_variance_explained.csv"
    pd.DataFrame(summary_rows).to_csv(summary_path, index=False)
    print(f"\nWrote variance-explained summary to {summary_path}")

    cumulative_csv_path = OUTPUT_DIR / "ersst_cumulative_reconstruction.csv"
    pd.DataFrame(cumulative_series_by_col).to_csv(cumulative_csv_path)
    print(f"Wrote actual-vs-implied cumulative series to {cumulative_csv_path}")

    print(f"\nDone. Not sure which map is cleanest yet -- inspect all "
          f"{sum(len(t) for t in by_region.values())} panels in {OUTPUT_DIR.resolve()} "
          "and pick whichever region/threshold shows the tightest tropical pattern "
          "and highest variance explained for the paper.")


if __name__ == "__main__":
    main()
