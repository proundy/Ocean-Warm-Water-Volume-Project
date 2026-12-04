"""
era5_wind_mod_early_late.py

Companion to era5_wind_mechanism.py (static wind regressions) and to
modulation_regression_sst_pattern.py / modulation_regression_sst_pattern_
amplitude_constrained.py (time-varying SST patterns). Imports all three
rather than duplicating them.

WHAT THIS ANSWERS
------------------
era5_wind_mechanism.py regresses ERA5 10m wind SPEED anomaly onto the WWV
tendency with ONE static map per calendar month and outlines the band of
ocean whose SST is within +/- a half-width of each WWV threshold (the
"outcrop" of that isotherm). Two things are static there that need not be:

  (1) the wind pattern itself may have changed over the record, and
  (2) the isotherm's location may differ between the early and late part of
      the record. If the outcrop region migrates poleward, the wind
      regression that sits over "the outcrop" at the start of the record is
      not over the same water at the end.

This script therefore:

  A. fits the SAME quadratic-in-time MODULATION REGRESSION the SST scripts
     use (modulation_regression_map_by_month(), same EPOCH, same covariance
     and variance polynomial degrees, same predictor: the real, undetrended
     WWV tendency standardized to unit std) to the ERA5 wind speed anomaly
     instead of SST, and evaluates the fitted wind pattern at an EARLY and
     a LATE time (modulated_slope_at_time());

  B. defines "early" and "late" EXACTLY as the SST scripts do: t_early =
     the latest start, and t_late = the earliest end, of any calendar
     month's fitted time range (no extrapolation for any month). The range
     is first derived from the predictor and ERSST (what the SST figures
     use); if the ERA5 file does not cover as much of the record, the
     wind-limited range is used and a note is printed. EARLY_DATE /
     LATE_DATE can override both;

  C. re-locates the outcrop at each of those two times (see OUTCROP_MODES
     below for the two definitions);

  D. quantifies the migration: the POLEWARD WARM EDGE of each threshold's
     isotherm (the most poleward ocean cell, at each longitude, that is at
     or above the threshold and is followed poleward by a cell below it --
     linearly interpolated -- so land- or boundary-blocked cells do not
     count as edges), as a median over longitudes, per hemisphere, for the
     globe and for BASINS, early vs late, by calendar month; plus a year-by-
     year series with a linear trend. Positive shift = poleward in both
     hemispheres;

  E. reports, per month, the wind signal across the outcrop at each time:
     band-mean modulated slope (m/s per 1 sigma of the standardized
     tendency; the entrainment mechanism predicts NEGATIVE), the same as a
     percent of the background wind speed in the band (the fitted wind
     speed at that time), and the concentration ratio (in-band mean
     |slope| / out-of-band mean |slope| within the region's latitude band).

WHERE THE OUTCROP IS LOCATED (OUTCROP_MODES)
---------------------------------------------
"pattern" (default) -- THE SAME CONDITION AS THE WIND MAP. The SST field the
    isotherm band and line are cut from is the reference-period climatological
    SST of that calendar month PLUS OUTCROP_PATTERN_SIGMA x the SST regression
    pattern of the same pathway evaluated at the same time: the modulated SST
    pattern (the one the early/late SST maps show; fitted here to ERSST with the
    same predictor, EPOCH and polynomial degrees) at t_early or t_late, and, for
    the amplitude-constrained variants, the amplitude-constrained SST pattern
    of the same power. OUTCROP_PATTERN_SIGMA = +1 is the WWV-building condition
    (the sign convention of the regressions); -1 gives the draining condition.
    The area-weighted mean of the SST pattern is removed exactly as in the SST
    scripts (SST_PATTERN_REMOVE_AREA_MEAN). The climatology is FIXED, so the
    early/late difference of the outcrop here is the evolution of the
    condition-associated pattern, not the warming of the background state.
"background" -- the original definition: the SST BACKGROUND at that time (fitted
    seasonal cycle + trend, or a local multi-year mean; SST_BACKGROUND_MODE),
    which says where the isotherm lies in the climate of that epoch but not
    where it lies under the WWV-tendency condition. Its year-by-year series
    answers "is the isotherm migrating poleward with warming".
Either or both can be run (OUTCROP_MODES = ("pattern", "background")); files of the
pattern definition carry an "ocp" tag, those of the background definition have none.

FIGURES (all through m.abbreviate_filename(); thr = WWV threshold; the
region tag is the same as in the other wind figures; <oc> is "_ocp" for the
pattern outcrop, empty for the background outcrop)
-------------------------------------------------------------------------
  e5_wd_mod_rg_by_mo_<region>_thr<T><oc>_early.png / _late.png
  e5_wd_mod_rg_by_seas_<region>_thr<T><oc>_early.png / _late.png
      calendar-month (4 x 3) and four-season (2 x 2, publication) maps of the
      modulated wind-speed regression at that time, with the outcrop band (blue
      outline) and the exact isotherm (black line).
  e5_wd_mod_rg_by_mo_... / ..._by_seas_..._diff.png
      late minus early wind regression (shading), with the early (dashed) and
      late (solid) isotherm band outlines and isotherm lines.
  e5_wd_mod_edge_lat_<region><oc>.png
      poleward warm-edge latitude by calendar month, early vs late, per
      hemisphere, one row per threshold, annual-mean shift in each title.
  e5_wd_mod_edge_lat_ser_<region><oc>.png
      annual-mean edge latitude, year by year, with linear trend.
  e5_wd_mod_edge_shift_basins_<region><oc>.png
      annual-mean poleward shift by basin and hemisphere.
  e5_wd_mod_bnd_mean_slope_<region><oc>.png, ..._pct_mod_..., ..._conc_rat_...
      early-vs-late monthly bars of the three wind diagnostics above.
CSVs (an "outcrop" column says which definition a row belongs to): e5_wd_mod_bnd_stats.csv,
e5_wd_mod_edge_lat.csv, e5_wd_mod_edge_lat_ser.csv, e5_wd_mod_edge_shift.csv. The shift
CSV also gives, for the pattern outcrop, how far the +sigma SST pattern displaces the
isotherm edge from the climatological edge (early and late).

MODULATION_VARIANTS = ("unconstrained",) uses the plain modulation
regression (modulation_regression_sst_pattern.py). Add 1 and/or 2 for the
amplitude-constrained variants (modulation_regression_sst_pattern_
amplitude_constrained.py, power 1 / power 2); they reuse the same fitted
patterns (only the evaluation differs), so the cost is figures, not fits.
Their files carry a "cp1" / "cp2" tag; in pattern mode the SST pattern of the
outcrop is evaluated with the same constraint.

GLOBAL-EFFECT TEST (RUN_GLOBAL_EFFECT_TEST)
--------------------------------------------
Local significance is not the right question for the wind pattern: its aggregate effect
does not require any one cell to be significant. Instead the outcrop statistics are
compared with surrogates. PRIMARY: band-mean coefficient (per month, annual mean, number
of negative months), percent modulation, and the AREA-INTEGRATED response (coefficient x
cell area summed over the band, the amount of exposed water the response acts on), each at
the early and late dates and as a late-minus-early change. SECONDARY (outcrop specificity,
not efficacy -- a broad-region signal would act on the outcrop just as well): in-band minus
out-of-band contrast and the concentration ratio vs. its chance level; they stay in the
CSVs and get figures only with PLOT_SPECIFICITY_DIAGNOSTICS = True. A MAGNITUDE test needs no
sign coherence: the band's mean |coefficient| (and its "sign coherence", |band mean| / mean
|coefficient|) against the surrogates, early and late, plus its late-minus-early change.
LOCAL significance of the modulated maps has no OLS p-value, so it is taken from the surrogates:
a band cell is locally significant when its slope is unusually large (p < m.ALPHA) against the
same cell's slopes from the random-phase surrogates (w.surrogate_local_significance(), which
respects autocorrelation). The fraction of band cells so flagged, early and late, is compared
with the same fraction in the surrogates (centred near ALPHA by construction, with a spread set
by spatial coherence) -- a field-significance test; see e5_wd_mod_..._local_sig_frac_... . The observed values are
compared with
N_SURROGATES Fourier surrogates of the standardized WWV tendency (same spectrum, random
phases). Each surrogate goes through the FULL modulation regression (windowed covariance
and variance fits in time, log-variance smearing, optional area-mean removal, optional
amplitude constraint), evaluated at the early and late dates, with each date's outcrop
band held fixed; the observed series is row 0 of the same computation, which matches
mod.modulation_regression_map_by_month()/modulated_slope_at_time() to ~1e-14. One
surrogate set serves all months, dates and statistics. The LATE-MINUS-EARLY CHANGE of each
statistic is formed per surrogate, so it tests whether a change in the outcrop response
exceeds what a stationary series of the same spectrum produces by chance (the surrogates
have no built-in variance modulation, so this is the demanding null for the change).
Gray bars on the early/late figures are the surrogate range; panel text gives the
aggregate p-values; e5_wd_mod_glb_effect_tests.csv has one row per
region/threshold/outcrop/variant for early, late and late_minus_early;
e5_wd_mod_bnd_change.csv has the per-month changes with envelopes and p-values; new
figures: ..._bnd_contrast_... (in-band minus out-of-band) and ..._bnd_change_... (late
minus early).

CAVEATS (also worth stating in the paper)
-------------------------------------------
* Quadratic-in-time patterns are smooth by construction and least certain
  at the record ends, which is exactly where early and late sit. There is
  no significance hatching on the modulated maps (as for the SST early/late
  maps); the slope here is a fit, not a test.
* The pattern outcrop scales a regression pattern by OUTCROP_PATTERN_SIGMA; it
  is the isotherm position associated with a 1-sigma tendency, not an
  observed state. Because regression is linear, the displacement from the
  climatological isotherm is proportional to OUTCROP_PATTERN_SIGMA.
* The fitted SST background ("background" mode) extrapolates the reference-
  period quadratic trend a few years past REFERENCE_END; use "window" to
  check. Its edge-latitude time series is deterministic given that
  background, so its trend carries no sampling uncertainty by itself.
* ERSST is 2 degrees: a half-cell (1 degree) shift is not resolved in any
  single month, but medians over longitudes and annual means do resolve
  smaller systematic displacements.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

import ersst_wwv_regression_detrended_projection as m
import modulation_regression_sst_pattern as mod
import era5_wind_mechanism as w

# --------------------------------------------------------------------------
# CONFIG
# --------------------------------------------------------------------------

OUTPUT_DIR = m.OUTPUT_DIR

# "unconstrained" and/or 1 / 2 (amplitude-constrained power); see docstring.
MODULATION_VARIANTS = ("unconstrained",)

# How the isotherm outcrop is located -- "pattern" and/or "background"; see the
# docstring section WHERE THE OUTCROP IS LOCATED.
OUTCROP_MODES = ("pattern",)

# Pattern outcrop: predictor amplitude (in standard deviations of the standardized WWV
# tendency) at which the SST pattern is added to the climatology. +1 = volume building up
# (the sign convention of every regression here), -1 = draining.
OUTCROP_PATTERN_SIGMA = 1.0

# Remove the area-weighted spatial mean of the fitted SST pattern, as the SST modulation
# scripts do (it is "a global-mean SST index riding along"). Keep True for the SST pattern
# to match the early/late SST maps.
SST_PATTERN_REMOVE_AREA_MEAN = True

# The SST scripts remove the area-weighted spatial mean of the fitted SST
# pattern (it is "a global-mean SST index riding along"). A spatially
# uniform wind-speed signal is not obviously uninteresting, so the default
# here keeps it.
WIND_REMOVE_AREA_MEAN = False

EPOCH = mod.EPOCH
VARIANCE_FIT_DEGREE = mod.VARIANCE_FIT_DEGREE
COV_FIT_DEGREE = mod.COV_FIT_DEGREE
MONTH_WINDOW_RADIUS = m.MONTH_WINDOW_RADIUS

# Map layouts for the early/late/difference wind maps -- same options as the
# main script's MAP_LAYOUTS: "seasons" = simplified 2x2 publication figure of
# m.PUBLICATION_MONTHS (DJF/MAM/JJA/SON with the default 3-month windows),
# "months" = the full 12-month grid. Defaults follow the main script; set
# e.g. MAP_LAYOUTS = ("seasons",) here to override.
MAP_LAYOUTS = tuple(m.MAP_LAYOUTS)

# Optional overrides (pd.Timestamp or "YYYY-MM"); None = match the SST
# scripts' early/late definition.
EARLY_DATE = None
LATE_DATE = None

# "background" outcrop only -- how the SST background (for locating the isotherm) is built at time t:
#   "fitted": seasonal cycle + linear + quadratic trend from
#             m.fit_seasonal_trend() (same fit that defines the SST
#             anomalies), read at the date nearest t for each calendar month;
#   "window": mean of the raw SST for that calendar month within
#             +/- SST_WINDOW_YEARS of t (clipped at the record ends).
SST_BACKGROUND_MODE = "fitted"
SST_WINDOW_YEARS = 5

# Half-width (degC) of the outcrop tolerance band: cells whose SST (see OUTCROP_MODES) is
# within this many degrees of the threshold. Set to 1.0 here (the static
# era5_wind_mechanism.py uses its own ISOTHERM_BAND_HALF_WIDTH_C, 2.0 by
# default, and is not affected). On the 2-degree ERSST grid a narrower band
# can shrink to a cell or two in months/regions with a steep SST gradient;
# n_cells in the band-stats CSV says how many cells each value rests on.
ISOTHERM_BAND_HALF_WIDTH_C = 1.0

# Longitude ranges (deg E, 0-360) used to split the edge-latitude statistics.
BASINS = {
    "Pacific": [(120.0, 290.0)],
    "Indian": [(20.0, 120.0)],
    "Atlantic": [(290.0, 360.0), (0.0, 20.0)],
}
MIN_EDGE_LONGITUDES = 3        # fewer valid longitudes than this -> edge NaN
MIN_VALID_YEAR_FRACTION = 0.9  # months used in the annual mean of the time series

SHOW_PLOTS = False

EARLY_COLOR = m.INDEX_LINE_COLORS[1]   # orange
LATE_COLOR = m.INDEX_LINE_COLORS[0]    # blue
BAND_COLOR = m.IMPLIED_COLOR
ISOTHERM_COLOR = m.INK_PRIMARY


# GLOBAL-EFFECT (SURROGATE) TEST of the outcrop-averaged wind statistics, at the early and
# late dates and for their late-minus-early change. Same design as the static script
# (see era5_wind_mechanism.py, "GLOBAL-EFFECT TEST"): the standardized WWV tendency is
# replaced by phase-randomized surrogates with the same spectrum, the full modulation
# regression (covariance and variance polynomial fits in time, variance smearing, optional
# area-mean removal and amplitude constraint) is re-run on each surrogate, and the outcrop
# band at each date is held FIXED.
RUN_GLOBAL_EFFECT_TEST = w.RUN_GLOBAL_EFFECT_TEST
N_SURROGATES = w.N_SURROGATES
SURROGATE_SEED = w.SURROGATE_SEED
SURROGATE_CHUNK = 250
NULL_CI_PERCENT = w.NULL_CI_PERCENT
# Concentration ratio and in-band minus out-of-band contrast measure outcrop SPECIFICITY (is the
# outcrop special?), not whether the wind signal over it is large enough to matter, so they stay as
# CSV columns and get figures only if this is True. Primary results: band-mean coefficient, percent
# modulation, area-integrated response, and the late-minus-early change of each.
PLOT_SPECIFICITY_DIAGNOSTICS = w.PLOT_SPECIFICITY_DIAGNOSTICS


def _oc_tag(oc_mode: str) -> str:
    """Filename tag of an outcrop definition ("" keeps the original names)."""
    return "_ocp" if oc_mode == "pattern" else ""


def _oc_desc(oc_mode: str, short: bool = False) -> str:
    if oc_mode == "pattern":
        return (f"climatological SST {OUTCROP_PATTERN_SIGMA:+g}σ SST pattern" if short else
                f"climatological SST plus {OUTCROP_PATTERN_SIGMA:+g}σ x the SST regression pattern at that time")
    return "SST background at that time" if short else "the SST background at that time (seasonal cycle + trend)"


# --------------------------------------------------------------------------
# Epochs
# --------------------------------------------------------------------------


def _t_to_date(t_months: float) -> pd.Timestamp:
    return EPOCH + pd.DateOffset(months=int(round(t_months)))


def _date_to_t(date) -> float:
    d = pd.Timestamp(date)
    return float((d.year - EPOCH.year) * 12 + (d.month - EPOCH.month))


def fit_time_range_months(
    predictor: pd.Series, time_index: pd.DatetimeIndex, window_radius: int = MONTH_WINDOW_RADIUS,
) -> tuple[float, float]:
    """The (t_early, t_late) the SST scripts would use for a predictor and a
    field defined on `time_index`, WITHOUT fitting anything: for each
    calendar month, the earliest/latest t (months since EPOCH) of the
    predictor values that fall in that month's window and in `time_index`;
    then t_early = max of the earliest, t_late = min of the latest (so no
    month is evaluated outside its own fitted range). Months with fewer
    than 10 points are skipped, as in modulation_regression_map_by_month().
    """
    months = predictor.index.month.to_numpy()
    mins, maxs = [], []
    for month in range(1, 13):
        window = m._month_window(month, window_radius)
        pm = predictor[np.isin(months, window)]
        idx = pm.index.intersection(time_index)
        vals = pm.reindex(idx).to_numpy(dtype=float)
        idx = idx[~np.isnan(vals)]
        if len(idx) < 10:
            continue
        t = mod._months_elapsed(idx, EPOCH)
        mins.append(float(t.min()))
        maxs.append(float(t.max()))
    if not mins:
        return float("nan"), float("nan")
    return max(mins), min(maxs)


def resolve_epochs(
    predictor: pd.Series, sst_time: pd.DatetimeIndex, wind_time: pd.DatetimeIndex, patterns_by_month: dict,
) -> tuple[float, float]:
    """(t_early, t_late) in months since EPOCH: the SST scripts' definition
    (predictor and ERSST), limited to what the wind fit actually covers."""
    sst_e, sst_l = fit_time_range_months(predictor, sst_time)
    wind_e = max(p["t_min"] for p in patterns_by_month.values())
    wind_l = min(p["t_max"] for p in patterns_by_month.values())
    t_early, t_late = max(sst_e, wind_e), min(sst_l, wind_l)
    if EARLY_DATE is not None:
        t_early = max(_date_to_t(EARLY_DATE), wind_e)
    if LATE_DATE is not None:
        t_late = min(_date_to_t(LATE_DATE), wind_l)
    if (EARLY_DATE is None and wind_e > sst_e) or (LATE_DATE is None and wind_l < sst_l):
        print(f"    note: ERA5 coverage limits the wind epochs (SST-script epochs would be "
              f"{_t_to_date(sst_e).date()} and {_t_to_date(sst_l).date()}; using "
              f"{_t_to_date(t_early).date()} and {_t_to_date(t_late).date()})")
    return float(t_early), float(t_late)


# --------------------------------------------------------------------------
# SST background and isotherm location
# --------------------------------------------------------------------------


def _nearest_index_with_month(time_index: pd.DatetimeIndex, month: int, target: pd.Timestamp) -> int | None:
    rows = np.flatnonzero(time_index.month.to_numpy() == month)
    if rows.size == 0:
        return None
    dt = np.abs((time_index[rows] - target).days.to_numpy())
    return int(rows[np.argmin(dt)])


def sst_background_at(
    sst_time: pd.DatetimeIndex, sst_fitted_2d: np.ndarray, sst_2d: np.ndarray, target: pd.Timestamp,
    mode: str = SST_BACKGROUND_MODE, window_years: float = SST_WINDOW_YEARS,
) -> dict[int, np.ndarray]:
    """{calendar month: (n_grid,) SST background near `target`}."""
    out: dict[int, np.ndarray] = {}
    for month in range(1, 13):
        j = _nearest_index_with_month(sst_time, month, target)
        if j is None:
            continue
        if mode == "fitted":
            out[month] = sst_fitted_2d[j]
        elif mode == "window":
            rows = np.flatnonzero(
                (sst_time.month.to_numpy() == month)
                & (np.abs((sst_time - target).days.to_numpy()) <= 365.25 * window_years)
            )
            if rows.size == 0:
                rows = np.array([j])
            with np.errstate(invalid="ignore"):
                out[month] = np.nanmean(sst_2d[rows], axis=0)
        else:
            raise ValueError(f"SST_BACKGROUND_MODE must be 'fitted' or 'window', got {mode!r}")
    return out


def pattern_outcrop_field(
    clim_by_month: dict[int, np.ndarray], sst_slope_by_month: dict[int, np.ndarray], sigma: float,
) -> dict[int, np.ndarray]:
    """{month: (n_grid,) climatological SST + sigma x SST regression pattern}: the SST
    state associated with the WWV-tendency condition, in which the outcrop is located.
    Cells where either the climatology (land) or the pattern is NaN stay NaN; months
    missing from either input are omitted."""
    return {mo: clim_by_month[mo] + sigma * s for mo, s in sst_slope_by_month.items() if mo in clim_by_month}


def warm_edge_latitude(
    field: np.ndarray, lat: np.ndarray, threshold: float, lat_min: float, lat_max: float, hemisphere: str,
) -> np.ndarray:
    """Poleward warm edge of the `threshold` isotherm at every longitude.

    `field` is (ny, nx) SST (NaN = land). In the chosen hemisphere ("N" or
    "S") and within [lat_min, lat_max], take the most poleward ocean cell
    with SST >= threshold; it counts as an edge only if the next cell
    poleward exists inside the band, is ocean, and is below the threshold
    (otherwise the warm water runs into land, ice or the region boundary,
    which is not an isotherm crossing). The edge latitude is linearly
    interpolated between the two cells. Returns |latitude| in degrees (>=0,
    so a larger value is always more poleward) as (nx,), NaN where there is
    no edge.
    """
    ny, nx = field.shape
    if hemisphere == "N":
        sel = np.flatnonzero((lat >= max(0.0, lat_min)) & (lat <= lat_max))
    else:
        sel = np.flatnonzero((lat <= min(0.0, lat_max)) & (lat >= lat_min))[::-1]   # equator -> pole
    out = np.full(nx, np.nan)
    k = len(sel)
    if k < 2:
        return out
    sub = field[sel, :]
    lat_sub = np.abs(lat[sel])
    with np.errstate(invalid="ignore"):
        warm = sub >= threshold
    has = warm.any(axis=0)
    j = k - 1 - np.argmax(warm[::-1], axis=0)
    ok = has & (j < k - 1)
    jj = np.where(ok, j, 0)
    cols = np.arange(nx)
    s0 = sub[jj, cols]
    s1 = sub[jj + 1, cols]
    with np.errstate(invalid="ignore", divide="ignore"):
        ok &= np.isfinite(s1) & (s1 < threshold)
        frac = (s0 - threshold) / (s0 - s1)
    edge = lat_sub[jj] + frac * (lat_sub[jj + 1] - lat_sub[jj])
    out[ok] = edge[ok]
    return out


def _basin_mask(lon: np.ndarray, ranges: list[tuple[float, float]]) -> np.ndarray:
    lon = np.asarray(lon) % 360.0
    mask = np.zeros(lon.shape, dtype=bool)
    for lo, hi in ranges:
        mask |= (lon >= lo) & (lon < hi)
    return mask


def edge_statistics(
    edge_by_lon: np.ndarray, lon: np.ndarray,
) -> dict[str, tuple[float, int]]:
    """{"Global" or basin name: (median |lat| over valid longitudes, n valid)}."""
    out = {}
    groups = {"Global": np.ones(len(lon), dtype=bool)}
    groups.update({name: _basin_mask(lon, r) for name, r in BASINS.items()})
    for name, msk in groups.items():
        vals = edge_by_lon[msk]
        vals = vals[np.isfinite(vals)]
        out[name] = (float(np.median(vals)), int(vals.size)) if vals.size >= MIN_EDGE_LONGITUDES else (float("nan"), int(vals.size))
    return out


def edges_for_background(
    background_by_month: dict[int, np.ndarray], lon: np.ndarray, lat: np.ndarray, ny: int, nx: int,
    threshold: float, lat_min: float, lat_max: float,
) -> dict[tuple[int, str], dict[str, tuple[float, int]]]:
    """{(month, hemisphere): edge_statistics} for one SST field."""
    res = {}
    for month, flat in background_by_month.items():
        field = flat.reshape(ny, nx)
        for hemi in ("N", "S"):
            edge = warm_edge_latitude(field, lat, threshold, lat_min, lat_max, hemi)
            res[(month, hemi)] = edge_statistics(edge, lon)
    return res


def mean_over_months(
    edges: dict[tuple[int, str], dict], hemi: str, group: str, months: list[int] | None = None,
) -> float:
    vals = [edges[(mo, hemi)][group][0] for mo in range(1, 13)
            if (months is None or mo in months) and (mo, hemi) in edges]
    vals = [v for v in vals if np.isfinite(v)]
    return float(np.mean(vals)) if vals else float("nan")


def valid_months(edges: dict, hemi: str, group: str) -> set[int]:
    return {mo for mo in range(1, 13) if (mo, hemi) in edges and np.isfinite(edges[(mo, hemi)][group][0])}


def edge_timeseries(
    background_for_year, lon: np.ndarray, lat: np.ndarray,
    ny: int, nx: int, threshold: float, lat_min: float, lat_max: float, years: list[int],
) -> pd.DataFrame:
    """Year-by-year annual-mean edge latitude per hemisphere and group (the
    mean runs over calendar months that have a valid edge in at least
    MIN_VALID_YEAR_FRACTION of the years, so a seasonally appearing
    isotherm does not alias the seasonal cycle into the trend).
    `background_for_year(year)` returns {month: (n_grid,) SST field} for that year."""
    per_year = {}
    for yr in years:
        bg = background_for_year(yr)
        per_year[yr] = edges_for_background(bg, lon, lat, ny, nx, threshold, lat_min, lat_max)
    rows = []
    for hemi in ("N", "S"):
        for group in ["Global"] + list(BASINS):
            counts = {mo: sum(np.isfinite(per_year[y][(mo, hemi)][group][0]) for y in years if (mo, hemi) in per_year[y])
                      for mo in range(1, 13)}
            keep = [mo for mo, c in counts.items() if c >= MIN_VALID_YEAR_FRACTION * len(years)]
            for yr in years:
                val = mean_over_months(per_year[yr], hemi, group, keep) if keep else float("nan")
                rows.append({"threshold_C": threshold, "year": yr, "hemisphere": hemi, "group": group,
                             "edge_lat_abs_deg": val, "n_months": len(keep)})
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------
# Wind statistics across the outcrop
# --------------------------------------------------------------------------


def band_wind_stats(
    slope_flat: np.ndarray, band_flat: np.ndarray, in_region_flat: np.ndarray,
    wind_bg_flat: np.ndarray, lat_flat: np.ndarray,
) -> dict:
    mean_slope, n_cells = w.band_average(slope_flat, band_flat, lat_flat)
    bg, _ = w.band_average(wind_bg_flat, band_flat, lat_flat)
    pct = 100.0 * w._safe_ratio(mean_slope, bg)
    abs_slope = np.abs(slope_flat)
    mag_in, _ = w.band_average(abs_slope, band_flat, lat_flat)
    mag_out, _ = w.band_average(abs_slope, in_region_flat & ~band_flat, lat_flat)
    row = {"band_mean_slope": mean_slope, "n_cells": n_cells, "background_wind_speed_m_s": bg,
           "pct_modulation": pct, "concentration_ratio": w._safe_ratio(mag_in, mag_out)}
    for hemi, sign in (("N", 1), ("S", -1)):
        sel = band_flat & (np.sign(lat_flat) == sign)
        if sel.any():
            wts = np.cos(np.deg2rad(lat_flat[sel]))
            row[f"band_centroid_abs_lat_{hemi}"] = float(np.average(np.abs(lat_flat[sel]), weights=wts))
        else:
            row[f"band_centroid_abs_lat_{hemi}"] = float("nan")
    return row


# --------------------------------------------------------------------------
# Global-effect test: surrogate modulation regressions
# --------------------------------------------------------------------------


def surrogate_modulated_statistics(
    predictor_std: pd.Series, field_anom_2d: np.ndarray, field_time: pd.DatetimeIndex,
    epoch: pd.Timestamp, t_by_epoch: dict[str, float], band_sets: dict,
    in_region_flat: np.ndarray, lat_flat: np.ndarray,
    area_weights: np.ndarray | None = None, constraint_fn=None,
    n_surrogates: int = N_SURROGATES, seed: int = SURROGATE_SEED, chunk: int = SURROGATE_CHUNK,
    variance_fit_degree: int = VARIANCE_FIT_DEGREE, cov_fit_degree: int = COV_FIT_DEGREE,
    window_radius: int | None = None, area_flat: np.ndarray | None = None,
    alpha: float | None = None,
) -> dict:
    """Null distributions of the outcrop statistics for the MODULATED wind pattern at the dates
    in `t_by_epoch` ({"early": t, "late": t}, months since `epoch`).

    This re-runs, for the observed predictor (row 0) and every surrogate, exactly the arithmetic
    of mod.modulation_regression_map_by_month() + mod.modulated_slope_at_time():
      * per calendar-month window: x centered over the window, y centered per cell;
      * covariance array x*y fitted by a polynomial in t (decades since `epoch`) -- a LINEAR
        map of x*y, so the pattern at time t is simply (g * x) @ y with g = d(t) @ pinv(design),
        which lets thousands of surrogates go through one matrix product;
      * variance x*x fitted as exp(polynomial) of log(max(x*x, floor)) times Duan's smearing
        factor (a small per-surrogate least-squares, vectorized across surrogates);
      * optional area-weighted mean removal (`area_weights`, as WIND_REMOVE_AREA_MEAN does) and
        optional amplitude constraint (`constraint_fn(cov (n, n_grid), var (n,)) -> cov`);
      * slope = covariance(t) / variance(t).
    Row 0 therefore reproduces the real maps (checked in the test harness to ~1e-12).

    `band_sets` = {key: {epoch: {month: (n_grid,) bool band}}} (bands HELD FIXED); every key is
    evaluated on the same slope chunks, so several outcrop definitions cost one regression.
    Cells with a missing value in a month's window are left out of observed and null alike.
    LOCAL significance of the modulated slopes (which have no OLS p-value) is evaluated from the
    surrogates themselves: w.surrogate_local_significance() ranks each cell's slope against the same
    cell's surrogate slopes, and "sigfrac_sur" / "sigfrac_sur_neg" give the cos-lat-weighted fraction
    of band cells that are locally significant (p < alpha), and significant with a negative slope,
    for the observation (row 0) and every surrogate.
    If `area_flat` (cell areas, m^2) is given, "integral" (area-integrated response, (m/s) m^2 per sigma)
    and "band_area" (m^2) are returned as well.
    Returns {key: {epoch: {"months": [...], "band"/"out"/"contrast"/"conc"[/"integral"]: (n_months, 1+n_surr)}}}.
    """
    if window_radius is None:
        window_radius = MONTH_WINDOW_RADIUS
    pidx = predictor_std.index
    X = w.make_phase_surrogates(predictor_std, n_surrogates, seed)
    if alpha is None:
        alpha = m.ALPHA
    stats_names = ("band", "out", "contrast", "conc", "absband") + (("integral",) if area_flat is not None else ())
    sur_names = ("sigfrac_sur", "sigfrac_sur_neg")
    out = {key: {ep: {"months": [], "band_area": [], **{k: [] for k in stats_names + sur_names}} for ep in t_by_epoch}
           for key in band_sets}
    n_c, n_v = cov_fit_degree + 1, variance_fit_degree + 1
    for month in range(1, 13):
        window = m._month_window(month, window_radius)
        sel = np.isin(pidx.month.to_numpy(), window)
        common = pidx[sel].intersection(field_time)
        ppos = pidx.get_indexer(common)
        good = ~np.isnan(X[0, ppos])
        common, ppos = common[good], ppos[good]
        if len(common) < 10 or len(common) < max(n_c, n_v) + 1:
            continue
        tpos = field_time.get_indexer(common)
        t_months = mod._months_elapsed(common, epoch)
        Y = field_anom_2d[tpos]
        ok = ~np.isnan(Y).any(axis=0)
        if not ok.any():
            continue
        Yc = Y[:, ok]
        Yc = Yc - Yc.mean(axis=0, keepdims=True)
        Xc = X[:, ppos]
        Xc = Xc - Xc.mean(axis=1, keepdims=True)
        P = np.linalg.pinv(mod._poly_design_1d(t_months, n_c))              # (n_c, n)
        Dv = mod._poly_design_1d(t_months, n_v)
        L = np.log(np.maximum(Xc ** 2, mod._LOG_VARIANCE_FLOOR))            # (S+1, n)
        vcoef = L @ np.linalg.pinv(Dv).T                                    # (S+1, n_v)
        smear = np.exp(L - vcoef @ Dv.T).mean(axis=1)                       # Duan smearing, per surrogate
        regok = in_region_flat[ok]
        wts_reg = np.cos(np.deg2rad(lat_flat[ok][regok]))
        area_reg = None if area_flat is None else area_flat[ok][regok]
        aw_ok = None if area_weights is None else area_weights[ok]
        for ep, t in t_by_epoch.items():
            with np.errstate(over="ignore", invalid="ignore"):
                var_val = np.exp(vcoef @ mod._poly_design_1d(t, n_v)) * smear   # (S+1,)
            if not (np.isfinite(var_val[0]) and var_val[0] > 0):
                continue
            g = mod._poly_design_1d(t, n_c) @ P                                 # (n,)
            bands = {key: band_sets[key][ep].get(month) for key in band_sets}
            bands = {key: b[ok][regok] for key, b in bands.items() if b is not None and b[ok][regok].any()}
            if not bands:
                continue
            acc = {key: {k: np.empty(n_surrogates + 1) for k in stats_names + sur_names} for key in bands}
            union = np.zeros(regok.sum(), dtype=bool)
            for b in bands.values():
                union |= b
            ucols = np.flatnonzero(union)
            store = np.empty((n_surrogates + 1, len(ucols)))
            bad_all = np.zeros(n_surrogates + 1, dtype=bool)
            for i0 in range(0, n_surrogates + 1, chunk):
                i1 = i0 + chunk
                cov = (Xc[i0:i1] * g[None, :]) @ Yc                             # (c, n_ok)
                if aw_ok is not None:
                    cov = cov - (cov @ aw_ok / aw_ok.sum())[:, None]
                vv = var_val[i0:i1]
                if constraint_fn is not None:
                    full = np.full((cov.shape[0], Y.shape[1]), np.nan)
                    full[:, ok] = cov
                    cov = constraint_fn(full, vv)[:, ok]
                with np.errstate(invalid="ignore", divide="ignore"):
                    slopes = (cov / vv[:, None])[:, regok]
                bad = ~np.isfinite(slopes).all(axis=1)
                slopes = np.where(np.isfinite(slopes), slopes, 0.0)
                store[i0:i1] = slopes[:, ucols]
                bad_all[i0:i1] = bad
                for key, band_sel in bands.items():
                    res = w._band_out_stats(slopes, band_sel, wts_reg, area_reg)
                    for k in stats_names:
                        v = np.array(res[k], dtype=float)
                        v[bad] = np.nan
                        acc[key][k][i0:i1] = v
            # autocorrelation-respecting LOCAL significance of every band cell (from the surrogates)
            sig_sur = w.surrogate_local_significance(store, alpha)
            for key in bands:
                kmask = bands[key][ucols]
                f, fn = w.sig_fractions(sig_sur[:, kmask], store[:, kmask], wts_reg[ucols][kmask])
                f, fn = f.astype(float), fn.astype(float)
                f[bad_all] = np.nan
                fn[bad_all] = np.nan
                acc[key]["sigfrac_sur"], acc[key]["sigfrac_sur_neg"] = f, fn
            for key in bands:
                out[key][ep]["months"].append(month)
                out[key][ep]["band_area"].append(
                    float((area_reg * bands[key]).sum()) if area_reg is not None else float("nan"))
                for k in stats_names + sur_names:
                    out[key][ep][k].append(acc[key][k])
    for key in out:
        for ep in out[key]:
            out[key][ep]["band_area"] = np.array(out[key][ep]["band_area"])
            for k in stats_names + sur_names:
                out[key][ep][k] = np.array(out[key][ep][k]) if out[key][ep][k] else np.empty((0, n_surrogates + 1))
    return out


def summarize_change(res_early: dict, res_late: dict) -> tuple[pd.DataFrame, dict]:
    """Late-minus-early change of the outcrop statistics, tested against the same surrogates.

    The change is formed per surrogate (late minus early, same surrogate predictor), for the months
    valid at both dates, so month-to-month and early/late dependence are respected. A NEGATIVE
    change in the band-mean coefficient (late more entrainment-like than early) is the one-sided
    direction. Returns (per-month DataFrame, aggregate dict of annual-mean changes).
    """
    common = sorted(set(res_early["months"]) & set(res_late["months"]))
    ie = [res_early["months"].index(mo) for mo in common]
    il = [res_late["months"].index(mo) for mo in common]
    rows, agg = [], {"n_months": len(common)}
    if not common:
        return pd.DataFrame(), agg
    keys = ("band", "contrast", "conc", "absband") + (("integral",) if "integral" in res_early else ())
    d = {k: res_late[k][il] - res_early[k][ie] for k in keys}
    for i, mo in enumerate(common):
        b, c, r = d["band"][i], d["contrast"][i], d["conc"][i]
        lo, hi = w._ci(b[1:], NULL_CI_PERCENT)
        clo, chi = w._ci(c[1:], NULL_CI_PERCENT)
        rlo, rhi = w._ci(r[1:], NULL_CI_PERCENT)
        rows.append({
            "month": mo,
            "band_mean_slope_change": b[0], "band_mean_slope_change_null_lo": lo,
            "band_mean_slope_change_null_hi": hi,
            "band_mean_slope_change_p_low": w._p_low(b[0], b[1:]), "band_mean_slope_change_p_two": w._p_two(b[0], b[1:]),
            "band_minus_out_slope_change": c[0], "band_minus_out_slope_change_null_lo": clo,
            "band_minus_out_slope_change_null_hi": chi,
            "band_minus_out_slope_change_p_low": w._p_low(c[0], c[1:]),
            "band_minus_out_slope_change_p_two": w._p_two(c[0], c[1:]),
            "concentration_ratio_change": r[0], "concentration_ratio_change_null_lo": rlo,
            "concentration_ratio_change_null_hi": rhi, "concentration_ratio_change_p_two": w._p_two(r[0], r[1:]),
        })
        if "absband" in d:
            a = d["absband"][i]
            alo, ahi = w._ci(a[1:], NULL_CI_PERCENT)
            rows[-1].update({
                "band_mean_abs_slope_change": a[0], "band_mean_abs_slope_change_null_lo": alo,
                "band_mean_abs_slope_change_null_hi": ahi, "band_mean_abs_slope_change_p_two": w._p_two(a[0], a[1:]),
            })
        if "integral" in d:
            it = d["integral"][i] / w.AREA_UNIT_M2
            ilo, ihi = w._ci(it[1:], NULL_CI_PERCENT)
            rows[-1].update({
                "area_integrated_wind_response_change": it[0],
                "area_integrated_wind_response_change_null_lo": ilo,
                "area_integrated_wind_response_change_null_hi": ihi,
                "area_integrated_wind_response_change_p_low": w._p_low(it[0], it[1:]),
                "area_integrated_wind_response_change_p_two": w._p_two(it[0], it[1:]),
            })
    with np.errstate(all="ignore"):
        ab, ac, ar = (np.nanmean(d[k], axis=0) for k in ("band", "contrast", "conc"))
        nneg = np.sum(d["band"] < 0, axis=0).astype(float)
    lo, hi = w._ci(ab[1:], NULL_CI_PERCENT)
    agg.update({
        "annual_band_slope_change": float(ab[0]), "annual_band_slope_change_null_lo": lo,
        "annual_band_slope_change_null_hi": hi,
        "annual_band_slope_change_p_low": w._p_low(ab[0], ab[1:]),
        "annual_band_slope_change_p_two": w._p_two(ab[0], ab[1:]),
        "n_months_more_negative_late": int(nneg[0]), "n_months_more_negative_late_null_median": float(np.median(nneg[1:])),
        "n_months_more_negative_late_p_high": w._p_high(nneg[0], nneg[1:]),
        "annual_contrast_change": float(ac[0]), "annual_contrast_change_p_low": w._p_low(ac[0], ac[1:]),
        "annual_contrast_change_p_two": w._p_two(ac[0], ac[1:]),
        "annual_concentration_change": float(ar[0]), "annual_concentration_change_p_two": w._p_two(ar[0], ar[1:]),
        "n_surrogates": res_early["band"].shape[1] - 1,
    })
    if "absband" in d:
        with np.errstate(all="ignore"):
            aa = np.nanmean(d["absband"], axis=0)
        alo, ahi = w._ci(aa[1:], NULL_CI_PERCENT)
        agg.update({
            "annual_band_mean_abs_slope_change": float(aa[0]),
            "annual_band_mean_abs_slope_change_null_lo": alo, "annual_band_mean_abs_slope_change_null_hi": ahi,
            "annual_band_mean_abs_slope_change_p_two": w._p_two(aa[0], aa[1:]),
        })
    if "integral" in d:
        with np.errstate(all="ignore"):
            ai = np.nanmean(d["integral"], axis=0) / w.AREA_UNIT_M2
        ilo, ihi = w._ci(ai[1:], NULL_CI_PERCENT)
        agg.update({
            "annual_area_integrated_change": float(ai[0]),
            "annual_area_integrated_change_null_lo": ilo, "annual_area_integrated_change_null_hi": ihi,
            "annual_area_integrated_change_p_low": w._p_low(ai[0], ai[1:]),
            "annual_area_integrated_change_p_two": w._p_two(ai[0], ai[1:]),
        })
    return pd.DataFrame(rows).set_index("month"), agg


def _ann_texts(agg_e: dict, agg_l: dict, agg_c: dict) -> dict[str, str]:
    """Panel text (aggregate surrogate results at both dates and for their change) per figure kind."""
    f, P = w._fmt_p, lambda a, k: a.get(k, float("nan"))

    def band_line(tag, a):
        return (f"{tag}: mean {a['annual_band_slope']:+.4f} (null {a['annual_band_slope_null_lo']:+.4f} to "
                f"{a['annual_band_slope_null_hi']:+.4f}); p(neg) {f(a['annual_band_slope_p_low'])}; "
                f"{a['n_negative_months']}/{a['n_months']} months neg (p {f(a['n_negative_months_p_high'])})")

    def pct_line(tag, a):
        return (f"{tag}: mean {a['annual_pct_modulation']:+.3f}% (null {a['annual_pct_modulation_null_lo']:+.3f} "
                f"to {a['annual_pct_modulation_null_hi']:+.3f}); p(neg) {f(a['annual_band_slope_p_low'])}, "
                f"p(2-sided) {f(a['annual_band_slope_p_two'])}")

    def conc_line(tag, a):
        return (f"{tag}: mean {a['annual_concentration_ratio']:.2f} vs chance {a['annual_concentration_null_median']:.2f} "
                f"(null {a['annual_concentration_null_lo']:.2f} to {a['annual_concentration_null_hi']:.2f}); "
                f"p(> chance) {f(a['annual_concentration_p_high'])}")

    def con_line(tag, a):
        return (f"{tag}: mean {a['annual_contrast']:+.4f} (null {a['annual_contrast_null_lo']:+.4f} to "
                f"{a['annual_contrast_null_hi']:+.4f}); p(neg) {f(a['annual_contrast_p_low'])}, "
                f"p(2-sided) {f(a['annual_contrast_p_two'])}")

    def area_line(tag, a):
        return (f"{tag}: mean {a['annual_area_integrated_wind_response']:+.4f} (null "
                f"{a['annual_area_integrated_null_lo']:+.4f} to {a['annual_area_integrated_null_hi']:+.4f}); "
                f"p(neg) {f(a['annual_area_integrated_p_low'])}; outcrop {a['annual_mean_band_area_Mkm2']:.1f} x 10$^6$ km$^2$")

    def mag_line(tag, a):
        return (f"{tag}: |coeff.| {a['annual_band_mean_abs_slope']:.4f} (null median "
                f"{a['annual_band_mean_abs_slope_null_median']:.4f}, 95% {a['annual_band_mean_abs_slope_null_lo']:.4f}"
                f" to {a['annual_band_mean_abs_slope_null_hi']:.4f}); p(above) {f(a['annual_band_mean_abs_slope_p_high'])}")

    def sig_line(tag, a):
        return (f"{tag}: {a['annual_band_local_sig_fraction_sur_pct']:.1f}% of band cells locally significant "
                f"(chance {100 * m.ALPHA:g}%; surrogate median {a['annual_band_local_sig_fraction_sur_pct_null_median']:.1f}%, "
                f"95% up to {a['annual_band_local_sig_fraction_sur_pct_null_hi']:.1f}%); "
                f"p(excess) {f(a['annual_band_local_sig_fraction_sur_pct_p_high'])}")

    out = {
        "sig": "\n".join([sig_line("Early", agg_e), sig_line("Late", agg_l),
                          f"negative-sign share: early {agg_e['annual_band_local_sig_fraction_sur_neg_pct']:.1f}% "
                          f"(p {f(agg_e['annual_band_local_sig_fraction_sur_neg_pct_p_high'])}), late "
                          f"{agg_l['annual_band_local_sig_fraction_sur_neg_pct']:.1f}% "
                          f"(p {f(agg_l['annual_band_local_sig_fraction_sur_neg_pct_p_high'])})"]),
        "mag": "\n".join([mag_line("Early", agg_e), mag_line("Late", agg_l),
                          f"sign coherence |mean|/mean|·|: early {agg_e['annual_sign_coherence']:.2f} "
                          f"(chance {agg_e['annual_sign_coherence_null_median']:.2f}), late "
                          f"{agg_l['annual_sign_coherence']:.2f} (chance {agg_l['annual_sign_coherence_null_median']:.2f})"]),
        "area": "\n".join([area_line("Early", agg_e), area_line("Late", agg_l)]),
        "band": "\n".join([band_line("Early", agg_e), band_line("Late", agg_l)]),
        "pct": "\n".join([pct_line("Early", agg_e), pct_line("Late", agg_l)]),
        "conc": "\n".join([conc_line("Early", agg_e), conc_line("Late", agg_l)]),
        "contrast": "\n".join([con_line("Early", agg_e), con_line("Late", agg_l)]),
    }
    if agg_c.get("n_months"):
        out["band"] += (f"\nLate - early: {agg_c['annual_band_slope_change']:+.4f} (null "
                        f"{agg_c['annual_band_slope_change_null_lo']:+.4f} to {agg_c['annual_band_slope_change_null_hi']:+.4f}); "
                        f"p(more neg late) {f(agg_c['annual_band_slope_change_p_low'])}, "
                        f"p(2-sided) {f(agg_c['annual_band_slope_change_p_two'])}")
        out["change"] = (f"Annual-mean change {agg_c['annual_band_slope_change']:+.4f} m/s per σ "
                         f"(null {agg_c['annual_band_slope_change_null_lo']:+.4f} to {agg_c['annual_band_slope_change_null_hi']:+.4f})\n"
                         f"p (late more negative) {f(agg_c['annual_band_slope_change_p_low'])},  "
                         f"p (two-sided) {f(agg_c['annual_band_slope_change_p_two'])}\n"
                         f"{agg_c['n_months_more_negative_late']}/{agg_c['n_months']} months more negative late "
                         f"(null median {agg_c['n_months_more_negative_late_null_median']:.0f}; "
                         f"p {f(agg_c['n_months_more_negative_late_p_high'])})")
        if "annual_band_mean_abs_slope_change" in agg_c:
            out["mag"] += (f"\nLate - early: {agg_c['annual_band_mean_abs_slope_change']:+.4f} (null "
                           f"{agg_c['annual_band_mean_abs_slope_change_null_lo']:+.4f} to "
                           f"{agg_c['annual_band_mean_abs_slope_change_null_hi']:+.4f}); "
                           f"p(2-sided) {f(agg_c['annual_band_mean_abs_slope_change_p_two'])}")
        if "annual_area_integrated_change" in agg_c:
            out["area"] += (f"\nLate - early: {agg_c['annual_area_integrated_change']:+.4f} (null "
                            f"{agg_c['annual_area_integrated_change_null_lo']:+.4f} to "
                            f"{agg_c['annual_area_integrated_change_null_hi']:+.4f}); "
                            f"p(more neg late) {f(agg_c['annual_area_integrated_change_p_low'])}, "
                            f"p(2-sided) {f(agg_c['annual_area_integrated_change_p_two'])}")
            out["area_change"] = (f"Annual-mean change {agg_c['annual_area_integrated_change']:+.4f} (m/s) x 10$^6$ km$^2$ per σ "
                                  f"(null {agg_c['annual_area_integrated_change_null_lo']:+.4f} to "
                                  f"{agg_c['annual_area_integrated_change_null_hi']:+.4f})\n"
                                  f"p (late more negative) {f(agg_c['annual_area_integrated_change_p_low'])},  "
                                  f"p (two-sided) {f(agg_c['annual_area_integrated_change_p_two'])}")
        out["conc"] += (f"\nLate - early: {agg_c['annual_concentration_change']:+.2f}; "
                        f"p(2-sided) {f(agg_c['annual_concentration_change_p_two'])}")
        out["contrast"] += (f"\nLate - early: {agg_c['annual_contrast_change']:+.4f}; "
                            f"p(more neg late) {f(agg_c['annual_contrast_change_p_low'])}, "
                            f"p(2-sided) {f(agg_c['annual_contrast_change_p_two'])}")
    return out


# --------------------------------------------------------------------------
# Plotting
# --------------------------------------------------------------------------


def _map_axes(ncols: int, nrows: int, panel=(4.6, 3.4), dpi=150):
    subplot_kw, transform = {}, None
    if m.HAVE_CARTOPY:
        subplot_kw = {"projection": m.ccrs.PlateCarree(central_longitude=180)}
        transform = m.ccrs.PlateCarree()
    fig, axes = m.plt.subplots(nrows, ncols, figsize=(panel[0] * ncols, panel[1] * nrows), dpi=dpi,
                               subplot_kw=subplot_kw, squeeze=False)
    fig.patch.set_facecolor(m.CHART_SURFACE)
    return fig, axes.flatten(), transform


def _decorate_map(ax, lon, lat, transform, row, col, nrows, label_fs=8, tick_fs=7):
    ax.set_facecolor(m.CHART_SURFACE)
    if m.HAVE_CARTOPY:
        ax.add_feature(m.cfeature.LAND, facecolor=m.INK_MUTED, zorder=2, alpha=0.25)
        ax.coastlines(color=m.INK_SECONDARY, linewidth=0.5, zorder=3)
        ax.set_global()
    else:
        if row == nrows - 1:
            ax.set_xlabel("Longitude (°E)", color=m.INK_SECONDARY, fontsize=label_fs)
        if col == 0:
            ax.set_ylabel("Latitude", color=m.INK_SECONDARY, fontsize=label_fs)
        ax.tick_params(colors=m.INK_SECONDARY, labelsize=tick_fs)
        for spine in ax.spines.values():
            spine.set_color(m.AXIS_LINE)


def _contour(ax, lon, lat, field, level, transform, **kw):
    if not np.isfinite(field).any():
        return
    if np.nanmin(field) > level or np.nanmax(field) < level:
        return
    kwargs = dict(levels=[level], zorder=5, **kw)
    if transform is not None:
        kwargs["transform"] = transform
    ax.contour(lon, lat, field, **kwargs)


def _month_title(month: int) -> str:
    title = m._MONTH_NAMES[month - 1]
    if MONTH_WINDOW_RADIUS > 0:
        title = f"{title} ({m._month_window_label(month, MONTH_WINDOW_RADIUS)})"
    return title


def _titles(fig, layout: str, L: dict, head: str, note: str, top_months=0.86):
    """Suptitle: months layout keeps the long 3-line title; seasons layout uses a
    short title with the explanatory note as a small footnote."""
    if layout == "seasons":
        import textwrap
        head_lines = [ln for part in head.split("\n") for ln in textwrap.wrap(part, width=95)]
        fig.subplots_adjust(top=0.88 - 0.035 * max(0, len(head_lines) - 2), bottom=0.13, hspace=0.18, wspace=0.06)
        fig.suptitle("\n".join(head_lines), fontsize=L["sup_fs"], color=m.INK_PRIMARY, fontweight="bold",
                     x=0.5, y=0.995, va="top")
        fig.text(0.5, 0.004, "\n".join(textwrap.wrap(note, width=160)), ha="center", va="bottom",
                 fontsize=9.5, color=m.INK_SECONDARY)
    else:
        fig.subplots_adjust(top=top_months)
        fig.suptitle(f"{head}\n({note})", fontsize=L["sup_fs"], color=m.INK_PRIMARY,
                     fontweight="bold", y=1.06)


def _layout_setup(layout: str, n_available: int):
    """(ncols, panel size, dpi, title/tick/label/colorbar font sizes) per layout."""
    if layout == "seasons":
        return dict(ncols=2, panel=(8.0, 4.5), dpi=300, title_fs=15, tick_fs=10, label_fs=11, sup_fs=14)
    return dict(ncols=4, panel=(4.6, 3.4), dpi=150, title_fs=10, tick_fs=7, label_fs=8, sup_fs=11.5)


def _layout_months(layout: str, available) -> list[int]:
    if layout == "seasons":
        return [mo for mo in m.PUBLICATION_MONTHS if mo in available]
    return sorted(available)


def _panel_title(layout: str, month: int, idx: int) -> str:
    if layout == "seasons":
        return f"({'abcdefgh'[idx]}) {m._season_title(month, MONTH_WINDOW_RADIUS)}"
    return _month_title(month)


def _by_tag(layout: str) -> str:
    return "by_season" if layout == "seasons" else "by_month"


def _variant_label(variant) -> str:
    if variant == "unconstrained":
        return "modulation regression"
    return f"amplitude-constrained modulation regression (power {variant})"


def _variant_tag(variant) -> str:
    return "" if variant == "unconstrained" else f"_cp{variant}"


def _out_path(output_dir: Path, name: str) -> Path:
    output_dir.mkdir(parents=True, exist_ok=True)
    return output_dir / m.abbreviate_filename(name)


def _finish(fig, out_path: Path) -> Path:
    fig.savefig(out_path, facecolor=fig.get_facecolor(), bbox_inches="tight")
    if SHOW_PLOTS:
        m.plt.show()
    m.plt.close(fig)
    return out_path


def _epoch_note(oc_mode: str, threshold: int, date: pd.Timestamp) -> str:
    base = (f"m/s per 1σ of the standardized tendency; blue outline = outcrop band, |SST − {threshold}°C| ≤ "
            f"{ISOTHERM_BAND_HALF_WIDTH_C}°C inside the region's latitude band; black line = the {threshold}°C isotherm; "
            f"SST = ")
    if oc_mode == "pattern":
        return base + (f"reference-period climatological SST of the month {OUTCROP_PATTERN_SIGMA:+g}σ × the SST "
                       f"regression pattern at the same time ({date:%Y-%m}) and condition as the wind map")
    return base + f"the SST background near {date:%Y} (seasonal cycle + trend)"


def _diff_note(oc_mode: str, threshold: int) -> str:
    base = ("shading: m/s per 1σ; outcrop band outlines: dashed orange = early, solid blue = late; "
            f"black lines = the {threshold}°C isotherm early (dashed) and late (solid); SST = ")
    if oc_mode == "pattern":
        return base + f"climatological SST {OUTCROP_PATTERN_SIGMA:+g}σ × the SST pattern at that time"
    return base + "the SST background at that time"


def plot_epoch_maps(*args, layouts=None, **kwargs) -> Path:
    """Draw the early/late wind maps in every layout of `layouts` (default
    MAP_LAYOUTS); returns the first layout's path and prints the rest."""
    paths = [_plot_epoch_maps(*args, layout=lay, **kwargs) for lay in (layouts or MAP_LAYOUTS)]
    for extra in paths[1:]:
        print(f"  wrote {extra}")
    return paths[0]


def _plot_epoch_maps(
    lon, lat, slope_by_month: dict[int, np.ndarray], band_by_month: dict[int, np.ndarray],
    sst_by_month: dict[int, np.ndarray], region_code: str, threshold: int, variant, epoch_name: str,
    date: pd.Timestamp, vmax: float, output_dir: Path, layout: str = "months", oc_mode: str = "background",
) -> Path:
    L = _layout_setup(layout, len(slope_by_month))
    months = _layout_months(layout, slope_by_month)
    ncols = L["ncols"]
    nrows = (len(months) + ncols - 1) // ncols
    fig, axes, transform = _map_axes(ncols, nrows, L["panel"], L["dpi"])
    mesh = None
    for idx, month in enumerate(months):
        row, col = divmod(idx, ncols)
        ax = axes[idx]
        _decorate_map(ax, lon, lat, transform, row, col, nrows, L["label_fs"], L["tick_fs"])
        kw = dict(cmap=m.DIVERGING_CMAP, vmin=-vmax, vmax=vmax, shading="auto")
        if transform is not None:
            kw["transform"] = transform
        mesh = ax.pcolormesh(lon, lat, slope_by_month[month], **kw)
        band = band_by_month.get(month)
        if band is not None and band.any():
            _contour(ax, lon, lat, band.astype(float), 0.5, transform, colors=[BAND_COLOR], linewidths=1.6)
        sst = sst_by_month.get(month)
        if sst is not None:
            _contour(ax, lon, lat, sst, threshold, transform, colors=[ISOTHERM_COLOR], linewidths=0.9)
        ax.set_title(_panel_title(layout, month, idx), fontsize=L["title_fs"], color=m.INK_PRIMARY, loc="left", pad=4)
    for idx in range(len(months), len(axes)):
        axes[idx].axis("off")
    head = (f"ERA5 10m Wind Speed Anomaly vs. WWV Tendency, {_variant_label(variant)} evaluated {epoch_name.upper()} "
            f"(≈{date:%Y-%m})\n{m._prettify_region(region_code)}, > {threshold}°C")
    _titles(fig, layout, L, head, _epoch_note(oc_mode, threshold, date))
    cbar = fig.colorbar(mesh, ax=axes[: len(months)].tolist(), orientation="vertical",
                        fraction=0.03 if layout == "seasons" else 0.025, pad=0.02)
    cbar.set_label("Wind speed regression coefficient\n(m/s per 1σ)" if layout == "seasons"
                   else "Wind speed regression coefficient (m/s per 1σ)", color=m.INK_SECONDARY,
                   fontsize=L["label_fs"] + 1 if layout == "seasons" else 9)
    cbar.ax.tick_params(colors=m.INK_SECONDARY, labelsize=L["tick_fs"] + 1 if layout == "seasons" else 8)
    cbar.outline.set_edgecolor(m.AXIS_LINE)
    out = _out_path(output_dir, f"era5_wind_mod_regression_{_by_tag(layout)}_{region_code.lower().replace('-', '_')}"
                                f"_thr{threshold}{_oc_tag(oc_mode)}{_variant_tag(variant)}_{epoch_name}.png")
    return _finish(fig, out)


def plot_epoch_difference(*args, layouts=None, **kwargs) -> Path:
    """Late-minus-early wind map in every layout of `layouts` (default
    MAP_LAYOUTS); returns the first layout's path and prints the rest."""
    paths = [_plot_epoch_difference(*args, layout=lay, **kwargs) for lay in (layouts or MAP_LAYOUTS)]
    for extra in paths[1:]:
        print(f"  wrote {extra}")
    return paths[0]


def _plot_epoch_difference(
    lon, lat, slope_early: dict, slope_late: dict, band_early: dict, band_late: dict,
    sst_early: dict, sst_late: dict, region_code: str, threshold: int, variant,
    date_early: pd.Timestamp, date_late: pd.Timestamp, output_dir: Path, layout: str = "months",
    oc_mode: str = "background",
) -> Path:
    L = _layout_setup(layout, len(slope_early))
    months = _layout_months(layout, set(slope_early) & set(slope_late))
    diffs = {mo: slope_late[mo] - slope_early[mo] for mo in months}
    allv = np.concatenate([d.ravel() for d in diffs.values()])
    vmax = max(float(np.nanpercentile(np.abs(allv), 99)) if np.isfinite(allv).any() else 0.0, 1e-6)
    ncols = L["ncols"]
    nrows = (len(months) + ncols - 1) // ncols
    fig, axes, transform = _map_axes(ncols, nrows, L["panel"], L["dpi"])
    mesh = None
    for idx, month in enumerate(months):
        row, col = divmod(idx, ncols)
        ax = axes[idx]
        _decorate_map(ax, lon, lat, transform, row, col, nrows, L["label_fs"], L["tick_fs"])
        kw = dict(cmap=m.DIVERGING_CMAP, vmin=-vmax, vmax=vmax, shading="auto")
        if transform is not None:
            kw["transform"] = transform
        mesh = ax.pcolormesh(lon, lat, diffs[month], **kw)
        for band, color, ls in ((band_early.get(month), EARLY_COLOR, "--"), (band_late.get(month), LATE_COLOR, "-")):
            if band is not None and band.any():
                _contour(ax, lon, lat, band.astype(float), 0.5, transform, colors=[color], linewidths=1.5, linestyles=ls)
        for sst, color, ls in ((sst_early.get(month), EARLY_COLOR, "--"), (sst_late.get(month), LATE_COLOR, "-")):
            if sst is not None:
                _contour(ax, lon, lat, sst, threshold, transform, colors=["k"], linewidths=0.8, linestyles=ls)
        ax.set_title(_panel_title(layout, month, idx), fontsize=L["title_fs"], color=m.INK_PRIMARY, loc="left", pad=4)
    for idx in range(len(months), len(axes)):
        axes[idx].axis("off")
    head = (f"Change in Modulated Wind Speed Regression, late (≈{date_late:%Y-%m}) minus early (≈{date_early:%Y-%m})\n"
            f"{m._prettify_region(region_code)}, > {threshold}°C, {_variant_label(variant)}")
    _titles(fig, layout, L, head, _diff_note(oc_mode, threshold), top_months=0.84)
    if layout != "seasons":
        fig.subplots_adjust(bottom=0.06)
    cbar = fig.colorbar(mesh, ax=axes[: len(months)].tolist(), orientation="vertical",
                        fraction=0.03 if layout == "seasons" else 0.025, pad=0.02)
    cbar.set_label("Late − early wind regression coefficient\n(m/s per 1σ)" if layout == "seasons"
                   else "Late − early wind regression coefficient (m/s per 1σ)", color=m.INK_SECONDARY,
                   fontsize=L["label_fs"] + 1 if layout == "seasons" else 9)
    cbar.ax.tick_params(colors=m.INK_SECONDARY, labelsize=L["tick_fs"] + 1 if layout == "seasons" else 8)
    cbar.outline.set_edgecolor(m.AXIS_LINE)
    out = _out_path(output_dir, f"era5_wind_mod_regression_{_by_tag(layout)}_{region_code.lower().replace('-', '_')}"
                                f"_thr{threshold}{_oc_tag(oc_mode)}{_variant_tag(variant)}_diff.png")
    return _finish(fig, out)


def _style_axis(ax, grid_axis="y"):
    ax.set_facecolor(m.CHART_SURFACE)
    ax.grid(True, which="major", axis=grid_axis, color=m.GRIDLINE, linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_color(m.AXIS_LINE)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(colors=m.INK_SECONDARY, labelsize=8)


def _panel_grid(n_rows: int, n_cols: int, width=6.2, height=3.0):
    fig, axes = m.plt.subplots(n_rows, n_cols, figsize=(width * n_cols, height * n_rows), dpi=150, squeeze=False)
    fig.patch.set_facecolor(m.CHART_SURFACE)
    return fig, axes


def plot_edge_latitude_by_month(
    edges_by_threshold: dict[int, dict[str, dict]], region_code: str, date_early, date_late, output_dir: Path,
    oc_mode: str = "background", file_tag: str = "",
) -> Path:
    thresholds = sorted(edges_by_threshold)
    fig, axes = _panel_grid(len(thresholds), 2)
    for r, thr in enumerate(thresholds):
        for c, hemi in enumerate(("N", "S")):
            ax = axes[r][c]
            _style_axis(ax)
            e, l = edges_by_threshold[thr]["early"], edges_by_threshold[thr]["late"]
            months = list(range(1, 13))
            ye = [e[(mo, hemi)]["Global"][0] if (mo, hemi) in e else np.nan for mo in months]
            yl = [l[(mo, hemi)]["Global"][0] if (mo, hemi) in l else np.nan for mo in months]
            ax.plot(months, ye, color=EARLY_COLOR, linestyle="--", marker="o", ms=3.5, lw=1.6, label=f"early (≈{date_early:%Y})")
            ax.plot(months, yl, color=LATE_COLOR, linestyle="-", marker="o", ms=3.5, lw=1.6, label=f"late (≈{date_late:%Y})")
            both = sorted(valid_months(e, hemi, "Global") & valid_months(l, hemi, "Global"))
            shift = (mean_over_months(l, hemi, "Global", both) - mean_over_months(e, hemi, "Global", both)) if both else float("nan")
            ax.set_xticks(months)
            ax.set_xticklabels([n[0] for n in m._MONTH_NAMES])
            if r == len(thresholds) - 1:
                ax.set_xlabel("Calendar month", color=m.INK_SECONDARY, fontsize=9)
            if c == 0:
                ax.set_ylabel("Poleward warm-edge |latitude| (°)", color=m.INK_SECONDARY, fontsize=9)
            hemi_name = "Northern" if hemi == "N" else "Southern"
            txt = "n/a" if not np.isfinite(shift) else f"{shift:+.2f}° ({'poleward' if shift > 0 else 'equatorward'})"
            ax.set_title(f"({chr(ord('a') + 2 * r + c)}) > {thr}°C, {hemi_name} Hemisphere   annual-mean shift {txt}", fontsize=10,
                         color=m.INK_PRIMARY, loc="left", pad=6)
            if r == 0 and c == 0:
                ax.legend(frameon=False, fontsize=8, labelcolor=m.INK_PRIMARY)
    fig.subplots_adjust(hspace=0.5, top=0.9)
    w._stack_title(fig, f"Poleward Warm Edge of Each WWV Threshold's Isotherm, Early vs. Late — {m._prettify_region(region_code)}",
                   f"Median over longitudes of the most poleward ocean point at or above the threshold; "
                   f"SST = {_oc_desc(oc_mode, short=True)}.")
    return _finish(fig, _out_path(output_dir, f"era5_wind_mod_edge_lat_{region_code.lower().replace('-', '_')}{file_tag}.png"))


def plot_edge_latitude_series(
    series_by_threshold: dict[int, pd.DataFrame], region_code: str, date_early, date_late, output_dir: Path,
    oc_mode: str = "background", file_tag: str = "",
) -> Path:
    thresholds = sorted(series_by_threshold)
    fig, axes = _panel_grid(len(thresholds), 2)
    for r, thr in enumerate(thresholds):
        df = series_by_threshold[thr]
        for c, hemi in enumerate(("N", "S")):
            ax = axes[r][c]
            _style_axis(ax)
            trend_txt = "   (no edge)"
            for group, color, lw in (("Global", m.INK_PRIMARY, 1.8), ("Pacific", m.INDEX_LINE_COLORS[2], 1.1)):
                sub = df[(df.hemisphere == hemi) & (df.group == group)].dropna(subset=["edge_lat_abs_deg"])
                if len(sub) < 3:
                    continue
                ax.plot(sub.year, sub.edge_lat_abs_deg, color=color, lw=lw, label=group)
                if group == "Global":
                    slope, intercept = np.polyfit(sub.year, sub.edge_lat_abs_deg, 1)
                    ax.plot(sub.year, intercept + slope * sub.year, color=LATE_COLOR, ls="--", lw=1.2)
                    trend_txt = f"   trend {slope * 10:+.2f}°/decade"
            ax.axvline(date_early.year, color=EARLY_COLOR, lw=1.0, ls=":")
            ax.axvline(date_late.year, color=LATE_COLOR, lw=1.0, ls=":")
            hemi_name = "Northern" if hemi == "N" else "Southern"
            ttl = f"({chr(ord('a') + 2 * r + c)}) > {thr}°C, {hemi_name} Hemisphere{trend_txt}"
            ax.set_title(ttl, fontsize=10, color=m.INK_PRIMARY, loc="left", pad=6)
            if c == 0:
                ax.set_ylabel("Annual-mean edge |latitude| (°)", color=m.INK_SECONDARY, fontsize=9)
            if r == len(thresholds) - 1:
                ax.set_xlabel("Year", color=m.INK_SECONDARY, fontsize=9)
            if r == 0 and c == 0:
                ax.legend(frameon=False, fontsize=8, labelcolor=m.INK_PRIMARY)
    fig.subplots_adjust(hspace=0.5, top=0.9)
    bg_txt = (f"SST background: {SST_BACKGROUND_MODE}" if oc_mode == "background"
              else f"SST = {_oc_desc(oc_mode, short=True)}")
    w._stack_title(fig, f"Poleward Warm Edge of Each Threshold Isotherm Through Time — {m._prettify_region(region_code)}",
                   f"{bg_txt}; dashed = linear trend of the global median; dotted verticals = early and late epochs.")
    return _finish(fig, _out_path(output_dir, f"era5_wind_mod_edge_lat_series_{region_code.lower().replace('-', '_')}{file_tag}.png"))


def plot_edge_shift_basins(shift_df: pd.DataFrame, region_code: str, output_dir: Path, file_tag: str = "") -> Path:
    thresholds = sorted(shift_df.threshold_C.unique())
    groups = ["Global"] + list(BASINS)
    fig, axes = _panel_grid(len(thresholds), 1, width=7.0, height=2.8)
    for r, thr in enumerate(thresholds):
        ax = axes[r][0]
        _style_axis(ax)
        ax.axhline(0.0, color=m.AXIS_LINE, lw=1.0)
        sub = shift_df[shift_df.threshold_C == thr]
        x = np.arange(len(groups))
        for k, (hemi, color) in enumerate((("N", m.INDEX_LINE_COLORS[0]), ("S", m.INDEX_LINE_COLORS[1]))):
            vals = [float(sub[(sub.hemisphere == hemi) & (sub.group == g)].shift_deg_poleward.iloc[0])
                    if ((sub.hemisphere == hemi) & (sub.group == g)).any() else np.nan for g in groups]
            ax.bar(x + (k - 0.5) * 0.36, vals, width=0.34, color=color, zorder=3,
                   label="Northern Hemisphere" if hemi == "N" else "Southern Hemisphere")
        ax.set_xticks(x)
        ax.set_xticklabels(groups)
        ax.set_ylabel("Shift, late − early (° poleward)", color=m.INK_SECONDARY, fontsize=9)
        ax.set_title(f"({chr(ord('a') + r)}) > {thr}°C", fontsize=10, color=m.INK_PRIMARY, loc="left", pad=6)
        if r == 0:
            ax.legend(frameon=False, fontsize=8, labelcolor=m.INK_PRIMARY)
    fig.subplots_adjust(hspace=0.55, top=0.9)
    w._stack_title(fig, f"Poleward Migration of the Isotherm Warm Edge by Basin — {m._prettify_region(region_code)}",
                   "Positive = poleward in both hemispheres; blank = no edge in one of the epochs.")
    return _finish(fig, _out_path(output_dir, f"era5_wind_mod_edge_shift_basins_{region_code.lower().replace('-', '_')}{file_tag}.png"))


def _early_late_envelope(ax, d: pd.DataFrame, value_col: str, offset: float) -> bool:
    """Gray surrogate range behind one epoch's bars (columns '<value_col>_null_lo/_hi'), ticks over them."""
    lo_c, hi_c = f"{value_col}_null_lo", f"{value_col}_null_hi"
    if lo_c not in d.columns or hi_c not in d.columns:
        return False
    lo, hi = d[lo_c].to_numpy(float), d[hi_c].to_numpy(float)
    good = np.isfinite(lo) & np.isfinite(hi)
    if not good.any():
        return False
    xs = d["month"].to_numpy(float)[good] + offset
    ax.bar(xs, (hi - lo)[good], bottom=lo[good], width=0.40, color=w.NULL_ENVELOPE_COLOR, alpha=0.30,
           linewidth=0, zorder=2)
    ax.hlines(np.concatenate([lo[good], hi[good]]), np.tile(xs - 0.2, 2), np.tile(xs + 0.2, 2),
              color="#4d4d4d", linewidth=1.0, zorder=4)
    return True


def plot_early_late_bars(
    stats: pd.DataFrame, region_code: str, variant, value_col: str, ylabel: str, title: str, suffix: str,
    output_dir: Path, ref_line: float = 0.0, oc_mode: str = "background",
    annotations: dict | None = None,
) -> Path:
    thresholds = sorted(stats.threshold_C.unique())
    ncols = 2 if len(thresholds) > 1 else 1
    nrows = (len(thresholds) + ncols - 1) // ncols
    fig, axes = _panel_grid(nrows, ncols, width=max(6.5, 11.0 / ncols), height=3.6)
    flat = axes.flatten()
    has_null = False
    for idx, thr in enumerate(thresholds):
        ax = flat[idx]
        _style_axis(ax)
        ax.axhline(ref_line, color=m.AXIS_LINE, lw=1.0, zorder=1)
        sub = stats[stats.threshold_C == thr]
        for k, (epoch, color) in enumerate((("early", EARLY_COLOR), ("late", LATE_COLOR))):
            d = sub[sub.epoch == epoch].sort_values("month")
            has_null = _early_late_envelope(ax, d, value_col, (k - 0.5) * 0.38) or has_null
            ax.bar(d.month + (k - 0.5) * 0.38, d[value_col], width=0.36, color=color, zorder=3, label=epoch)
        w._annotate_panel(ax, (annotations or {}).get(thr), fontsize=6.6)
        ax.set_xticks(range(1, 13))
        ax.set_xticklabels([n[0] for n in m._MONTH_NAMES])
        ax.set_title(f"({chr(ord('a') + idx)}) > {thr}°C", fontsize=10, color=m.INK_PRIMARY, loc="left", pad=6)
        if idx % ncols == 0:
            ax.set_ylabel(ylabel, color=m.INK_SECONDARY, fontsize=9)
    for idx in range(len(thresholds), len(flat)):
        flat[idx].axis("off")
    handles = [m.Patch(facecolor=EARLY_COLOR, label="early"), m.Patch(facecolor=LATE_COLOR, label="late")]
    if has_null:
        handles.append(w._envelope_legend_handle())
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, -0.02), ncol=3, frameon=False,
               fontsize=8.5, labelcolor=m.INK_PRIMARY)
    fig.subplots_adjust(hspace=0.5, bottom=0.2)
    sign_note = ("" if (ref_line == 1.0 or suffix in ("band_abs_slope", "local_sig_frac")) else
                 " Predictor = standardized WWV tendency (positive = building up), so a negative value means "
                 "anomalously weak wind accompanies WWV build-up.")
    w._stack_title(
        fig, f"{title} — {m._prettify_region(region_code)}",
        f"{_variant_label(variant).capitalize()}; outcrop band relocated for each epoch from "
        f"{_oc_desc(oc_mode, short=True)}.{sign_note}")
    return _finish(fig, _out_path(output_dir, f"era5_wind_mod_{suffix}_{region_code.lower().replace('-', '_')}"
                                              f"{_oc_tag(oc_mode)}{_variant_tag(variant)}.png"))


def plot_change_bars(
    change: pd.DataFrame, region_code: str, variant, output_dir: Path, oc_mode: str = "background",
    annotations: dict | None = None, value_col: str = "band_mean_slope_change",
    ylabel: str = "Late minus early band-mean\ncoefficient (m/s per 1σ)",
    title: str = "Change in the Outcrop Wind Coefficient, Late minus Early", suffix: str = "band_change",
) -> Path:
    """Late-minus-early change of the band-mean wind coefficient per calendar month, with the
    surrogate range of that change behind each bar. `change` has columns threshold_C, month,
    band_mean_slope_change and its _null_lo/_null_hi. Negative = the wind response at the outcrop
    became MORE entrainment-like (weaker wind with WWV build-up) from the early to the late date."""
    thresholds = sorted(change.threshold_C.unique())
    ncols = 2 if len(thresholds) > 1 else 1
    nrows = (len(thresholds) + ncols - 1) // ncols
    fig, axes = _panel_grid(nrows, ncols, width=max(6.5, 11.0 / ncols), height=3.6)
    flat = axes.flatten()
    has_null = False
    for idx, thr in enumerate(thresholds):
        ax = flat[idx]
        _style_axis(ax)
        ax.axhline(0.0, color=m.AXIS_LINE, lw=1.0, zorder=1)
        d = change[change.threshold_C == thr].sort_values("month")
        has_null = w._draw_null_envelope(ax, d, value_col) or has_null
        colors = [w.WIND_CONSISTENT_COLOR if v < 0 else w.WIND_INCONSISTENT_COLOR for v in d[value_col]]
        ax.bar(d.month, d[value_col], width=0.7, color=colors, zorder=3)
        w._annotate_panel(ax, (annotations or {}).get(thr), fontsize=6.6)
        ax.set_xticks(range(1, 13))
        ax.set_xticklabels([n[0] for n in m._MONTH_NAMES])
        n_neg = int((d[value_col] < 0).sum())
        ax.set_title(f"({chr(ord('a') + idx)}) > {thr}°C   ({n_neg}/{len(d)} months more negative late)",
                     fontsize=10, color=m.INK_PRIMARY, loc="left", pad=6)
        if idx % ncols == 0:
            ax.set_ylabel(ylabel, color=m.INK_SECONDARY, fontsize=9)
    for idx in range(len(thresholds), len(flat)):
        flat[idx].axis("off")
    handles = [m.Patch(facecolor=w.WIND_CONSISTENT_COLOR, label="Negative (late more entrainment-like than early)"),
               m.Patch(facecolor=w.WIND_INCONSISTENT_COLOR, label="Positive (late less entrainment-like)")]
    if has_null:
        handles.append(w._envelope_legend_handle())
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, -0.02), ncol=2, frameon=False,
               fontsize=9, labelcolor=m.INK_PRIMARY)
    fig.subplots_adjust(hspace=0.5, bottom=0.27)
    w._stack_title(
        fig, f"{title} — {m._prettify_region(region_code)}",
        f"{_variant_label(variant).capitalize()}; outcrop band relocated for each epoch from "
        f"{_oc_desc(oc_mode, short=True)}. Each surrogate's change is late minus early for the same random-phase "
        "WWV tendency, so the gray range is the change expected by chance.")
    return _finish(fig, _out_path(output_dir, f"era5_wind_mod_{suffix}_{region_code.lower().replace('-', '_')}"
                                              f"{_oc_tag(oc_mode)}{_variant_tag(variant)}.png"))


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------


def main():
    m._check_netcdf_backends()
    variants = tuple(MODULATION_VARIANTS)
    oc_modes = tuple(OUTCROP_MODES)
    bad = [o for o in oc_modes if o not in ("pattern", "background")]
    if bad or not oc_modes:
        sys.exit(f"OUTCROP_MODES must be a non-empty tuple of 'pattern' and/or 'background'; got {OUTCROP_MODES!r}")
    modc = None
    if any(v != "unconstrained" for v in variants):
        import modulation_regression_sst_pattern_amplitude_constrained as modc

    wwv_diff = m.load_wwv_diff_csv(m.WWV_DIFF_CSV)
    by_region: dict[str, dict[int, str]] = {}
    for col in wwv_diff.columns:
        parsed = m._parse_wwv_diff_column(col)
        if parsed is not None:
            by_region.setdefault(parsed[1], {})[parsed[0]] = col
    if not by_region:
        sys.exit(f"No WWV_<N>C_<region>_m3_ddt columns found in {m.WWV_DIFF_CSV}.")
    print(f"Loaded WWV tendency series for regions: {list(by_region)}")

    m._ensure_ersst_download(m.ERSST_LOCAL_PATH, m.ERSST_URL, force=m.FORCE_REDOWNLOAD)
    print(f"Loading {m.ERSST_LOCAL_PATH}...")
    lon, lat, sst_time, sst = m.load_ersst(m.ERSST_LOCAL_PATH)
    ny, nx = len(lat), len(lon)
    sst_2d = sst.reshape(len(sst_time), ny * nx)
    lat_flat = np.repeat(lat, nx)
    area_weights = mod._area_weights(lat, nx)
    cell_area = w.cell_area_flat(lat, lon)

    print(f"Loading {w.ERA5_WIND_PATH}...")
    wlon, wlat, wind_time, u, v = w.load_era5_wind(w.ERA5_WIND_PATH)
    u2 = w.regrid_bilinear_to_ersst_grid(wlon, wlat, u, lon, lat).reshape(len(wind_time), ny * nx)
    v2 = w.regrid_bilinear_to_ersst_grid(wlon, wlat, v, lon, lat).reshape(len(wind_time), ny * nx)
    del u, v
    speed = np.sqrt(u2**2 + v2**2)
    del u2, v2
    wind_fitted, wind_anom = m.fit_seasonal_trend(wind_time, speed, m.REFERENCE_START, m.REFERENCE_END)
    # same further matched-period detrend the SST modulation scripts apply
    wind_anom_proj = m.detrend_linear_quadratic_2d(wind_time, wind_anom)
    del speed, wind_anom

    print("Fitting SST seasonal cycle + trend (isotherm background / SST anomaly)...")
    sst_fitted, sst_anom = m.fit_seasonal_trend(sst_time, sst_2d, m.REFERENCE_START, m.REFERENCE_END)
    sst_anom_proj = sst_clim = None
    if "pattern" in oc_modes:
        # the SST field the SST modulation scripts fit their patterns to
        sst_anom_proj = m.detrend_linear_quadratic_2d(sst_time, sst_anom)
        sst_clim = w.compute_sst_climatology_by_month(sst_time, sst_2d)
    del sst_anom
    if "background" not in oc_modes:
        del sst_fitted
        sst_fitted = None

    band_rows, edge_rows, series_rows, shift_rows = [], [], [], []
    global_rows, change_rows = [], []
    for region_code, thresholds in by_region.items():
        lat_min, lat_max = w._parse_region_lat_bounds(region_code)
        in_region = w.region_mask(lat_flat, lat_min, lat_max)
        print(f"\n=== {region_code} (latitude {lat_min}° to {lat_max}°) ===")
        # per outcrop definition (oc_mode, variant-or-None): {threshold: ...} for the summary figures
        edges_store: dict = {}
        series_store: dict = {}
        shift_store: dict = {}
        stats_by_key: dict = {}          # (oc_mode, variant) -> list of band-stat rows
        ann_store: dict = {}             # (oc_mode, variant) -> {kind: {threshold: panel text}}
        change_store: dict = {}          # (oc_mode, variant) -> list of per-threshold change DataFrames
        date_e_region = date_l_region = None

        for threshold, ddt_col in sorted(thresholds.items()):
            tendency = wwv_diff[ddt_col].dropna()
            predictor_std = (tendency - tendency.mean()) / tendency.std()
            print(f"  {ddt_col}: fitting modulated wind regression...")
            patterns = mod.modulation_regression_map_by_month(
                predictor_std, wind_anom_proj, wind_time, EPOCH,
                area_weights=area_weights if WIND_REMOVE_AREA_MEAN else None,
                variance_fit_degree=VARIANCE_FIT_DEGREE, cov_fit_degree=COV_FIT_DEGREE,
            )
            if not patterns:
                print(f"    Skipping {ddt_col}: no calendar month had enough overlapping wind data.")
                continue
            t_early, t_late = resolve_epochs(predictor_std, sst_time, wind_time, patterns)
            date_e, date_l = _t_to_date(t_early), _t_to_date(t_late)
            date_e_region, date_l_region = date_e, date_l
            print(f"    early t={t_early:.0f} mo ({date_e:%Y-%m}), late t={t_late:.0f} mo ({date_l:%Y-%m}) "
                  f"since {EPOCH:%Y-%m}")

            # --- SST modulated pattern for the "pattern" outcrop: same predictor, EPOCH, degrees ---
            sst_patterns = None
            modes_here = list(oc_modes)
            if "pattern" in oc_modes:
                print(f"    fitting the modulated SST pattern for the outcrop (same condition as the wind map)...")
                sst_patterns = mod.modulation_regression_map_by_month(
                    predictor_std, sst_anom_proj, sst_time, EPOCH,
                    area_weights=area_weights if SST_PATTERN_REMOVE_AREA_MEAN else None,
                    variance_fit_degree=VARIANCE_FIT_DEGREE, cov_fit_degree=COV_FIT_DEGREE,
                )
                if not sst_patterns:
                    print("    WARNING: no SST pattern could be fitted; skipping the 'pattern' outcrop for this threshold.")
                    modes_here = [o for o in modes_here if o != "pattern"]
                    if not modes_here:
                        continue

            # climatological isotherm edge (reference for how far the pattern displaces it)
            edges_clim = None
            if sst_patterns:
                edges_clim = edges_for_background(sst_clim, lon, lat, ny, nx, threshold, lat_min, lat_max)

            def sst_slope_at(t, variant):
                """{month: (n_grid,) SST regression pattern} at time t for this variant."""
                if variant == "unconstrained":
                    return mod.modulated_slope_at_time(sst_patterns, t)
                return modc.modulated_slope_at_time(
                    sst_patterns, t, amplitude_constrained=True, area_weights=area_weights, constraint_power=variant)

            def build_outcrop(oc_mode, variant):
                """Everything that depends on how the outcrop is located, for one definition."""
                if oc_mode == "background":
                    bg_at_t = lambda t: sst_background_at(sst_time, sst_fitted, sst_2d, _t_to_date(t))
                    bg_at_year = lambda yr: sst_background_at(sst_time, sst_fitted, sst_2d, pd.Timestamp(yr, 7, 1))
                else:
                    def bg_at_t(t, _v=variant):
                        return pattern_outcrop_field(sst_clim, sst_slope_at(t, _v), OUTCROP_PATTERN_SIGMA)

                    def bg_at_year(yr, _v=variant):
                        t = min(max(_date_to_t(pd.Timestamp(yr, 7, 1)), t_early), t_late)
                        return bg_at_t(t, _v)
                bg = {"early": bg_at_t(t_early), "late": bg_at_t(t_late)}
                bands = {ep: {mo: w.isotherm_band_mask(f, threshold, ISOTHERM_BAND_HALF_WIDTH_C, lat_flat, lat_min, lat_max)
                              for mo, f in bg[ep].items()} for ep in bg}
                edges = {ep: edges_for_background(bg[ep], lon, lat, ny, nx, threshold, lat_min, lat_max) for ep in bg}
                years = list(range(date_e.year, date_l.year + 1))
                ser = edge_timeseries(bg_at_year, lon, lat, ny, nx, threshold, lat_min, lat_max, years)
                ser.insert(0, "region", region_code)
                ser.insert(1, "outcrop", oc_mode)
                ser.insert(2, "variant", str(variant) if oc_mode == "pattern" else "")
                return {"bg": bg, "bands": bands, "edges": edges, "series": ser}

            outcrops: dict = {}

            def get_outcrop(oc_mode, variant):
                key = (oc_mode, variant if oc_mode == "pattern" else None)
                if key in outcrops:
                    return key, outcrops[key]
                oc = build_outcrop(oc_mode, variant)
                outcrops[key] = oc
                # ---- edge rows, series, shifts (once per definition) ----
                edges, ser = oc["edges"], oc["series"]
                vtxt = str(variant) if oc_mode == "pattern" else ""
                for ep in edges:
                    for (mo, hemi), stat in edges[ep].items():
                        for group, (val, n) in stat.items():
                            edge_rows.append({"region": region_code, "threshold_C": threshold, "outcrop": oc_mode,
                                              "variant": vtxt, "epoch": ep,
                                              "date": f"{(date_e if ep == 'early' else date_l):%Y-%m}", "month": mo,
                                              "hemisphere": hemi, "group": group, "edge_lat_abs_deg": val,
                                              "n_longitudes": n})
                series_rows.append(ser)
                edges_store.setdefault(key, {})[threshold] = edges
                series_store.setdefault(key, {})[threshold] = ser
                this_shift = []
                for hemi in ("N", "S"):
                    for group in ["Global"] + list(BASINS):
                        both = sorted(valid_months(edges["early"], hemi, group) & valid_months(edges["late"], hemi, group))
                        e_mean = mean_over_months(edges["early"], hemi, group, both) if both else float("nan")
                        l_mean = mean_over_months(edges["late"], hemi, group, both) if both else float("nan")
                        sub = ser[(ser.hemisphere == hemi) & (ser.group == group)].dropna(subset=["edge_lat_abs_deg"])
                        trend = float(np.polyfit(sub.year, sub.edge_lat_abs_deg, 1)[0] * 10.0) if len(sub) >= 5 else float("nan")
                        row = {"region": region_code, "threshold_C": threshold, "outcrop": oc_mode, "variant": vtxt,
                               "hemisphere": hemi, "group": group,
                               "early_edge_lat_abs_deg": e_mean, "late_edge_lat_abs_deg": l_mean,
                               "shift_deg_poleward": l_mean - e_mean if both else float("nan"),
                               "n_months_compared": len(both), "trend_deg_per_decade": trend,
                               "early_displacement_vs_clim_deg": float("nan"),
                               "late_displacement_vs_clim_deg": float("nan")}
                        if oc_mode == "pattern" and edges_clim is not None:
                            bc = sorted(valid_months(edges["early"], hemi, group) & valid_months(edges["late"], hemi, group)
                                        & valid_months(edges_clim, hemi, group))
                            if bc:
                                c_mean = mean_over_months(edges_clim, hemi, group, bc)
                                row["early_displacement_vs_clim_deg"] = mean_over_months(edges["early"], hemi, group, bc) - c_mean
                                row["late_displacement_vs_clim_deg"] = mean_over_months(edges["late"], hemi, group, bc) - c_mean
                        shift_rows.append(row)
                        this_shift.append(row)
                shift_store.setdefault(key, []).append(pd.DataFrame(this_shift))
                label = f"{oc_mode}" + (f", variant {variant}" if oc_mode == "pattern" else "")
                sh = [r for r in this_shift if r["group"] == "Global"]
                print(f"    [{label}] isotherm warm-edge shift (global median, late-early, + = poleward): "
                      + ", ".join(f"{r['hemisphere']}: {r['shift_deg_poleward']:+.2f}° "
                                  f"(trend {r['trend_deg_per_decade']:+.2f}°/dec)" for r in sh))
                if oc_mode == "pattern":
                    print(f"    [{label}] displacement of the edge by the {OUTCROP_PATTERN_SIGMA:+g}σ SST pattern vs. "
                          "climatology (+ = poleward): "
                          + ", ".join(f"{r['hemisphere']}: early {r['early_displacement_vs_clim_deg']:+.2f}°, "
                                      f"late {r['late_displacement_vs_clim_deg']:+.2f}°" for r in sh))
                return key, oc

            # --- wind background (fitted speed) at each epoch ---
            wbg = {}
            for ep, date in (("early", date_e), ("late", date_l)):
                wbg[ep] = {mo: wind_fitted[_nearest_index_with_month(wind_time, mo, date)]
                           for mo in range(1, 13) if _nearest_index_with_month(wind_time, mo, date) is not None}

            # --- evaluate the modulated wind pattern for each variant ---
            for variant in variants:
                if variant == "unconstrained":
                    slope_at = lambda t: mod.modulated_slope_at_time(patterns, t)
                else:
                    slope_at = lambda t, _v=variant: modc.modulated_slope_at_time(
                        patterns, t, amplitude_constrained=True, area_weights=area_weights, constraint_power=_v)
                slopes = {"early": slope_at(t_early), "late": slope_at(t_late)}
                slopes_2d = {ep: {mo: s.reshape(ny, nx) for mo, s in slopes[ep].items()} for ep in slopes}
                allv = np.concatenate([s.ravel() for ep in slopes_2d for s in slopes_2d[ep].values()])
                vmax = max(float(np.nanpercentile(np.abs(allv), 99)) if np.isfinite(allv).any() else 0.0, 1e-6)

                null_res = {}
                if RUN_GLOBAL_EFFECT_TEST:
                    band_sets = {oc_mode: get_outcrop(oc_mode, variant)[1]["bands"] for oc_mode in modes_here}
                    constraint_fn = None
                    if variant != "unconstrained":
                        constraint_fn = lambda cov, var, _v=variant: modc._apply_amplitude_constraint(
                            cov, var, area_weights, power=_v)
                    print(f"    global-effect test [{_variant_label(variant)}]: {N_SURROGATES} phase-randomized "
                          "WWV-tendency surrogates through the full modulation regression (bands held fixed)...")
                    null_res = surrogate_modulated_statistics(
                        predictor_std, wind_anom_proj, wind_time, EPOCH, {"early": t_early, "late": t_late},
                        band_sets, in_region, lat_flat,
                        area_weights=area_weights if WIND_REMOVE_AREA_MEAN else None, constraint_fn=constraint_fn,
                        n_surrogates=N_SURROGATES, seed=SURROGATE_SEED, chunk=SURROGATE_CHUNK,
                        variance_fit_degree=VARIANCE_FIT_DEGREE, cov_fit_degree=COV_FIT_DEGREE,
                        area_flat=cell_area)

                for oc_mode in modes_here:
                    key, oc = get_outcrop(oc_mode, variant)
                    bg, bands = oc["bg"], oc["bands"]
                    sst_2dmaps = {ep: {mo: f.reshape(ny, nx) for mo, f in bg[ep].items()} for ep in bg}
                    band_2d = {ep: {mo: b.reshape(ny, nx) for mo, b in bands[ep].items()} for ep in bands}
                    for ep, date in (("early", date_e), ("late", date_l)):
                        p = plot_epoch_maps(lon, lat, slopes_2d[ep], band_2d[ep], sst_2dmaps[ep], region_code, threshold,
                                            variant, ep, date, vmax, OUTPUT_DIR, oc_mode=oc_mode)
                        print(f"    wrote {p}")
                    p = plot_epoch_difference(lon, lat, slopes_2d["early"], slopes_2d["late"], band_2d["early"],
                                              band_2d["late"], sst_2dmaps["early"], sst_2dmaps["late"], region_code,
                                              threshold, variant, date_e, date_l, OUTPUT_DIR, oc_mode=oc_mode)
                    print(f"    wrote {p}")
                    stats_rows = stats_by_key.setdefault((oc_mode, variant), [])
                    first_row = len(band_rows)
                    for ep, date in (("early", date_e), ("late", date_l)):
                        n_cons = n_valid = 0
                        for mo, s in slopes[ep].items():
                            if mo not in bands[ep] or mo not in wbg[ep]:
                                continue
                            st = band_wind_stats(s, bands[ep][mo], in_region, wbg[ep][mo], lat_flat)
                            row = {"region": region_code, "threshold_C": threshold, "outcrop": oc_mode,
                                   "variant": str(variant), "epoch": ep, "date": f"{date:%Y-%m}",
                                   "t_months": t_early if ep == "early" else t_late,
                                   "month": mo, **st, "consistent_with_entrainment":
                                   (st["band_mean_slope"] < 0) if np.isfinite(st["band_mean_slope"]) else None}
                            band_rows.append(row)
                            stats_rows.append(row)
                            if np.isfinite(st["band_mean_slope"]):
                                n_valid += 1
                                n_cons += st["band_mean_slope"] < 0
                        print(f"    [{_variant_label(variant)}, {oc_mode} outcrop] {ep}: band-mean wind slope negative "
                              f"(entrainment-consistent) in {n_cons}/{n_valid} months")

                    res_mode = null_res.get(oc_mode)
                    if res_mode and all(len(res_mode[ep]["months"]) for ep in ("early", "late")):
                        aggs = {}
                        for ep in ("early", "late"):
                            bg_ep = {r["month"]: r["background_wind_speed_m_s"]
                                     for r in band_rows[first_row:] if r["epoch"] == ep}
                            per_month, aggs[ep] = w.summarize_surrogate_statistics(res_mode[ep], bg_ep)
                            per_month = per_month.rename(columns={
                                "pct_modulation_of_background_wind_null_lo": "pct_modulation_null_lo",
                                "pct_modulation_of_background_wind_null_hi": "pct_modulation_null_hi"})
                            for r in band_rows[first_row:]:
                                if r["epoch"] == ep and r["month"] in per_month.index:
                                    r.update(per_month.loc[r["month"]].to_dict())
                            global_rows.append({"region": region_code, "threshold_C": threshold, "outcrop": oc_mode,
                                                "variant": str(variant), "epoch": ep,
                                                "date": f"{(date_e if ep == 'early' else date_l):%Y-%m}", **aggs[ep]})
                        chg_pm, agg_c = summarize_change(res_mode["early"], res_mode["late"])
                        global_rows.append({"region": region_code, "threshold_C": threshold, "outcrop": oc_mode,
                                            "variant": str(variant), "epoch": "late_minus_early",
                                            "date": f"{date_e:%Y-%m} -> {date_l:%Y-%m}", **agg_c})
                        if len(chg_pm):
                            chg = chg_pm.reset_index()
                            chg.insert(0, "threshold_C", threshold)
                            chg.insert(0, "region", region_code)
                            chg.insert(2, "outcrop", oc_mode)
                            chg.insert(3, "variant", str(variant))
                            change_rows.append(chg)
                            change_store.setdefault((oc_mode, variant), []).append(chg)
                        texts = _ann_texts(aggs["early"], aggs["late"], agg_c)
                        for kind, txt in texts.items():
                            ann_store.setdefault((oc_mode, variant), {}).setdefault(kind, {})[threshold] = txt
                        print(f"    [{_variant_label(variant)}, {oc_mode} outcrop] annual-mean band coefficient: "
                              f"early {aggs['early']['annual_band_slope']:+.4f} (p(neg) {w._fmt_p(aggs['early']['annual_band_slope_p_low'])}), "
                              f"late {aggs['late']['annual_band_slope']:+.4f} (p(neg) {w._fmt_p(aggs['late']['annual_band_slope_p_low'])})"
                              + (f"; locally significant band cells: early "
                                 f"{aggs['early']['annual_band_local_sig_fraction_sur_pct']:.1f}% (p(excess) "
                                 f"{w._fmt_p(aggs['early']['annual_band_local_sig_fraction_sur_pct_p_high'])}), late "
                                 f"{aggs['late']['annual_band_local_sig_fraction_sur_pct']:.1f}% (p(excess) "
                                 f"{w._fmt_p(aggs['late']['annual_band_local_sig_fraction_sur_pct_p_high'])})")
                              + (f"; |coeff| early {aggs['early']['annual_band_mean_abs_slope']:.4f} "
                                 f"(p(above) {w._fmt_p(aggs['early']['annual_band_mean_abs_slope_p_high'])}), late "
                                 f"{aggs['late']['annual_band_mean_abs_slope']:.4f} "
                                 f"(p(above) {w._fmt_p(aggs['late']['annual_band_mean_abs_slope_p_high'])})")
                              + (f"; area-integrated: early {aggs['early']['annual_area_integrated_wind_response']:+.4f} "
                                 f"(p(neg) {w._fmt_p(aggs['early']['annual_area_integrated_p_low'])}), late "
                                 f"{aggs['late']['annual_area_integrated_wind_response']:+.4f} "
                                 f"(p(neg) {w._fmt_p(aggs['late']['annual_area_integrated_p_low'])}), late-early "
                                 f"p(2-sided) {w._fmt_p(agg_c.get('annual_area_integrated_change_p_two', float('nan')))}")
                              + (f"; late-early {agg_c['annual_band_slope_change']:+.4f} "
                                 f"(p(more neg late) {w._fmt_p(agg_c['annual_band_slope_change_p_low'])}, "
                                 f"p(2-sided) {w._fmt_p(agg_c['annual_band_slope_change_p_two'])})" if agg_c.get("n_months") else ""))

        # ---- per-region summary figures ----
        for key in list(edges_store):
            oc_mode, vkey = key
            tag = _oc_tag(oc_mode) + (_variant_tag(vkey) if oc_mode == "pattern" and vkey is not None else "")
            print(f"  wrote {plot_edge_latitude_by_month(edges_store[key], region_code, date_e_region, date_l_region, OUTPUT_DIR, oc_mode, tag)}")
            print(f"  wrote {plot_edge_latitude_series(series_store[key], region_code, date_e_region, date_l_region, OUTPUT_DIR, oc_mode, tag)}")
            print(f"  wrote {plot_edge_shift_basins(pd.concat(shift_store[key]), region_code, OUTPUT_DIR, tag)}")
        for (oc_mode, variant), rows in stats_by_key.items():
            if not rows:
                continue
            df = pd.DataFrame(rows)
            ann = ann_store.get((oc_mode, variant), {})
            figs = [
                ("band_mean_slope", "Band-mean wind regression\ncoefficient (m/s per 1σ)",
                 "Isotherm-Band Wind Regression Coefficient, Early vs. Late", "band_mean_slope", 0.0, "band"),
                ("pct_modulation", "Band-mean wind response as\n% of background wind speed",
                 "Isotherm-Band Wind Modulation (% of Background Wind), Early vs. Late", "percent_modulation", 0.0, "pct"),
            ]
            if "area_integrated_wind_response" in df.columns:
                figs.append(("area_integrated_wind_response",
                             "Area-integrated wind response\n((m/s) x 10$^6$ km$^2$ per 1σ)",
                             "Area-Integrated Wind Response over the Isotherm Outcrop, Early vs. Late",
                             "area_integrated", 0.0, "area"))
            if "band_mean_abs_slope" in df.columns:
                figs.append(("band_mean_abs_slope", "Band-mean |wind regression coeff.|\n(m/s per 1σ)",
                             "Magnitude of the Wind-Tendency Signal over the Outcrop, Early vs. Late",
                             "band_abs_slope", 0.0, "mag"))
            if "band_local_sig_fraction_sur_pct" in df.columns:
                figs.append(("band_local_sig_fraction_sur_pct",
                             "Outcrop-band cells locally significant\n(surrogate-calibrated, %)",
                             "Fraction of the Isotherm Outcrop Band That Is Locally Significant, Early vs. Late",
                             "local_sig_frac", 100.0 * m.ALPHA, "sig"))
            if PLOT_SPECIFICITY_DIAGNOSTICS:
                figs.append(("concentration_ratio", "Concentration ratio\n(in-band |slope| ÷ out-of-band |slope|)",
                             "Concentration of the Wind Signal at the Outcrop, Early vs. Late", "concentration_ratio",
                             1.0, "conc"))
                if "band_minus_out_slope" in df.columns:
                    figs.append(("band_minus_out_slope", "In-band minus out-of-band\nmean coeff. (m/s per 1σ)",
                                 "Outcrop-Specific Wind Response (In-Band Minus Out-of-Band), Early vs. Late",
                                 "band_contrast", 0.0, "contrast"))
            for col, ylabel, title, suffix, ref, kind in figs:
                print(f"  wrote {plot_early_late_bars(df, region_code, variant, col, ylabel, title, suffix, OUTPUT_DIR, ref, oc_mode, annotations=ann.get(kind))}")
            if (oc_mode, variant) in change_store:
                chg_all = pd.concat(change_store[(oc_mode, variant)])
                print(f"  wrote {plot_change_bars(chg_all, region_code, variant, OUTPUT_DIR, oc_mode, annotations=ann.get('change'))}")
                if "area_integrated_wind_response_change" in chg_all.columns:
                    print(f"  wrote {plot_change_bars(chg_all, region_code, variant, OUTPUT_DIR, oc_mode, annotations=ann.get('area_change'), value_col='area_integrated_wind_response_change', ylabel='Late minus early area-integrated\nresponse ((m/s) x 10$^6$ km$^2$ per 1σ)', title='Change in the Area-Integrated Outcrop Wind Response, Late minus Early', suffix='area_int_change')}")
        stats_by_key = {}
        ann_store, change_store = {}, {}

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    for name, rows in (("era5_wind_mod_band_stats.csv", band_rows), ("era5_wind_mod_edge_lat.csv", edge_rows),
                       ("era5_wind_mod_edge_shift.csv", shift_rows)):
        path = OUTPUT_DIR / m.abbreviate_filename(name)
        pd.DataFrame(rows).to_csv(path, index=False)
        print(f"Wrote {path}")
    for name, rows in (("era5_wind_mod_global_effect_tests.csv", global_rows),):
        if rows:
            path = OUTPUT_DIR / m.abbreviate_filename(name)
            pd.DataFrame(rows).to_csv(path, index=False)
            print(f"Wrote {path}")
    if change_rows:
        path = OUTPUT_DIR / m.abbreviate_filename("era5_wind_mod_band_change.csv")
        pd.concat(change_rows).to_csv(path, index=False)
        print(f"Wrote {path}")
    if series_rows:
        path = OUTPUT_DIR / m.abbreviate_filename("era5_wind_mod_edge_lat_series.csv")
        pd.concat(series_rows).to_csv(path, index=False)
        print(f"Wrote {path}")


if __name__ == "__main__":
    main()
