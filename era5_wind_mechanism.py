"""
era5_wind_mechanism.py

Companion diagnostic to ersst_wwv_regression_detrended_projection.py (see
that script's own module docstring for the four-step SST-pattern
methodology; only what's new is documented in full here). Kept as a
separate script rather than folded into the (already ~3600-line) main one,
the same way the detrended-projection variant itself split off from the
original ersst_wwv_regression.py once it diverged enough -- this imports
the shared numeric/plotting machinery from that module instead of
duplicating it.

WHAT THIS CHECKS
------------------
The main script diagnoses a global SST pattern associated with each WWV
region/threshold's tendency, then shows it explains real WWV variance. That
establishes a statistical relationship but says nothing about the physical
mechanism. Physically, warm water volume above a threshold changes where
the ISOTHERM ITSELF (the water at that threshold temperature) is in direct
contact with the atmosphere -- surface heat and momentum fluxes there can
entrain/detrain water across the threshold, changing the volume above it.
Higher-than-normal near-surface wind speed over that outcropping water
increases turbulent mixing and entrainment of cooler subsurface water into
the mixed layer, which should draw down the volume above the threshold;
lower-than-normal wind speed there should do the opposite. This script asks
a narrow, deliberately modest question -- NOT a full surface heat budget --
whether that specific wind-speed signature is present where you'd expect it
if that mechanism were operating: is the near-surface wind speed anomaly,
in the latitude band each WWV region actually integrates over and right
where that region's climatological SST sits near each threshold, of the
sign consistent with wind-driven entrainment being (part of) the mechanism?

METHOD
--------
  1. Load ERA5 monthly-mean 10m wind components (u10, v10) and regrid them
     onto the same ERSST lat/lon grid the main script's SST patterns are
     already diagnosed on (regrid_bilinear_to_ersst_grid()), so wind and
     SST cells line up exactly, cell for cell.

  2. Compute wind SPEED (sqrt(u^2 + v^2)) at every grid cell/month FIRST,
     then remove its own seasonal cycle + linear + quadratic trend over the
     SAME 1930-2020-style reference period convention as the main script's
     SST anomaly (fit_seasonal_trend(), reused directly) -- an anomaly of
     speed, not speed built from anomalies of the separate components.

  3. For each WWV region/threshold, build EXACTLY the same predictor the
     main script's step 1 uses (detrended, standardized WWV tendency;
     positive = warm water volume above that threshold is actively
     BUILDING UP), then run the wind speed anomaly field through the same
     regression_map_by_month() the SST field goes through -- one wind
     regression map per calendar month, in-sample (no LOYO cross-
     validation; this is a first-pass mechanism check, not a skill claim,
     per the scope requested).

  4. Define an ISOTHERM-PROXIMITY BAND per calendar month/threshold: grid
     cells (a) within that WWV region's own latitude band (the water whose
     volume is actually being tracked -- see _parse_region_lat_bounds())
     and (b) whose CLIMATOLOGICAL SST that month is within
     ISOTHERM_BAND_HALF_WIDTH_C of the threshold (compute_sst_climatology_
     by_month()). This is deliberately NOT restricted to the tropics only
     even though high thresholds naturally end up there -- the band is
     found by searching for the isotherm's actual location, wherever that
     turns out to be, which is exactly why higher thresholds' bands should
     end up concentrated near the equator on their own.

  5. Area-weight-average (cos(latitude), to avoid overweighting high-
     latitude grid cells) the wind-speed-anomaly regression coefficient
     over that band (band_average()). Because the predictor is signed so
     that positive = volume building up, the wind-driven-entrainment
     mechanism predicts a NEGATIVE band-averaged coefficient (above-normal
     mixing draws volume DOWN, so volume-building months should show
     BELOW-normal wind in the band) -- that's the one-line, checkable
     consistency criterion this script reports per region/threshold/month.

  6. Two further diagnostics quantify whether that band-averaged slope is
     actually a big enough, and spatially specific enough, effect to be a
     plausible large contributor to the WWV tendency -- not just a
     correctly-signed but physically tiny/generic statistical pattern:

       - PERCENT MODULATION: the band-averaged slope (band_mean_slope,
         already in m/s per 1sigma of the standardized tendency) divided
         by the background ("climatological monthly mean") wind speed in
         that same band, compute_wind_speed_climatology_by_month()'s
         reference-period mean of the FITTED (not anomaly) wind speed
         field, band-averaged the same way. This turns an absolute m/s
         number into "the tendency-associated wind change is on the
         order of X% of the actual wind speed where the threshold
         isotherm sits" -- directly answering whether the implied wind
         response is large relative to the real wind field, not just
         correctly signed.

       - CONCENTRATION RATIO: mean(|regression slope|) inside the
         isotherm band divided by mean(|regression slope|) in the REST
         of that region's own latitude band (region_mask() minus the
         isotherm band) -- i.e. does the wind-tendency relationship
         specifically concentrate where the exposed threshold water
         actually is, or is a similarly-sized regression signal present
         everywhere else in the region too (which would suggest the
         in-band average isn't picking up anything geographically
         specific to the proposed local air-sea mechanism)? A ratio well
         above 1 is the quantitative version of "yes, concentrated at the
         outcrop."

     Both are computed per region/threshold/month alongside band_mean_slope
     in main()'s summary table, and each gets its own small-multiple bar
     chart (plot_percent_modulation_summary(), plot_concentration_ratio_
     summary()) using the same per-threshold panel layout as
     plot_band_consistency_summary().

WHERE THE ISOTHERM OUTCROP IS LOCATED (OUTCROP_MODE)
-----------------------------------------------------
"climatology_plus_pattern" (default; the SST analogue of the wind regression
itself): the isotherm band is located in the SST FIELD ASSOCIATED WITH THE
SAME CONDITION as the wind map -- the reference-period climatological SST of
that calendar month PLUS OUTCROP_PATTERN_SIGMA x the static SST regression
pattern for that month (m.regression_map_by_month() of the SST anomaly onto the
SAME standardized, detrended WWV tendency, same month windows), i.e. where the
threshold isotherm sits when the WWV tendency is +1 sigma (volume building;
use -1 for draining). The wind slope and the outcrop it is averaged over then
describe one and the same state. "climatology" is the original definition
(climatological SST alone, no SST anomaly); figure/CSV names for the new
definition carry an "ocp" tag so the two sets do not overwrite each other.

GLOBAL-EFFECT TEST (RUN_GLOBAL_EFFECT_TEST)
--------------------------------------------
The local hatching on the wind maps asks whether each grid cell's own coefficient is
significant. That is the wrong question for the mechanism: the AGGREGATE wind effect on
WWV does not require any one cell to be significant, and a coherent weak-wind response
spread over many cells can be real when none reaches local significance. The test here
works on the outcrop-averaged statistics instead.

PRIMARY (is the wind signal over the outcrop consistent and large enough to matter?):
  - the signed band-mean coefficient per month, the ANNUAL MEAN of it, and the number
    of months with a negative (entrainment-consistent) coefficient; the same coefficient
    as a percent of the background wind;
  - the AREA-INTEGRATED response: coefficient x cell area summed over the band, in
    (m/s) x 10^6 km^2 per 1 sigma -- the band mean scaled by how much outcrop there is,
    i.e. the amount of exposed water the wind response acts on (to first order the
    scale of an evaporation anomaly at a fixed air-sea humidity deficit). Per month it
    has the same p-value as the band mean (fixed band area); the annual mean differs
    because months with more outcrop weigh more.
SECONDARY (is the outcrop SPECIAL? -- outcrop specificity, not efficacy; a signal spread
over a broad region would act on the outcrop just as well, so a null result here does not
count against the mechanism). Always computed, kept in the CSVs, figures only with
PLOT_SPECIFICITY_DIAGNOSTICS = True:
  - the IN-BAND MINUS OUT-OF-BAND contrast of the signed coefficient;
  - the CONCENTRATION RATIO against a surrogate-calibrated chance level (a ratio of
    absolute values exceeds 1 by chance whenever the band is a more variable place than
    the rest of the region, e.g. in a storm track).

The null is made from N_SURROGATES Fourier surrogates of the standardized WWV tendency
(m._phase_randomize_1d: identical power spectrum, random phases), each regressed on the
wind exactly like the real predictor, with the outcrop band HELD FIXED. One surrogate set
serves all months and all statistics, so the overlapping 3-month windows are handled
correctly in the annual aggregates. p-values use (1 + #exceedances)/(1 + N): one-sided
in the entrainment direction (negative coefficient/contrast, concentration above
chance) and two-sided on the absolute value. Gray bars on the bar charts show the
surrogate 95% range of each month's statistic; the panel text gives the aggregate
results; e5_wd_glb_effect_tests*.csv has one row per region/threshold and the per-month
CSV carries the envelopes and p-values. The outcrop band comes from the SST pattern,
not from the wind, so conditioning on it is only mildly circular; re-deriving the band
for each surrogate is the stricter alternative and is not done here.

WHAT THIS IS NOT
------------------
Not a full surface heat budget (no sensible/latent heat flux, no
shortwave/longwave radiation, no mixed-layer depth) -- those remain a
follow-on once/if this first, cheaper wind-only check finds something worth
pursuing further. Not a cross-validated skill claim (no LOYO here) -- it's a physical-consistency
check on the sign and spatial coherence of an already-diagnosed statistical pattern.
The hatching on the maps is the LOCAL significance of each cell (same ALPHA
convention) and is secondary; the assessment of the pattern's global effect is the
surrogate test above.

ERA5 FILE FORMAT NOTES (the ones actually worth documenting up front)
--------------------------------------------------------------------------
ERA5's standard single-level monthly-means product calls near-surface wind
"10m wind" (variables u10/v10), not "2m" -- 2m is used for temperature/
dewpoint, not wind, in Copernicus's naming. load_era5_wind() checks for
u10/v10 first and reports the ACTUAL variable names found (mirroring the
main script's load_ersst()) if that guess is wrong for your download,
rather than silently misreading the wrong variable. Two other format
issues an "original format" CDS download commonly has: (a) an `expver`
dimension when a request spans both final ERA5 and preliminary ERA5T
months, needing the two experiment versions combined into one continuous
series (_combine_expver()); (b) a much finer native grid (commonly 0.25°)
than ERSST's 2°, needing regridding (regrid_bilinear_to_ersst_grid(), a
small dependency-free bilinear regridder, periodic in longitude) before
cell-by-cell comparison with the SST patterns means anything.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import ersst_wwv_regression_detrended_projection as m

# --------------------------------------------------------------------------
# CONFIG
# --------------------------------------------------------------------------

# Point this at your local copy -- the file the user downloaded in "the
# original format the Copernicus data server provides" (monthly-mean 10m
# u/v wind, since 1960).
ERA5_WIND_PATH = Path("/roundylab_rit/roundy/era5/surfaceuvmonthly.nc")

# Half-width (degC) of the isotherm-proximity band: grid cells where that
# month's climatological SST is within this many degrees of the threshold
# are included. Wider catches more area (bigger, smoother band average) at
# the cost of including water that's less representative of the threshold
# itself; narrower is more literally "right at the isotherm" but noisier
# and more sensitive to exactly where the climatology puts the outcrop.
ISOTHERM_BAND_HALF_WIDTH_C = 1.0

# How the isotherm outcrop is located (see the docstring section above):
#   "climatology_plus_pattern" -- climatological SST of the month + OUTCROP_PATTERN_SIGMA x
#                                 the static SST regression pattern for that month (same
#                                 predictor, same month window as the wind regression);
#   "climatology"              -- climatological SST alone (the original definition).
OUTCROP_MODE = "climatology_plus_pattern"
# Predictor amplitude, in standard deviations of the standardized WWV tendency, at which the
# SST pattern is added: +1 = volume building up, -1 = volume draining.
OUTCROP_PATTERN_SIGMA = 1.0


# GLOBAL-EFFECT (SURROGATE) TEST -- see the module docstring section of that name.
# The local hatching on the wind maps asks whether each grid cell's own coefficient is
# significant; the aggregate effect of the wind pattern on WWV does not require any single
# cell to be. This test instead asks whether the OUTCROP-AVERAGED statistics (band-mean
# coefficient, annual mean, in-band minus out-of-band contrast, concentration ratio) are
# distinguishable from what a WWV-tendency series with the SAME POWER SPECTRUM but random
# phases would give, with the outcrop band held fixed.
RUN_GLOBAL_EFFECT_TEST = True
N_SURROGATES = 2000          # Fourier surrogates of the standardized WWV tendency predictor
SURROGATE_SEED = 20260507    # reproducible; change to check that p-values are stable
SURROGATE_CHUNK = 250        # surrogates processed per matrix product (memory control)
NULL_CI_PERCENT = 95.0       # width of the gray surrogate envelope drawn behind the bars
# The concentration ratio and the in-band minus out-of-band contrast compare the outcrop with the
# REST of the region. They measure whether the outcrop is special, not whether the wind signal over
# it is large enough to matter (a broad-region signal would act on the outcrop just as well), so
# they are secondary: always computed and kept as CSV columns, but their figures are drawn only if
# this is True.
PLOT_SPECIFICITY_DIAGNOSTICS = False
AREA_UNIT_M2 = 1.0e12        # the area-integrated response is reported per 10^6 km^2 (= 1e12 m^2)
EARTH_RADIUS_M = 6.371e6


def _oc_file_tag() -> str:
    """Filename tag distinguishing the pattern-based outcrop from the original one."""
    return "_ocp" if OUTCROP_MODE == "climatology_plus_pattern" else ""


def _outcrop_desc(short: bool = False) -> str:
    """Words describing the SST field the isotherm band is cut from, for titles."""
    if OUTCROP_MODE == "climatology_plus_pattern":
        return (f"climatological SST {OUTCROP_PATTERN_SIGMA:+g}σ SST pattern" if short else
                f"climatological SST plus {OUTCROP_PATTERN_SIGMA:+g}σ x the SST regression pattern for that month")
    return "climatological SST"

# Same output location as the main script's figures/CSVs -- these are
# companion figures for the same paper section, distinguished by their
# "era5_wind_" filename prefix rather than a separate directory.
OUTPUT_DIR = m.OUTPUT_DIR

# Colors for the consistency summary figure: same categorical palette slots
# the main script already uses elsewhere (INDEX_LINE_COLORS), not new ones.
WIND_CONSISTENT_COLOR = m.INDEX_LINE_COLORS[0]     # blue -- negative band-avg slope, matches the mechanism
WIND_INCONSISTENT_COLOR = m.INDEX_LINE_COLORS[1]   # orange -- positive band-avg slope, contradicts it


# --------------------------------------------------------------------------
# Loading and regridding ERA5 wind
# --------------------------------------------------------------------------


def _resolve_wind_var_names(ds) -> tuple[str, str]:
    """Find the eastward/northward near-surface wind component variable
    names in an opened ERA5 dataset. Tries the standard CDS short names
    first (u10/v10 -- ERA5's near-surface wind is a 10m product; 2m is
    temperature/dewpoint, not wind, in Copernicus's own naming), then a
    couple of plausible alternates, then gives up with a clear diagnostic
    listing what IS in the file rather than silently grabbing the wrong
    variable -- same defensive pattern as the main script's load_ersst().
    """
    candidates = [("u10", "v10"), ("u2", "v2"), ("eastward_wind", "northward_wind")]
    for u_name, v_name in candidates:
        if u_name in ds.data_vars and v_name in ds.data_vars:
            return u_name, v_name

    by_standard_name = {}
    for var in ds.data_vars:
        std_name = ds[var].attrs.get("standard_name", "")
        by_standard_name[std_name] = var
    if "eastward_wind" in by_standard_name and "northward_wind" in by_standard_name:
        return by_standard_name["eastward_wind"], by_standard_name["northward_wind"]

    sys.exit(
        f"Couldn't find u/v wind component variables in {ERA5_WIND_PATH} -- "
        f"tried {candidates} and each variable's 'standard_name' attribute. "
        f"Variables actually present: {list(ds.data_vars)}. If your download "
        "uses different names, add them to the `candidates` list at the top "
        "of _resolve_wind_var_names()."
    )


def _combine_expver(da):
    """CDS downloads spanning both final ERA5 and preliminary ERA5T months
    come back with an extra 'expver' dimension (expver=1 for final ERA5,
    expver=5 for ERA5T), with each timestep populated in only ONE of the
    two and NaN in the other -- xarray's own combine_first merges them back
    into one continuous series (preferring the final, more-QC'd ERA5 value
    wherever both happen to be populated). A no-op if 'expver' isn't a
    dimension of `da` (a request confined to fully-final months won't have
    one at all).
    """
    if "expver" not in da.dims:
        return da
    expver_vals = list(da["expver"].values)
    preferred = 1 if 1 in expver_vals else expver_vals[0]
    others = [v for v in expver_vals if v != preferred]
    combined = da.sel(expver=preferred)
    for other in others:
        combined = combined.combine_first(da.sel(expver=other))
    return combined.drop_vars("expver", errors="ignore")


def load_era5_wind(path: Path) -> tuple[np.ndarray, np.ndarray, pd.DatetimeIndex, np.ndarray, np.ndarray]:
    """Return (lon[nx], lat[ny], time[nt], u[nt,ny,nx], v[nt,ny,nx]) with
    lat sorted ascending and lon wrapped to [0, 360) (matching ERSST's own
    convention -- see load_ersst()), units m/s. Handles an `expver`
    dimension if present (_combine_expver()) and squeezes any other
    singleton dimension (e.g. a length-1 pressure/height level some CDS
    requests attach even to a single-level product).
    """
    import xarray as xr

    ds = xr.open_dataset(path)

    # Newer CDS downloads (the current "ERA5 data store" / cdsapi combo)
    # name the actual per-timestep datetime coordinate 'valid_time' rather
    # than 'time' -- 'time' is sometimes absent entirely, or repurposed as
    # a single forecast-reference time. Resolve whichever is actually
    # present rather than assuming, same defensive approach as lat/lon and
    # the wind variable names below.
    if "time" in ds.coords:
        time_name = "time"
    elif "valid_time" in ds.coords:
        time_name = "valid_time"
    else:
        ds.close()
        sys.exit(
            f"Couldn't find a time coordinate in {path} -- tried 'time' and "
            f"'valid_time'. Coordinates actually present: {list(ds.coords)}. "
            "Add your file's actual time coordinate name to load_era5_wind()."
        )

    for dim in list(ds.dims):
        if dim not in (time_name, "lat", "latitude", "lon", "longitude", "expver") and ds.sizes[dim] == 1:
            ds = ds.squeeze(dim, drop=True)

    lat_name = "lat" if "lat" in ds.coords else "latitude"
    lon_name = "lon" if "lon" in ds.coords else "longitude"
    u_name, v_name = _resolve_wind_var_names(ds)

    u_da = _combine_expver(ds[u_name])
    v_da = _combine_expver(ds[v_name])

    # Belt-and-suspenders: `time_name` was resolved from ds.coords above,
    # which is right whenever it's also the actual dimension backing the
    # wind variables (true for every CDS layout seen so far, including the
    # 'valid_time'-only one) -- but if some other file ever has the time
    # coordinate and the time DIMENSION under different names, fail here
    # with the actual dims rather than a cryptic KeyError out of transpose().
    if time_name not in u_da.dims:
        sys.exit(
            f"{u_name}'s own dimensions are {list(u_da.dims)}, which don't include "
            f"the resolved time coordinate {time_name!r}. This file's time "
            "dimension and time coordinate apparently have different names -- "
            "adjust load_era5_wind() to resolve them separately."
        )

    ds = ds.sortby(lat_name)
    u_da = u_da.sortby(lat_name)
    v_da = v_da.sortby(lat_name)

    lon = ds[lon_name].values.astype(float) % 360.0
    lat = ds[lat_name].values.astype(float)
    time = pd.DatetimeIndex(ds[time_name].values)
    u = u_da.transpose(time_name, lat_name, lon_name).values.astype(float)
    v = v_da.transpose(time_name, lat_name, lon_name).values.astype(float)
    ds.close()

    lon_order = np.argsort(lon)
    lon = lon[lon_order]
    u = u[:, :, lon_order]
    v = v[:, :, lon_order]

    return lon, lat, time, u, v


def _pad_periodic_lon(lon: np.ndarray, data: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Wrap one extra column onto each end of a global, periodic-in-
    longitude grid (`data` shaped [..., ny, nx], lon varying along the
    last axis) so interpolation right at the lon=0/360 seam has real
    neighbors on both sides instead of running off the edge of the array.
    """
    lon_padded = np.concatenate([[lon[-1] - 360.0], lon, [lon[0] + 360.0]])
    data_padded = np.concatenate([data[..., -1:], data, data[..., :1]], axis=-1)
    return lon_padded, data_padded


def regrid_bilinear_to_ersst_grid(
    lon_src: np.ndarray, lat_src: np.ndarray, data_src: np.ndarray,
    lon_tgt: np.ndarray, lat_tgt: np.ndarray,
) -> np.ndarray:
    """Bilinearly regrid `data_src` (n_time, ny_src, nx_src) from its own
    (lat_src, lon_src) grid onto the target (lat_tgt, lon_tgt) grid --
    written as a small, dependency-free (plain numpy) regridder rather than
    pulling in a regridding library, since this is a one-shot monthly-mean
    field and doesn't need anything more sophisticated than bilinear
    interpolation. Periodic in longitude (see _pad_periodic_lon()) so the
    0/360 seam interpolates correctly; latitude is clipped to the source
    range (no polar extrapolation) since ERA5 is normally global anyway.
    Fully vectorized across time: the same fractional source-grid indices
    apply to every timestep, so only the actual value gather/blend runs
    per-timestep (via numpy fancy indexing, not a Python loop).

    Returns (n_time, ny_tgt, nx_tgt). NaN in `data_src` propagates through
    (a target cell blending any NaN corner comes out NaN).
    """
    lon_src_p, data_src_p = _pad_periodic_lon(lon_src, data_src)

    lon_tgt_wrapped = lon_tgt % 360.0
    lat_tgt_clipped = np.clip(lat_tgt, lat_src.min(), lat_src.max())

    lon_idx_f = np.interp(lon_tgt_wrapped, lon_src_p, np.arange(len(lon_src_p)))
    lat_idx_f = np.interp(lat_tgt_clipped, lat_src, np.arange(len(lat_src)))

    lat_grid_f, lon_grid_f = np.meshgrid(lat_idx_f, lon_idx_f, indexing="ij")  # (ny_tgt, nx_tgt)

    i0 = np.clip(np.floor(lat_grid_f).astype(int), 0, len(lat_src) - 2)
    j0 = np.clip(np.floor(lon_grid_f).astype(int), 0, len(lon_src_p) - 2)
    i1, j1 = i0 + 1, j0 + 1
    wi = lat_grid_f - i0
    wj = lon_grid_f - j0

    v00 = data_src_p[:, i0, j0]
    v01 = data_src_p[:, i0, j1]
    v10 = data_src_p[:, i1, j0]
    v11 = data_src_p[:, i1, j1]

    top = v00 * (1 - wj) + v01 * wj
    bottom = v10 * (1 - wj) + v11 * wj
    return top * (1 - wi) + bottom * wi


# --------------------------------------------------------------------------
# Wind speed anomaly / SST climatology / isotherm band
# --------------------------------------------------------------------------


def compute_wind_speed_anomaly_2d(
    wind_time: pd.DatetimeIndex, u_2d: np.ndarray, v_2d: np.ndarray,
    ref_start: str = m.REFERENCE_START, ref_end: str = m.REFERENCE_END,
) -> np.ndarray:
    """Wind SPEED first (sqrt(u^2 + v^2) at every time/grid cell), THEN its
    own seasonal cycle + linear + quadratic trend removed over
    [ref_start, ref_end] and evaluated across the full record -- reusing
    fit_seasonal_trend() unchanged, exactly the function that builds the
    main script's sst_anom_2d, just handed wind speed instead of SST. NOT
    built from anomalies of u and v taken separately (their vector-mean
    anomaly is a different, and less directly relevant, quantity than the
    anomaly of the scalar speed itself). `u_2d`/`v_2d` are (n_time,
    n_grid), matching sst_2d's flattening convention elsewhere.
    """
    speed_2d = np.sqrt(u_2d**2 + v_2d**2)
    _, speed_anom_2d = m.fit_seasonal_trend(wind_time, speed_2d, ref_start, ref_end)
    return speed_anom_2d


def compute_sst_climatology_by_month(
    sst_time: pd.DatetimeIndex, sst_2d: np.ndarray,
    ref_start: str = m.REFERENCE_START, ref_end: str = m.REFERENCE_END,
) -> dict[int, np.ndarray]:
    """Plain climatological SST (n_grid,) for each calendar month 1-12: the
    mean of the RAW (not anomaly, not detrended) SST over [ref_start,
    ref_end] for that month -- used only to find roughly where each
    threshold's isotherm sits, so this deliberately stays simple (no trend
    fit) rather than reusing fit_seasonal_trend()'s more elaborate design;
    a plain reference-period monthly mean is the standard, and here
    sufficient, definition of "climatology."
    """
    in_ref = np.asarray((sst_time >= pd.Timestamp(ref_start)) & (sst_time <= pd.Timestamp(ref_end)))
    months = sst_time.month.to_numpy()
    clim_by_month: dict[int, np.ndarray] = {}
    for month in range(1, 13):
        rows = in_ref & (months == month)
        if not np.any(rows):
            continue
        with np.errstate(invalid="ignore"):
            clim_by_month[month] = np.nanmean(sst_2d[rows, :], axis=0)
    return clim_by_month


def compute_wind_speed_climatology_by_month(
    wind_time: pd.DatetimeIndex, speed_fitted_2d: np.ndarray,
    ref_start: str = m.REFERENCE_START, ref_end: str = m.REFERENCE_END,
) -> dict[int, np.ndarray]:
    """Background ("monthly mean") wind speed for each calendar month
    1-12: the reference-period mean of the FITTED seasonal+trend wind
    speed field (`speed_fitted_2d` -- the fitted_full return of
    fit_seasonal_trend() applied to wind speed in main(), NOT the raw
    wind speed and NOT the anomaly). Using the fitted field rather than
    raw speed means a single unusually windy/calm year within the
    reference period doesn't leak into what's meant to be a smooth
    background level. Mirrors compute_sst_climatology_by_month()'s
    reference-period-mean convention exactly, applied to wind speed's own
    fitted background instead of raw SST. This is the W_bg used as the
    denominator of the percent-modulation diagnostic in main(): how large
    is the isotherm-band-averaged wind-speed-anomaly regression
    coefficient relative to the actual background wind speed there.
    """
    in_ref = np.asarray((wind_time >= pd.Timestamp(ref_start)) & (wind_time <= pd.Timestamp(ref_end)))
    months = wind_time.month.to_numpy()
    clim_by_month: dict[int, np.ndarray] = {}
    for month in range(1, 13):
        rows = in_ref & (months == month)
        if not np.any(rows):
            continue
        with np.errstate(invalid="ignore"):
            clim_by_month[month] = np.nanmean(speed_fitted_2d[rows, :], axis=0)
    return clim_by_month


def _parse_region_lat_bounds(region_code: str) -> tuple[float, float]:
    """Parse a WWV region code like "30N-60N", "60S-60N", or "20S-20N"
    (see _parse_wwv_diff_column()) into (lat_min, lat_max) in signed
    degrees (positive = N). This is the latitude band the WWV integral
    itself was computed over -- i.e. where the water whose volume is being
    tracked actually is -- so it's also the right band to restrict the
    isotherm-proximity search to: a remote isotherm outcrop somewhere else
    on the globe isn't in direct contact with THIS region's own water and
    can't mix it across the threshold, however statistically related its
    SST pattern might be via teleconnection (that remote-pattern route is
    exactly what the main script's SST regression maps already capture;
    this wind check is specifically about the LOCAL air-sea mechanism).
    """
    tokens = re.findall(r"(\d+(?:\.\d+)?)([NS])", region_code.upper())
    if len(tokens) != 2:
        sys.exit(
            f"Couldn't parse a latitude band out of region code {region_code!r} "
            "(expected something like '30N-60N' or '60S-60N'). Add a case to "
            "_parse_region_lat_bounds() if your WWV regions use a different "
            "naming convention."
        )
    lats = [float(val) * (1 if hemi == "N" else -1) for val, hemi in tokens]
    return min(lats), max(lats)


def region_mask(lat_flat: np.ndarray, lat_min: float, lat_max: float) -> np.ndarray:
    """Boolean (n_grid,) mask: True where `lat_flat` falls within
    [lat_min, lat_max] -- the WWV region's own latitude band, with NO
    isotherm/SST restriction. isotherm_band_mask() ANDs this same
    condition together with the SST-proximity test to get the isotherm
    band itself; exposed separately here so the complementary "in the
    region but NOT near the isotherm" cells can also be selected -- see
    band_average() calls in main() for the in-band-vs-out-of-band
    concentration-ratio diagnostic (module docstring, part 6).
    """
    return (lat_flat >= lat_min) & (lat_flat <= lat_max)


def isotherm_band_mask(
    sst_clim_month: np.ndarray, threshold: float, half_width: float,
    lat_flat: np.ndarray, lat_min: float, lat_max: float,
) -> np.ndarray:
    """Boolean (n_grid,) mask: grid cells within `half_width` degC of
    `threshold` in that month's climatological SST (`sst_clim_month`, NaN
    over land -- comparisons against NaN are False, so land is excluded
    automatically) AND within [lat_min, lat_max] -- see
    _parse_region_lat_bounds() for why the latitude restriction matters.
    """
    with np.errstate(invalid="ignore"):
        near_isotherm = np.abs(sst_clim_month - threshold) <= half_width
    return near_isotherm & region_mask(lat_flat, lat_min, lat_max)


def _safe_ratio(numer: float, denom: float) -> float:
    """`numer / denom`, returning NaN instead of raising/producing inf for
    any of the usual degenerate cases (either input NaN, or a zero/NaN
    denominator) -- shared by the percent-modulation and concentration-
    ratio diagnostics below, both of which divide by a quantity (a
    background wind speed, an out-of-band mean magnitude) that can
    legitimately come back as 0 or NaN for a sparse or empty mask.
    """
    if numer is None or denom is None:
        return float("nan")
    if np.isnan(numer) or np.isnan(denom) or denom == 0:
        return float("nan")
    return float(numer / denom)


def band_average(values_flat: np.ndarray, mask: np.ndarray, lat_flat: np.ndarray) -> tuple[float, int]:
    """Area-weighted (cos(latitude), so equal-angle grid cells at high
    latitude don't get overweighted relative to their actual ocean area)
    mean of `values_flat` over `mask`, ignoring any remaining NaN cells
    within the mask. Returns (mean, n_cells_used); mean is NaN if no valid
    cells fall in the mask (e.g. a threshold whose isotherm doesn't appear
    anywhere in that region that month).
    """
    in_band = mask & ~np.isnan(values_flat)
    n_cells = int(np.sum(in_band))
    if n_cells == 0:
        return float("nan"), 0
    weights = np.cos(np.deg2rad(lat_flat[in_band]))
    return float(np.average(values_flat[in_band], weights=weights)), n_cells


# --------------------------------------------------------------------------
# Global-effect test: spectrum-preserving surrogates of the WWV tendency
# --------------------------------------------------------------------------


def cell_area_flat(lat: np.ndarray, lon: np.ndarray) -> np.ndarray:
    """Spherical area (m^2) of every cell of the regular lat/lon grid, flattened lat-major like the
    (n_time, n_lat*n_lon) fields: R^2 * dlon * (sin(lat_north_edge) - sin(lat_south_edge)), with the
    edges halfway between neighbouring centers and clipped at the poles."""
    lat = np.asarray(lat, dtype=float)
    lon = np.asarray(lon, dtype=float)
    order = np.argsort(lat)
    ls = lat[order]
    mid = 0.5 * (ls[1:] + ls[:-1])
    edges = np.concatenate([[max(-90.0, ls[0] - (mid[0] - ls[0]))], mid, [min(90.0, ls[-1] + (ls[-1] - mid[-1]))]])
    band = np.empty(len(lat))
    band[order] = np.sin(np.deg2rad(edges[1:])) - np.sin(np.deg2rad(edges[:-1]))
    dlon = np.deg2rad(np.abs(np.median(np.diff(np.sort(lon)))))
    return np.repeat(EARTH_RADIUS_M ** 2 * dlon * band, len(lon))


def _band_out_stats(slopes: np.ndarray, band_sel: np.ndarray, w: np.ndarray,
                    area: np.ndarray | None = None, sig: np.ndarray | None = None) -> dict[str, np.ndarray]:
    """Outcrop statistics for a stack of slope maps.

    `slopes` is (n_maps, n_cells) over the region's complete-record cells (no NaN);
    `band_sel` marks the outcrop cells among them and `w` is the cos(latitude) weight.
    The out-of-band cells are all other cells of the region. Returns, per map:
      band       cos-lat-weighted mean slope inside the band (signed);
      out        same outside the band;
      contrast   band - out (signed; negative = band more entrainment-like than the rest);
      conc       mean|slope| in band / mean|slope| outside (sign-agnostic);
      absband    cos-lat-weighted mean |slope| inside the band: the MAGNITUDE of the wind-tendency
                 covariability at the outcrop, with no requirement that the sign be coherent;
      sigfrac    (only if `sig`, a boolean (n_maps, n_cells) array of cells locally significant
                 at m.ALPHA, is given) cos-lat-weighted fraction of band cells that are locally
                 significant -- the quantity the map hatching displays -- and sigfrac_neg, the
                 fraction that are significant AND negative (entrainment-sign);
      integral   (only if `area` -- the cells' areas in m^2 -- is given) AREA-INTEGRATED response:
                 sum over band cells of slope x cell area, in (m/s) m^2 per 1 sigma. Unlike the band
                 mean it grows with the size of the exposed outcrop, so it is the quantity that scales
                 with the total air-sea exchange (e.g. total evaporation anomaly at fixed humidity
                 deficit) over the outcrop.
    The same function is applied to the observed map and to every surrogate map, so any
    systematic feature of the statistic (e.g. a chance level of the ratio above 1) is
    shared by the observation and the null.
    """
    wb = w * band_sel
    wo = w * ~band_sel
    sb, so = wb.sum(), wo.sum()
    if sb <= 0 or so <= 0:
        nan = np.full(slopes.shape[0], np.nan)
        res = {"band": nan, "out": nan, "contrast": nan, "conc": nan, "absband": nan}
        if sig is not None:
            res["sigfrac"] = nan
            res["sigfrac_neg"] = nan
        if area is not None:
            res["integral"] = nan
        return res
    band = slopes @ wb / sb
    out = slopes @ wo / so
    absl = np.abs(slopes)
    with np.errstate(invalid="ignore", divide="ignore"):
        conc = (absl @ wb / sb) / (absl @ wo / so)
    res = {"band": band, "out": out, "contrast": band - out, "conc": conc, "absband": absl @ wb / sb}
    if sig is not None:
        res["sigfrac"] = (sig @ wb) / sb
        res["sigfrac_neg"] = ((sig & (slopes < 0)) @ wb) / sb
    if area is not None:
        res["integral"] = slopes @ (area * band_sel)
    return res


def surrogate_local_significance(slopes: np.ndarray, alpha: float) -> np.ndarray:
    """AUTOCORRELATION-RESPECTING local significance of every cell, from the surrogates themselves.

    `slopes` is (1 + S, n_cells): row 0 the observed slope map (restricted to the cells of
    interest), rows 1.. the slopes from S phase-randomized predictors. For each cell the
    two-sided surrogate p-value of a row is the share of the OTHER surrogate slopes whose
    magnitude is at least as large, (1 + #{|surrogate| >= |value|}) / (1 + n_other); each
    surrogate is ranked against the remaining surrogates (so it is exchangeable with the
    observation under the null) and the observation against all S. Returns a boolean
    (1 + S, n_cells) array, True where p < alpha. Unlike the OLS p-value behind the map
    hatching, this reflects the autocorrelation of the predictor and the wind, and it needs
    no p-value for the fitted slope -- it works for the modulated (polynomial-in-time) slopes.
    By construction about `alpha` of the cells of any single surrogate are significant, with a
    spread set by the spatial coherence of the field: the observed fraction is a FIELD
    significance test against that spread.
    """
    n_sur = slopes.shape[0] - 1
    absx = np.abs(slopes[1:])
    order = np.argsort(absx, axis=0)
    ranks = np.empty(order.shape, dtype=np.int32)
    np.put_along_axis(ranks, order, np.broadcast_to(np.arange(n_sur, dtype=np.int32)[:, None], order.shape), axis=0)
    p = np.empty(slopes.shape)
    p[1:] = (n_sur - ranks) / n_sur
    p[0] = (1.0 + (absx >= np.abs(slopes[0])[None, :]).sum(axis=0)) / (1.0 + n_sur)
    return p < alpha


def sig_fractions(sig: np.ndarray, slopes: np.ndarray, weights: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Weighted fraction of cells that are significant, and significant with a negative slope, per row."""
    sb = weights.sum()
    return (sig @ weights) / sb, ((sig & (slopes < 0)) @ weights) / sb


def make_phase_surrogates(predictor_std: pd.Series, n_surrogates: int, seed: int) -> np.ndarray:
    """(1 + n_surrogates, n_time) array: row 0 is the observed predictor, rows 1.. are
    Fourier surrogates (m._phase_randomize_1d -- exact spectrum, random phases) on the same
    time axis. NaN positions of the predictor stay NaN in every row."""
    x_obs = predictor_std.to_numpy(dtype=float)
    keep = ~np.isnan(x_obs)
    rng = np.random.default_rng(seed)
    X = np.empty((n_surrogates + 1, len(x_obs)))
    X[0] = x_obs
    for k in range(1, n_surrogates + 1):
        sur = np.full(len(x_obs), np.nan)
        sur[keep] = m._phase_randomize_1d(x_obs[keep], rng)
        X[k] = sur
    return X


def surrogate_band_statistics(
    predictor_std: pd.Series,
    field_anom_2d: np.ndarray,
    field_time: pd.DatetimeIndex,
    in_region_flat: np.ndarray,
    band_flat_by_month: dict[int, np.ndarray],
    lat_flat: np.ndarray,
    n_surrogates: int = N_SURROGATES,
    seed: int = SURROGATE_SEED,
    window_radius: int | None = None,
    chunk: int = SURROGATE_CHUNK,
    area_flat: np.ndarray | None = None,
    alpha: float | None = None,
) -> dict:
    """Null distributions of the outcrop statistics from phase-randomized predictors.

    The standardized WWV tendency is replaced by `n_surrogates` Fourier surrogates
    (m._phase_randomize_1d: exact power spectrum, random phases, so autocorrelation and
    variance are preserved but any specific timing relation to the wind is destroyed).
    Each surrogate is regressed on the wind-speed anomaly in each calendar-month window
    exactly as the real predictor is (same windows, same mean removal). The slopes are
    then summarized over the band (held FIXED at `band_flat_by_month`) and the rest of
    the region. ONE surrogate set is shared by all months, so aggregate statistics
    (annual mean, number of negative months) have the correct month-to-month dependence
    -- the overlapping 3-month windows share one predictor and are not independent.

    Cells with any missing value in a month's window are left out of both the observed
    and surrogate statistics. Returns {"months": [...], stat: (n_months, 1 + n_surrogates)
    for stat in band/out/contrast/conc}; column 0 is the OBSERVED value.
    """
    if window_radius is None:
        window_radius = m.MONTH_WINDOW_RADIUS
    pidx = predictor_std.index
    X = make_phase_surrogates(predictor_std, n_surrogates, seed)
    region_idx = np.flatnonzero(in_region_flat)

    months = sorted(band_flat_by_month)
    if alpha is None:
        alpha = m.ALPHA
    names = ("band", "out", "contrast", "conc", "absband", "sigfrac", "sigfrac_neg") + (
        ("integral",) if area_flat is not None else ())
    sur_names = ("sigfrac_sur", "sigfrac_sur_neg")
    out = {"months": [], "band_area": [], **{k: [] for k in names + sur_names}}
    for month in months:
        window = m._month_window(month, window_radius)
        sel = np.isin(pidx.month.to_numpy(), window)
        common = pidx[sel].intersection(field_time)
        if len(common) < 10:
            continue
        ppos = pidx.get_indexer(common)
        tpos = field_time.get_indexer(common)
        Y = field_anom_2d[tpos][:, region_idx]
        ok = ~np.isnan(Y).any(axis=0)
        if ok.sum() == 0:
            continue
        Y = Y[:, ok]
        Y = Y - Y.mean(axis=0, keepdims=True)
        syy = (Y ** 2).sum(axis=0)
        dof = len(common) - 2
        tcrit = stats.t.ppf(1.0 - alpha / 2.0, dof)      # |t| > tcrit  <=>  two-sided p < alpha (the map hatching)
        cells = region_idx[ok]
        band_sel = band_flat_by_month[month][cells]
        if band_sel.sum() == 0:
            continue
        w = np.cos(np.deg2rad(lat_flat[cells]))
        Xm = X[:, ppos]
        Xm = Xm - Xm.mean(axis=1, keepdims=True)
        sxx = (Xm ** 2).sum(axis=1)
        area_sel = None if area_flat is None else area_flat[cells]
        stats_m = {k: np.empty(n_surrogates + 1) for k in names + sur_names}
        bcols = np.flatnonzero(band_sel)
        band_slopes = np.empty((n_surrogates + 1, len(bcols)))
        for i0 in range(0, n_surrogates + 1, chunk):
            xs = Xm[i0:i0 + chunk]
            sx = sxx[i0:i0 + chunk, None]
            slopes = (xs @ Y) / sx
            # local OLS t-test of every cell, exactly as the map p-values (no autocorrelation adjustment)
            ssr = np.maximum(syy[None, :] - slopes ** 2 * sx, 0.0)
            with np.errstate(divide="ignore", invalid="ignore"):
                tabs = np.abs(slopes) / np.sqrt(ssr / dof / sx)
            sig = np.where(np.isfinite(tabs), tabs > tcrit, True)
            res = _band_out_stats(slopes, band_sel, w, area_sel, sig)
            for k in res:
                stats_m[k][i0:i0 + chunk] = res[k]
            band_slopes[i0:i0 + chunk] = slopes[:, bcols]
        sig_sur = surrogate_local_significance(band_slopes, alpha)
        stats_m["sigfrac_sur"], stats_m["sigfrac_sur_neg"] = sig_fractions(sig_sur, band_slopes, w[bcols])
        out["months"].append(month)
        out["band_area"].append(float((area_sel * band_sel).sum()) if area_sel is not None else float("nan"))
        for k in stats_m:
            out[k].append(stats_m[k])
    out["band_area"] = np.array(out["band_area"])
    for k in names + sur_names:
        out[k] = np.array(out[k]) if out[k] else np.empty((0, n_surrogates + 1))
    return out


def _p_low(obs: float, null: np.ndarray) -> float:
    """One-sided p that a surrogate is as negative as, or more negative than, `obs`."""
    null = null[np.isfinite(null)]
    return float((1 + np.sum(null <= obs)) / (1 + len(null))) if np.isfinite(obs) else float("nan")


def _p_high(obs: float, null: np.ndarray) -> float:
    """One-sided p that a surrogate is as large as, or larger than, `obs`."""
    null = null[np.isfinite(null)]
    return float((1 + np.sum(null >= obs)) / (1 + len(null))) if np.isfinite(obs) else float("nan")


def _p_two(obs: float, null: np.ndarray) -> float:
    """Two-sided p on |value| (same convention as implied_trend_diagnostic())."""
    null = null[np.isfinite(null)]
    return float((1 + np.sum(np.abs(null) >= abs(obs))) / (1 + len(null))) if np.isfinite(obs) else float("nan")


def _ci(null: np.ndarray, percent: float = NULL_CI_PERCENT) -> tuple[float, float]:
    null = null[np.isfinite(null)]
    if null.size == 0:
        return float("nan"), float("nan")
    tail = (100.0 - percent) / 2.0
    return float(np.percentile(null, tail)), float(np.percentile(null, 100.0 - tail))


# (result key, column stem) of the locally-significant-fraction statistics: the OLS t-test behind the
# map hatching, and the surrogate-calibrated (autocorrelation-respecting) local test.
_SIGFRAC_COLUMNS = (
    ("sigfrac", "band_local_sig_fraction"), ("sigfrac_neg", "band_local_sig_fraction_neg"),
    ("sigfrac_sur", "band_local_sig_fraction_sur"), ("sigfrac_sur_neg", "band_local_sig_fraction_sur_neg"),
)


def summarize_surrogate_statistics(res: dict, background_by_month: dict[int, float]) -> tuple[pd.DataFrame, dict]:
    """Turn surrogate_band_statistics() output into per-month columns and aggregate p-values.

    Per-month DataFrame (indexed by calendar month) columns, each ready to merge into the
    summary table: the null envelope (_null_lo/_null_hi at NULL_CI_PERCENT) behind the plotted
    bars, and p-values. 'p_low' tests the entrainment-consistent direction (surrogates at
    least as NEGATIVE as observed), 'p_two' is two-sided; the concentration ratio uses
    'p_high' (surrogates at least as concentrated) and a surrogate-calibrated chance level
    ('conc_null_median'), since a ratio of absolute values exceeds 1 by chance whenever
    in-band variability is larger than out-of-band variability.

    Aggregates (dict) pool all months with one shared surrogate set: annual-mean band
    coefficient, number of months with a negative coefficient, annual-mean contrast and
    annual-mean concentration ratio, each with its own p-value(s). If the AREA-INTEGRATED
    response is present (res["integral"]), its per-month and annual-mean results are added
    in units of (m/s) x 10^6 km^2 per 1 sigma. Within one month the integral is the band
    mean times a fixed band area, so its per-month p-value matches the band-mean one; the
    annual mean differs because months with a larger outcrop weigh more.
    Two diagnostics that need no sign coherence are added when available: the MAGNITUDE of the
    band (mean |slope|, with its surrogate range, and the "sign coherence" |band mean| / mean
    |slope| in [0, 1] against its chance level) and the cos-lat-weighted FRACTION OF BAND CELLS
    LOCALLY SIGNIFICANT at m.ALPHA, observed vs. the surrogate distribution of the same fraction,
    in two versions: (a) the OLS t-test behind the map hatching (surrogates exceed the nominal
    ALPHA because that test ignores autocorrelation, so only an excess over the surrogates is
    evidence); (b) a SURROGATE-CALIBRATED local test (surrogate_local_significance()): a cell is
    significant when its coefficient is unusually large against the same cell's coefficients from
    the random-phase surrogates -- autocorrelation-respecting, centred near ALPHA by construction,
    and the same test used for the modulated maps, which have no OLS p-value.
    PRIMARY results: band-mean coefficient, percent modulation, area-integrated response.
    SECONDARY (outcrop specificity, not efficacy): contrast and concentration ratio.
    """
    months = res["months"]
    rows = []
    for i, month in enumerate(months):
        bnd, con, cr = res["band"][i], res["contrast"][i], res["conc"][i]
        bg = background_by_month.get(month, float("nan"))
        lo, hi = _ci(bnd[1:])
        clo, chi = _ci(cr[1:])
        klo, khi = _ci(con[1:])
        rows.append({
            "month": month,
            "band_mean_slope_null_lo": lo, "band_mean_slope_null_hi": hi,
            "band_mean_slope_p_low": _p_low(bnd[0], bnd[1:]),
            "band_mean_slope_p_two": _p_two(bnd[0], bnd[1:]),
            "pct_modulation_of_background_wind_null_lo": 100.0 * _safe_ratio(lo, bg),
            "pct_modulation_of_background_wind_null_hi": 100.0 * _safe_ratio(hi, bg),
            "band_minus_out_slope": con[0],
            "band_minus_out_slope_null_lo": klo, "band_minus_out_slope_null_hi": khi,
            "band_minus_out_slope_p_low": _p_low(con[0], con[1:]),
            "band_minus_out_slope_p_two": _p_two(con[0], con[1:]),
            "concentration_ratio_null_median": float(np.nanmedian(cr[1:])),
            "concentration_ratio_null_lo": clo, "concentration_ratio_null_hi": chi,
            "concentration_ratio_p_high": _p_high(cr[0], cr[1:]),
        })
        if "absband" in res:
            ab = res["absband"][i]
            with np.errstate(invalid="ignore", divide="ignore"):
                coh = np.abs(bnd) / ab
            alo, ahi = _ci(ab[1:])
            rows[-1].update({
                "band_mean_abs_slope": ab[0],
                "band_mean_abs_slope_null_median": float(np.nanmedian(ab[1:])),
                "band_mean_abs_slope_null_lo": alo, "band_mean_abs_slope_null_hi": ahi,
                "band_mean_abs_slope_p_high": _p_high(ab[0], ab[1:]),
                "sign_coherence": coh[0], "sign_coherence_null_median": float(np.nanmedian(coh[1:])),
                "sign_coherence_p_high": _p_high(coh[0], coh[1:]),
            })
        for key, col in _SIGFRAC_COLUMNS:
            if key in res:
                sf = 100.0 * res[key][i]
                flo, fhi = _ci(sf[1:])
                rows[-1].update({
                    col + "_pct": sf[0], col + "_pct_null_median": float(np.nanmedian(sf[1:])),
                    col + "_pct_null_lo": flo, col + "_pct_null_hi": fhi,
                    col + "_pct_p_high": _p_high(sf[0], sf[1:]),
                })
        if "integral" in res:
            it = res["integral"][i] / AREA_UNIT_M2
            ilo, ihi = _ci(it[1:])
            rows[-1].update({
                "band_area_Mkm2": float(res["band_area"][i]) / AREA_UNIT_M2,
                "area_integrated_wind_response": it[0],
                "area_integrated_wind_response_null_lo": ilo, "area_integrated_wind_response_null_hi": ihi,
                "area_integrated_wind_response_p_low": _p_low(it[0], it[1:]),
                "area_integrated_wind_response_p_two": _p_two(it[0], it[1:]),
            })
    per_month = pd.DataFrame(rows).set_index("month") if rows else pd.DataFrame()

    agg: dict = {"n_months": len(months)}
    if not months:
        return per_month, agg
    with np.errstate(all="ignore"):
        annual_band = np.nanmean(res["band"], axis=0)
        annual_contrast = np.nanmean(res["contrast"], axis=0)
        annual_conc = np.nanmean(res["conc"], axis=0)
        n_neg = np.sum(res["band"] < 0, axis=0).astype(float)
    bgs = [background_by_month.get(mo, np.nan) for mo in months]
    annual_bg = float(np.nanmean(bgs)) if np.isfinite(bgs).any() else float("nan")
    lo, hi = _ci(annual_band[1:])
    agg.update({
        "annual_band_slope": float(annual_band[0]),
        "annual_band_slope_null_lo": lo, "annual_band_slope_null_hi": hi,
        "annual_band_slope_p_low": _p_low(annual_band[0], annual_band[1:]),
        "annual_band_slope_p_two": _p_two(annual_band[0], annual_band[1:]),
        "annual_background_wind_speed_m_s": annual_bg,
        "annual_pct_modulation": 100.0 * _safe_ratio(float(annual_band[0]), annual_bg),
        "annual_pct_modulation_null_lo": 100.0 * _safe_ratio(lo, annual_bg),
        "annual_pct_modulation_null_hi": 100.0 * _safe_ratio(hi, annual_bg),
        "n_negative_months": int(n_neg[0]),
        "n_negative_months_null_median": float(np.median(n_neg[1:])),
        "n_negative_months_p_high": _p_high(n_neg[0], n_neg[1:]),
        "annual_contrast": float(annual_contrast[0]),
        "annual_contrast_null_lo": _ci(annual_contrast[1:])[0], "annual_contrast_null_hi": _ci(annual_contrast[1:])[1],
        "annual_contrast_p_low": _p_low(annual_contrast[0], annual_contrast[1:]),
        "annual_contrast_p_two": _p_two(annual_contrast[0], annual_contrast[1:]),
        "annual_concentration_ratio": float(annual_conc[0]),
        "annual_concentration_null_median": float(np.nanmedian(annual_conc[1:])),
        "annual_concentration_null_lo": _ci(annual_conc[1:])[0], "annual_concentration_null_hi": _ci(annual_conc[1:])[1],
        "annual_concentration_p_high": _p_high(annual_conc[0], annual_conc[1:]),
        "n_surrogates": res["band"].shape[1] - 1,
    })
    if "absband" in res:
        with np.errstate(all="ignore"):
            annual_abs = np.nanmean(res["absband"], axis=0)
            annual_coh = np.abs(annual_band) / annual_abs
        alo, ahi = _ci(annual_abs[1:])
        agg.update({
            "annual_band_mean_abs_slope": float(annual_abs[0]),
            "annual_band_mean_abs_slope_null_median": float(np.nanmedian(annual_abs[1:])),
            "annual_band_mean_abs_slope_null_lo": alo, "annual_band_mean_abs_slope_null_hi": ahi,
            "annual_band_mean_abs_slope_p_high": _p_high(annual_abs[0], annual_abs[1:]),
            "annual_sign_coherence": float(annual_coh[0]),
            "annual_sign_coherence_null_median": float(np.nanmedian(annual_coh[1:])),
            "annual_sign_coherence_p_high": _p_high(annual_coh[0], annual_coh[1:]),
        })
    for key, col in _SIGFRAC_COLUMNS:
        if key in res:
            with np.errstate(all="ignore"):
                annual_sf = 100.0 * np.nanmean(res[key], axis=0)
            flo, fhi = _ci(annual_sf[1:])
            agg.update({
                "annual_" + col + "_pct": float(annual_sf[0]),
                "annual_" + col + "_pct_null_median": float(np.nanmedian(annual_sf[1:])),
                "annual_" + col + "_pct_null_lo": flo, "annual_" + col + "_pct_null_hi": fhi,
                "annual_" + col + "_pct_p_high": _p_high(annual_sf[0], annual_sf[1:]),
            })
    if "integral" in res:
        with np.errstate(all="ignore"):
            annual_int = np.nanmean(res["integral"], axis=0) / AREA_UNIT_M2
        ilo, ihi = _ci(annual_int[1:])
        agg.update({
            "annual_mean_band_area_Mkm2": float(np.nanmean(res["band_area"])) / AREA_UNIT_M2,
            "annual_area_integrated_wind_response": float(annual_int[0]),
            "annual_area_integrated_null_lo": ilo, "annual_area_integrated_null_hi": ihi,
            "annual_area_integrated_p_low": _p_low(annual_int[0], annual_int[1:]),
            "annual_area_integrated_p_two": _p_two(annual_int[0], annual_int[1:]),
        })
    return per_month, agg


def _fmt_p(p: float) -> str:
    """'= 0.031' or '< 0.001' (the floor is 1/(1+N_SURROGATES); finer p-values need more surrogates)."""
    return "n/a" if not np.isfinite(p) else (f"= {p:.3f}" if p >= 0.001 else "< 0.001")


# --------------------------------------------------------------------------
# Plotting
# --------------------------------------------------------------------------


def plot_wind_regression_by_month(
    lon: np.ndarray, lat: np.ndarray,
    slope_by_month: dict[int, np.ndarray], pvalue_by_month: dict[int, np.ndarray],
    band_mask_by_month: dict[int, np.ndarray],
    region_code: str, threshold: int, output_dir: Path, vmax: float,
    layouts: tuple[str, ...] | None = None,
) -> Path:
    """Draw the by-month wind regression maps in each layout of `layouts`
    (default m.MAP_LAYOUTS): "months" = the full 12-month grid
    (_plot_wind_regression_months(), the original figure), "seasons" = the
    simplified 2x2 publication figure of m.PUBLICATION_MONTHS (DJF/MAM/JJA/SON
    for the default 3-month windows; _plot_wind_regression_seasons()).
    Returns the first layout's path; the others are printed."""
    paths = []
    for layout in (tuple(layouts) if layouts is not None else tuple(m.MAP_LAYOUTS)):
        if layout == "months":
            paths.append(_plot_wind_regression_months(
                lon, lat, slope_by_month, pvalue_by_month, band_mask_by_month,
                region_code, threshold, output_dir, vmax))
        elif layout == "seasons":
            paths.append(_plot_wind_regression_seasons(
                lon, lat, slope_by_month, pvalue_by_month, band_mask_by_month,
                region_code, threshold, output_dir, vmax))
        else:
            raise ValueError(f"unknown map layout {layout!r}; use 'seasons' and/or 'months'")
    for extra in paths[1:]:
        print(f"    wrote {extra}")
    return paths[0]


def _plot_wind_regression_seasons(
    lon, lat, slope_by_month, pvalue_by_month, band_mask_by_month,
    region_code: str, threshold: int, output_dir: Path, vmax: float,
) -> Path:
    """Simplified publication version of the by-month wind maps: a large 2x2
    figure of the seasonal-cycle months in m.PUBLICATION_MONTHS (DJF/MAM/JJA/SON
    for 3-month windows), lettered panels, 300 dpi, two-row colorbar label."""
    import textwrap

    months = [mo for mo in m.PUBLICATION_MONTHS if mo in slope_by_month]
    if not months:
        raise ValueError("none of m.PUBLICATION_MONTHS is available for the seasons layout")
    ncols = 2
    nrows = (len(months) + ncols - 1) // ncols
    subplot_kw, transform = {}, None
    if m.HAVE_CARTOPY:
        subplot_kw = {"projection": m.ccrs.PlateCarree(central_longitude=180)}
        transform = m.ccrs.PlateCarree()
    fig, axes = m.plt.subplots(nrows, ncols, figsize=(8.0 * ncols, 4.5 * nrows), dpi=300,
                               subplot_kw=subplot_kw, squeeze=False)
    axes_flat = axes.flatten()
    fig.patch.set_facecolor(m.CHART_SURFACE)

    mesh = None
    for idx, month in enumerate(months):
        row, col = divmod(idx, ncols)
        ax = axes_flat[idx]
        ax.set_facecolor(m.CHART_SURFACE)
        kw = dict(cmap=m.DIVERGING_CMAP, vmin=-vmax, vmax=vmax, shading="auto")
        if transform is not None:
            kw["transform"] = transform
        mesh = ax.pcolormesh(lon, lat, slope_by_month[month], **kw)
        pval = pvalue_by_month.get(month)
        if pval is not None:
            nonsig = np.asarray(pval) >= m.ALPHA
            if nonsig.any():
                hk = dict(levels=[0.5, 1.5], colors="none", hatches=["....."], zorder=4)
                if transform is not None:
                    hk["transform"] = transform
                ax.contourf(lon, lat, nonsig.astype(float), **hk)
        band = band_mask_by_month.get(month)
        if band is not None and np.asarray(band).any():
            ck = dict(levels=[0.5], colors=[m.IMPLIED_COLOR], linewidths=1.8, zorder=5)
            if transform is not None:
                ck["transform"] = transform
            ax.contour(lon, lat, np.asarray(band).astype(float), **ck)
        if m.HAVE_CARTOPY:
            ax.add_feature(m.cfeature.LAND, facecolor=m.INK_MUTED, zorder=2, alpha=0.25)
            ax.coastlines(color=m.INK_SECONDARY, linewidth=0.5, zorder=3)
            ax.set_global()
        else:
            if row == nrows - 1:
                ax.set_xlabel("Longitude (°E)", color=m.INK_SECONDARY, fontsize=11)
            if col == 0:
                ax.set_ylabel("Latitude", color=m.INK_SECONDARY, fontsize=11)
            ax.tick_params(colors=m.INK_SECONDARY, labelsize=10)
            for spine in ax.spines.values():
                spine.set_color(m.AXIS_LINE)
        ax.set_title(f"({'abcdefgh'[idx]}) {m._season_title(month, m.MONTH_WINDOW_RADIUS)}",
                     fontsize=15, color=m.INK_PRIMARY, loc="left", pad=4)
    for idx in range(len(months), len(axes_flat)):
        axes_flat[idx].axis("off")

    head = (f"ERA5 10m Wind Speed Anomaly Regressed onto Detrended d(WWV Anomaly)/dt, by Season\n"
            f"{m._prettify_region(region_code)}, > {threshold}°C")
    note = (f"m/s per 1σ of each season's standardized, detrended WWV tendency; hatching = local coefficient not "
            f"significant at p<{m.ALPHA}; outline = isotherm band, |SST − {threshold}°C| ≤ "
            f"{ISOTHERM_BAND_HALF_WIDTH_C}°C within the region's latitude band, SST = {_outcrop_desc()}")
    fig.subplots_adjust(top=0.88, bottom=0.13, hspace=0.18, wspace=0.06)
    fig.suptitle(head, fontsize=14, color=m.INK_PRIMARY, fontweight="bold", x=0.5, y=0.995, va="top")
    fig.text(0.5, 0.004, "\n".join(textwrap.wrap(note, width=160)), ha="center", va="bottom",
             fontsize=9.5, color=m.INK_SECONDARY)
    cbar = fig.colorbar(mesh, ax=axes_flat[: len(months)].tolist(), orientation="vertical", fraction=0.03, pad=0.02)
    cbar.set_label("Wind speed regression coefficient\n(m/s per 1σ)", color=m.INK_SECONDARY, fontsize=12, labelpad=8)
    cbar.ax.tick_params(colors=m.INK_SECONDARY, labelsize=11)
    cbar.outline.set_edgecolor(m.AXIS_LINE)

    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = (output_dir / f"era5_wind_regression_by_season_{region_code.lower().replace('-', '_')}"
                             f"_thr{threshold}{_oc_file_tag()}.png")
    fig.savefig(out_path, facecolor=fig.get_facecolor(), bbox_inches="tight")
    if m.SHOW_PLOTS:
        m.plt.show()
    m.plt.close(fig)
    return out_path


def _plot_wind_regression_months(
    lon: np.ndarray, lat: np.ndarray,
    slope_by_month: dict[int, np.ndarray], pvalue_by_month: dict[int, np.ndarray],
    band_mask_by_month: dict[int, np.ndarray],
    region_code: str, threshold: int, output_dir: Path, vmax: float,
) -> Path:
    """One figure per region x threshold: the 4-col x 3-row small multiple
    of wind-speed-anomaly regression maps (one per calendar month, same
    layout/styling as the main script's plot_region_regression_by_month()
    for SST), hatched where not significant at m.ALPHA, PLUS a solid
    contour outlining that month's isotherm-proximity band
    (band_mask_by_month) so the region the consistency check actually
    averages over is visible directly on the map.
    """
    months = sorted(slope_by_month.keys())
    pretty_region = m._prettify_region(region_code)

    subplot_kw = {}
    if m.HAVE_CARTOPY:
        proj = m.ccrs.PlateCarree(central_longitude=180)
        subplot_kw = {"projection": proj}
        transform = m.ccrs.PlateCarree()
    else:
        transform = None

    ncols = 4
    nrows = (len(months) + ncols - 1) // ncols

    fig, axes = m.plt.subplots(
        nrows, ncols, figsize=(4.6 * ncols, 3.4 * nrows), dpi=150,
        subplot_kw=subplot_kw, squeeze=False,
    )
    axes_flat = axes.flatten()
    fig.patch.set_facecolor(m.CHART_SURFACE)

    mesh = None
    for idx, month in enumerate(months):
        row, col = divmod(idx, ncols)
        ax = axes_flat[idx]
        ax.set_facecolor(m.CHART_SURFACE)
        slope = slope_by_month[month]
        pval = pvalue_by_month[month]
        band = band_mask_by_month.get(month)

        plot_kwargs = dict(cmap=m.DIVERGING_CMAP, vmin=-vmax, vmax=vmax, shading="auto")
        if m.HAVE_CARTOPY:
            mesh = ax.pcolormesh(lon, lat, slope, transform=transform, **plot_kwargs)
            ax.add_feature(m.cfeature.LAND, facecolor=m.INK_MUTED, zorder=2, alpha=0.25)
            ax.coastlines(color=m.INK_SECONDARY, linewidth=0.5, zorder=3)
            nonsig = pval >= m.ALPHA
            if nonsig.any():
                ax.contourf(
                    lon, lat, nonsig.astype(float), levels=[0.5, 1.5],
                    colors="none", hatches=["....."], transform=transform, zorder=4,
                )
            if band is not None and band.any():
                ax.contour(
                    lon, lat, band.astype(float), levels=[0.5], colors=[m.IMPLIED_COLOR],
                    linewidths=1.6, transform=transform, zorder=5,
                )
            ax.set_global()
        else:
            mesh = ax.pcolormesh(lon, lat, slope, **plot_kwargs)
            nonsig = pval >= m.ALPHA
            if nonsig.any():
                ax.contourf(lon, lat, nonsig.astype(float), levels=[0.5, 1.5],
                            colors="none", hatches=["....."], zorder=4)
            if band is not None and band.any():
                ax.contour(lon, lat, band.astype(float), levels=[0.5],
                           colors=[m.IMPLIED_COLOR], linewidths=1.6, zorder=5)
            if row == nrows - 1:
                ax.set_xlabel("Longitude (°E)", color=m.INK_SECONDARY, fontsize=8)
            if col == 0:
                ax.set_ylabel("Latitude", color=m.INK_SECONDARY, fontsize=8)
            ax.tick_params(colors=m.INK_SECONDARY, labelsize=7)
            for spine in ax.spines.values():
                spine.set_color(m.AXIS_LINE)

        title = m._MONTH_NAMES[month - 1]
        if m.MONTH_WINDOW_RADIUS > 0:
            title = f"{title} ({m._month_window_label(month, m.MONTH_WINDOW_RADIUS)})"
        ax.set_title(title, fontsize=10, color=m.INK_PRIMARY, loc="left", pad=4)

    for idx in range(len(months), len(axes_flat)):
        axes_flat[idx].axis("off")

    fig.subplots_adjust(top=0.86)
    fig.suptitle(
        f"ERA5 10m Wind Speed Anomaly Regressed onto Detrended d(WWV Anomaly)/dt, by Calendar Month\n"
        f"{pretty_region}, > {threshold}°C\n"
        f"(m/s per 1σ of that month's standardized, detrended WWV tendency; hatching = local "
        f"coefficient not significant at p<{m.ALPHA}; outlined region = isotherm-proximity band, "
        f"|SST - {threshold}°C| ≤ {ISOTHERM_BAND_HALF_WIDTH_C}°C within this region's own latitude band, "
        f"SST = {_outcrop_desc()})",
        fontsize=11.5, color=m.INK_PRIMARY, fontweight="bold", y=1.06,
    )

    used_axes = axes_flat[: len(months)].tolist()
    cbar = fig.colorbar(mesh, ax=used_axes, orientation="vertical", fraction=0.025, pad=0.02)
    cbar.set_label("Wind speed regression coefficient (m/s per 1σ, detrended predictor)",
                   color=m.INK_SECONDARY, fontsize=9)
    cbar.ax.tick_params(colors=m.INK_SECONDARY, labelsize=8)
    cbar.outline.set_edgecolor(m.AXIS_LINE)

    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = (
        output_dir
        / f"era5_wind_regression_by_month_{region_code.lower().replace('-', '_')}_thr{threshold}{_oc_file_tag()}.png"
    )
    fig.savefig(out_path, facecolor=fig.get_facecolor(), bbox_inches="tight")
    if m.SHOW_PLOTS:
        m.plt.show()
    m.plt.close(fig)
    return out_path


SUBTITLE_FONTSIZE = 10


def _stack_title(fig, title: str, subtitle: str, y: float = 0.995) -> None:
    """Bold title line plus a smaller subtitle wrapped to the figure's width (three rows in all).

    The wrap width comes from the figure width and font size, so the sentence never runs wider
    than the figure, and the axes' top edge is set from the number of rows actually used so the
    heading cannot collide with the panel titles. Keep the subtitle to about two rows of text.
    """
    import textwrap
    h = fig.get_figheight()
    chars = max(40, int(fig.get_figwidth() * 72.0 / (SUBTITLE_FONTSIZE * 0.66)))
    wrapped = "\n".join(textwrap.wrap(subtitle, width=chars, break_long_words=False))
    rows = wrapped.count("\n") + 1
    fig.suptitle(title, fontsize=12, color=m.INK_PRIMARY, fontweight="bold", y=y, va="top")
    fig.text(0.5, y - 0.30 / h, wrapped, ha="center", va="top",
             fontsize=SUBTITLE_FONTSIZE, color=m.INK_SECONDARY, linespacing=1.35)
    fig.subplots_adjust(top=y - (0.30 + 0.19 * rows + 0.45) / h)
    fig._stacked_subtitle_rows = rows


def _bar_figsize(ncols: int, nrows: int) -> tuple[float, float]:
    """Panel-grid size for the summary bar figures: never narrower than 11 in, so the subtitle fits."""
    return max(6.5 * ncols, 11.0), 3.6 * nrows + 1.2


NULL_ENVELOPE_COLOR = "#8c8c8c"


def _draw_null_envelope(ax, df: pd.DataFrame, value_col: str) -> bool:
    """Gray bar behind each month's bar spanning the surrogate NULL_CI_PERCENT range, if the
    summary table carries it (columns '<value_col>_null_lo' / '_null_hi'). Returns whether drawn.
    A bar whose tip stays inside the gray envelope is not distinguishable from what a series
    with the same spectrum but random phases would give."""
    lo_col, hi_col = f"{value_col}_null_lo", f"{value_col}_null_hi"
    if lo_col not in df.columns or hi_col not in df.columns:
        return False
    lo, hi = df[lo_col].to_numpy(dtype=float), df[hi_col].to_numpy(dtype=float)
    good = np.isfinite(lo) & np.isfinite(hi)
    if not good.any():
        return False
    xs = df["month"].to_numpy()[good]
    ax.bar(xs, (hi - lo)[good], bottom=lo[good], width=0.9,
           color=NULL_ENVELOPE_COLOR, alpha=0.30, linewidth=0, zorder=2)
    # Tick marks at the envelope's ends, drawn OVER the bars, so a bar that overtops its gray
    # box (an effect beyond the surrogate range) is still easy to read against it.
    ax.hlines(np.concatenate([lo[good], hi[good]]), np.tile(xs - 0.45, 2), np.tile(xs + 0.45, 2),
              color="#4d4d4d", linewidth=1.1, zorder=4)
    return True


def _annotate_panel(ax, text: str | None, fontsize: float = 7.5) -> None:
    """Aggregate test result in the upper-left corner of a panel (small, boxed, over the bars' background)."""
    if text:
        lo, hi = ax.get_ylim()
        n_lines = text.count("\n") + 1
        ax.set_ylim(lo, hi + (0.10 + 0.12 * n_lines) * (hi - lo))   # headroom so the text box sits above the bars
        ax.text(0.015, 0.985, text, transform=ax.transAxes, ha="left", va="top", fontsize=fontsize,
                color=m.INK_PRIMARY, linespacing=1.3, zorder=6,
                bbox=dict(boxstyle="round,pad=0.3", facecolor=m.CHART_SURFACE, edgecolor=m.GRIDLINE, alpha=0.92))


def _envelope_legend_handle() -> "m.Patch":
    return m.Patch(facecolor=NULL_ENVELOPE_COLOR, alpha=0.30,
                   label=f"Surrogate {NULL_CI_PERCENT:g}% range (random-phase WWV tendency, same spectrum)")


def plot_band_consistency_summary(
    band_stats_by_threshold: dict[int, pd.DataFrame],  # {threshold: DataFrame[month, band_mean_slope, n_cells]}
    region_code: str, output_dir: Path,
    annotations: dict[int, str] | None = None,
) -> Path:
    """One figure per region: one panel per threshold, a bar per calendar
    month of the isotherm-band-averaged wind-speed-anomaly regression
    coefficient (band_average()'s output). Bars colored by whether their
    sign is consistent with the wind-driven-entrainment mechanism
    (negative -- see the module docstring) or not, so the physical
    consistency check is readable at a glance rather than requiring the
    reader to check signs in a table. Months with no isotherm-band cells
    that month (the threshold's water doesn't exist in this region then,
    or the whole domain in that season) are left as gaps, not zero bars.
    """
    thresholds = sorted(band_stats_by_threshold.keys())
    pretty_region = m._prettify_region(region_code)

    ncols = 2 if len(thresholds) > 1 else 1
    nrows = (len(thresholds) + ncols - 1) // ncols

    fig, axes = m.plt.subplots(nrows, ncols, figsize=_bar_figsize(ncols, nrows), dpi=150, squeeze=False)
    axes_flat = axes.flatten()
    fig.patch.set_facecolor(m.CHART_SURFACE)
    has_null = False

    for idx, threshold in enumerate(thresholds):
        row, col = divmod(idx, ncols)
        ax = axes_flat[idx]
        ax.set_facecolor(m.CHART_SURFACE)
        df = band_stats_by_threshold[threshold].sort_values("month")

        ax.grid(True, which="major", axis="y", color=m.GRIDLINE, linewidth=0.8, zorder=0)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color(m.AXIS_LINE)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(axis="y", colors=m.INK_SECONDARY, labelsize=8)
        ax.tick_params(axis="x", colors=m.INK_SECONDARY, labelsize=8, labelbottom=(row == nrows - 1))
        ax.axhline(0.0, color=m.AXIS_LINE, linewidth=1.0, zorder=1)

        colors = [
            WIND_CONSISTENT_COLOR if s < 0 else WIND_INCONSISTENT_COLOR
            for s in df["band_mean_slope"]
        ]
        has_null = _draw_null_envelope(ax, df, "band_mean_slope") or has_null
        ax.bar(df["month"], df["band_mean_slope"], color=colors, width=0.7, zorder=3)
        _annotate_panel(ax, (annotations or {}).get(threshold))
        ax.set_xticks(range(1, 13))
        ax.set_xticklabels([n[0] for n in m._MONTH_NAMES])

        n_valid = df["band_mean_slope"].notna().sum()
        n_consistent = (df["band_mean_slope"] < 0).sum()
        if row == nrows - 1:
            ax.set_xlabel("Calendar month", color=m.INK_SECONDARY, fontsize=9)
        if col == 0:
            ax.set_ylabel("Band-avg. wind speed\nregression coeff. (m/s per 1σ)", color=m.INK_SECONDARY, fontsize=9)
        ax.set_title(
            f"({chr(ord('a') + idx)}) > {threshold}°C   ({n_consistent}/{n_valid} months consistent with "
            "wind-driven entrainment)",
            fontsize=10, color=m.INK_PRIMARY, loc="left", pad=6,
        )

    for idx in range(len(thresholds), len(axes_flat)):
        axes_flat[idx].axis("off")

    legend_handles = [
        m.Patch(facecolor=WIND_CONSISTENT_COLOR, label="Negative (consistent: weaker wind accompanies WWV build-up)"),
        m.Patch(facecolor=WIND_INCONSISTENT_COLOR, label="Positive (inconsistent with that mechanism)"),
    ]
    if has_null:
        legend_handles.append(_envelope_legend_handle())
    fig.legend(handles=legend_handles, loc="lower center", bbox_to_anchor=(0.5, -0.04),
               ncol=2, frameon=False, fontsize=9, labelcolor=m.INK_PRIMARY)

    # Explicit bottom= (not just relying on bbox_inches="tight" at savefig
    # time, which only crops to fit everything -- it doesn't add space
    # between elements that were laid out too close together in the first
    # place) so the x-axis label and the legend below it don't collide,
    # which a short, few-panel figure (e.g. a single region/threshold) is
    # otherwise prone to.
    fig.subplots_adjust(top=0.84, hspace=0.45, bottom=0.22)
    _stack_title(
        fig,
        f"Isotherm-Band-Averaged Wind Speed Anomaly Consistency Check — {pretty_region}",
        f"Mean regression coefficient within ±{ISOTHERM_BAND_HALF_WIDTH_C}°C of each threshold in "
        f"{_outcrop_desc(short=True)}, in this region's latitude band. Predictor = standardized WWV tendency "
        "(positive = building up), so a negative coefficient means anomalously weak wind accompanies WWV build-up.",
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / m.abbreviate_filename(
        f"era5_wind_band_consistency_{region_code.lower().replace('-', '_')}{_oc_file_tag()}.png"
    )
    fig.savefig(out_path, facecolor=fig.get_facecolor(), bbox_inches="tight")
    if m.SHOW_PLOTS:
        m.plt.show()
    m.plt.close(fig)
    return out_path


def _plot_monthly_bar_summary(
    band_stats_by_threshold: dict[int, pd.DataFrame],
    region_code: str, output_dir: Path,
    value_col: str, consistent_test, filename_suffix: str,
    ylabel: str, suptitle: str, legend_labels: tuple[str, str],
    title_fmt, ref_line: float = 0.0,
    annotations: dict[int, str] | None = None,
    color_fn=None,
) -> Path:
    """Shared panel/bar layout behind plot_band_consistency_summary(),
    plot_percent_modulation_summary(), and plot_concentration_ratio_summary()
    -- same per-threshold small-multiple-of-months bars, same styling, same
    bottom legend, differing only in which summary column is plotted, how
    "consistent with the mechanism" is defined for that column's sign/value
    (`consistent_test`, a callable taking the column's values and returning
    a boolean array), and the labels. Pulled out once three call sites
    needed the identical layout rather than copy-pasting it a third time.
    """
    thresholds = sorted(band_stats_by_threshold.keys())
    pretty_region = m._prettify_region(region_code)

    ncols = 2 if len(thresholds) > 1 else 1
    nrows = (len(thresholds) + ncols - 1) // ncols

    fig, axes = m.plt.subplots(nrows, ncols, figsize=_bar_figsize(ncols, nrows), dpi=150, squeeze=False)
    axes_flat = axes.flatten()
    fig.patch.set_facecolor(m.CHART_SURFACE)
    has_null = False

    for idx, threshold in enumerate(thresholds):
        row, col = divmod(idx, ncols)
        ax = axes_flat[idx]
        ax.set_facecolor(m.CHART_SURFACE)
        df = band_stats_by_threshold[threshold].sort_values("month")
        values = df[value_col]

        ax.grid(True, which="major", axis="y", color=m.GRIDLINE, linewidth=0.8, zorder=0)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color(m.AXIS_LINE)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(axis="y", colors=m.INK_SECONDARY, labelsize=8)
        ax.tick_params(axis="x", colors=m.INK_SECONDARY, labelsize=8, labelbottom=(row == nrows - 1))
        ax.axhline(ref_line, color=m.AXIS_LINE, linewidth=1.0, zorder=1)

        is_consistent = color_fn(df) if color_fn is not None else consistent_test(values)
        colors = [
            WIND_CONSISTENT_COLOR if ok else WIND_INCONSISTENT_COLOR
            for ok in is_consistent.fillna(False)
        ]
        has_null = _draw_null_envelope(ax, df, value_col) or has_null
        ax.bar(df["month"], values, color=colors, width=0.7, zorder=3)
        _annotate_panel(ax, (annotations or {}).get(threshold))
        ax.set_xticks(range(1, 13))
        ax.set_xticklabels([n[0] for n in m._MONTH_NAMES])

        n_valid = values.notna().sum()
        n_consistent = int(is_consistent.fillna(False).sum())
        if row == nrows - 1:
            ax.set_xlabel("Calendar month", color=m.INK_SECONDARY, fontsize=9)
        if col == 0:
            ax.set_ylabel(ylabel, color=m.INK_SECONDARY, fontsize=9)
        ax.set_title(f"({chr(ord('a') + idx)}) " + title_fmt(threshold, n_consistent, n_valid), fontsize=10,
                     color=m.INK_PRIMARY, loc="left", pad=6)

    for idx in range(len(thresholds), len(axes_flat)):
        axes_flat[idx].axis("off")

    legend_handles = [
        m.Patch(facecolor=WIND_CONSISTENT_COLOR, label=legend_labels[0]),
        m.Patch(facecolor=WIND_INCONSISTENT_COLOR, label=legend_labels[1]),
    ]
    if has_null:
        legend_handles.append(_envelope_legend_handle())
    fig.legend(handles=legend_handles, loc="lower center", bbox_to_anchor=(0.5, -0.04),
               ncol=2, frameon=False, fontsize=9, labelcolor=m.INK_PRIMARY)
    fig.subplots_adjust(top=0.84, hspace=0.45, bottom=0.22)
    _title, _, _sub = suptitle.format(pretty_region=pretty_region).partition("\n")
    _stack_title(fig, _title, _sub.strip().strip("()"))

    output_dir.mkdir(parents=True, exist_ok=True)
    out_path = output_dir / m.abbreviate_filename(
        f"era5_wind_{filename_suffix}_{region_code.lower().replace('-', '_')}{_oc_file_tag()}.png"
    )
    fig.savefig(out_path, facecolor=fig.get_facecolor(), bbox_inches="tight")
    if m.SHOW_PLOTS:
        m.plt.show()
    m.plt.close(fig)
    return out_path


def plot_percent_modulation_summary(
    band_stats_by_threshold: dict[int, pd.DataFrame],
    region_code: str, output_dir: Path,
    annotations: dict[int, str] | None = None,
) -> Path:
    """One figure per region, one panel per threshold, a bar per calendar
    month of `pct_modulation_of_background_wind` (main()'s summary_rows
    columns are passed through unrenamed except for band_mean_slope/
    n_cells, so that's the column name this DataFrame carries): the
    isotherm-band-averaged wind-speed-anomaly regression coefficient
    expressed as a PERCENTAGE of the background ("climatological monthly
    mean") wind speed in that same band, rather than an absolute m/s
    value -- see module docstring, part 6, for why this is the more
    physically legible number for judging whether the wind response
    implied by the tendency is actually a large effect.
    """
    return _plot_monthly_bar_summary(
        band_stats_by_threshold, region_code, output_dir,
        value_col="pct_modulation_of_background_wind",
        consistent_test=lambda v: v < 0,
        filename_suffix="percent_modulation",
        ylabel="Band-avg. wind response as\n% of background wind speed",
        suptitle=(
            "Isotherm-Band Wind Modulation as % of Background Wind Speed — {pretty_region}\n"
            f"(band-averaged regression coefficient ÷ background wind speed in the same "
            f"±{ISOTHERM_BAND_HALF_WIDTH_C}°C isotherm band of {_outcrop_desc(short=True)}. Predictor = standardized "
            "WWV tendency (positive = building up), so a negative value means anomalously weak wind accompanies "
            "WWV build-up)"
        ),
        legend_labels=(
            "Negative (consistent: weaker wind accompanies WWV build-up)",
            "Positive (inconsistent with that mechanism)",
        ),
        title_fmt=lambda thr, n_c, n_v: (
            f"> {thr}°C   ({n_c}/{n_v} months consistent with wind-driven entrainment)"
        ),
        annotations=annotations,
    )


def plot_concentration_ratio_summary(
    band_stats_by_threshold: dict[int, pd.DataFrame],
    region_code: str, output_dir: Path,
    annotations: dict[int, str] | None = None,
) -> Path:
    """One figure per region, one panel per threshold, a bar per calendar
    month of `concentration_ratio`: mean(|regression slope|) inside the
    isotherm band divided by mean(|regression slope|) in the rest of that
    region's own latitude band (region_mask() minus the isotherm band).
    A ratio above 1 (colored consistent) means the wind-tendency
    relationship is spatially concentrated where the exposed threshold
    water actually sits, rather than being a similarly-sized signal
    present generically across the whole region -- see module docstring,
    part 6. Bars run from 0 (as usual) with a horizontal reference line at
    1 -- the "equally strong in and out of the band" threshold -- marking
    where the consistency coloring switches, rather than at 0 as in the
    other two monthly bar-chart summaries (band_mean_slope and percent
    modulation are both signed quantities where 0 is the neutral point;
    this ratio's neutral point is 1).
    """
    out_path = _plot_monthly_bar_summary(
        band_stats_by_threshold, region_code, output_dir,
        value_col="concentration_ratio",
        consistent_test=lambda v: v > 1,
        filename_suffix="concentration_ratio",
        ylabel="Concentration ratio\n(in-band |slope| ÷ out-of-band |slope|)",
        suptitle=(
            "Isotherm-Band Spatial Concentration of the Wind-Tendency Signal — {pretty_region}\n"
            "(mean |regression coefficient| inside the isotherm band ÷ mean |regression coefficient| "
            "in the rest of this region's own latitude band; ratio > 1 = signal concentrated at the outcrop)"
        ),
        legend_labels=(
            "Ratio > 1 (signal concentrated at the isotherm outcrop)",
            "Ratio ≤ 1 (not spatially specific to the outcrop)",
        ),
        title_fmt=lambda thr, n_c, n_v: (
            f"> {thr}°C   ({n_c}/{n_v} months with signal concentrated at the outcrop)"
        ),
        ref_line=1.0,
        annotations=annotations,
    )
    return out_path


def plot_area_integrated_summary(
    band_stats_by_threshold: dict[int, pd.DataFrame],
    region_code: str, output_dir: Path,
    annotations: dict[int, str] | None = None,
) -> Path:
    """One figure per region: the AREA-INTEGRATED wind-speed response over the outcrop per month,
    sum(coefficient x cell area) in (m/s) x 10^6 km^2 per 1 sigma of the WWV tendency. Negative =
    weaker wind over the exposed outcrop accompanies WWV build-up (entrainment/evaporation-
    consistent). This is the band-mean coefficient scaled by how much outcrop there is, i.e. the
    amount of exposed water the response acts on; the gray envelope is the surrogate range."""
    return _plot_monthly_bar_summary(
        band_stats_by_threshold, region_code, output_dir,
        value_col="area_integrated_wind_response",
        consistent_test=lambda v: v < 0,
        filename_suffix="area_integrated",
        ylabel="Area-integrated wind response\n((m/s) x 10$^6$ km$^2$ per 1σ)",
        suptitle=(
            "Area-Integrated Wind Response over the Isotherm Outcrop — {pretty_region}\n"
            "(sum over the outcrop band of the wind-speed regression coefficient times cell area, per 1σ of the "
            "standardized WWV tendency; negative = weaker wind over the exposed outcrop accompanies WWV build-up)"
        ),
        legend_labels=(
            "Negative (consistent: weaker wind over the outcrop with WWV build-up)",
            "Positive (inconsistent with that mechanism)",
        ),
        title_fmt=lambda thr, n_c, n_v: (
            f"> {thr}°C   ({n_c}/{n_v} months consistent with wind-driven entrainment)"
        ),
        annotations=annotations,
    )


def plot_abs_slope_summary(
    band_stats_by_threshold: dict[int, pd.DataFrame],
    region_code: str, output_dir: Path,
    annotations: dict[int, str] | None = None,
) -> Path:
    """One figure per region: MAGNITUDE of the wind response over the outcrop, the cos-lat-weighted
    mean |coefficient| inside the band per month, against the surrogate range. A magnitude needs no
    sign coherence, so it asks whether the outcrop band carries more wind-tendency covariability
    than random-phase WWV tendencies produce -- the question the outcrop-aligned structure in the
    maps raises -- separately from whether the signs add up (the band-mean coefficient). Bars above
    the gray range are colored blue. The surrogate range of a mean |slope| lies above zero."""
    return _plot_monthly_bar_summary(
        band_stats_by_threshold, region_code, output_dir,
        value_col="band_mean_abs_slope",
        consistent_test=lambda v: v > 0,
        color_fn=lambda d: d["band_mean_abs_slope"] > d["band_mean_abs_slope_null_hi"],
        filename_suffix="band_abs_slope",
        ylabel="Band-mean |wind regression coeff.|\n(m/s per 1σ)",
        suptitle=(
            "Magnitude of the Wind-Tendency Signal over the Isotherm Outcrop — {pretty_region}\n"
            "(cos-lat-weighted mean of |regression coefficient| inside the isotherm band; no sign coherence is "
            "required. Bars above the gray range exceed what random-phase WWV tendencies with the same spectrum give)"
        ),
        legend_labels=("Above the surrogate range", "Within the surrogate range"),
        title_fmt=lambda thr, n_c, n_v: f"> {thr}°C   ({n_c}/{n_v} months above the surrogate range)",
        annotations=annotations,
    )


def plot_local_sig_fraction_summary(
    band_stats_by_threshold: dict[int, pd.DataFrame],
    region_code: str, output_dir: Path,
    annotations: dict[int, str] | None = None,
) -> Path:
    """One figure per region: the percentage of outcrop-band cells that are locally significant at
    m.ALPHA (cos-lat weighted; what the map hatching shows) per month, against the distribution of
    that same percentage for random-phase WWV tendencies. The local OLS test ignores
    autocorrelation of the predictor and the wind, so the surrogate range sits above the nominal
    ALPHA (dashed line); only a bar above the gray range is an excess of local significance over
    what an autocorrelated series produces by chance."""
    return _plot_monthly_bar_summary(
        band_stats_by_threshold, region_code, output_dir,
        value_col="band_local_sig_fraction_pct",
        consistent_test=lambda v: v > 0,
        color_fn=lambda d: d["band_local_sig_fraction_pct"] > d["band_local_sig_fraction_pct_null_hi"],
        filename_suffix="local_sig_frac",
        ylabel="Outcrop-band cells locally\nsignificant (%)",
        suptitle=(
            "Fraction of the Isotherm Outcrop Band That Is Locally Significant — {pretty_region}\n"
            f"(share of band cells with local p < {m.ALPHA}, as hatched on the maps; dashed line = nominal "
            f"{100 * m.ALPHA:g}%. The gray range is the same share for random-phase WWV tendencies, which exceeds the "
            "nominal rate because the local test ignores autocorrelation)"
        ),
        legend_labels=("Above the surrogate range", "Within the surrogate range"),
        title_fmt=lambda thr, n_c, n_v: f"> {thr}°C   ({n_c}/{n_v} months above the surrogate range)",
        ref_line=100.0 * m.ALPHA,
        annotations=annotations,
    )


def plot_local_sig_fraction_sur_summary(
    band_stats_by_threshold: dict[int, pd.DataFrame],
    region_code: str, output_dir: Path,
    annotations: dict[int, str] | None = None,
) -> Path:
    """Like plot_local_sig_fraction_summary(), but with the AUTOCORRELATION-RESPECTING local test
    (surrogate_local_significance(): a cell is locally significant when its coefficient is
    unusually large compared with the same cell's coefficients from random-phase WWV tendencies).
    By construction the gray range is centred near the nominal ALPHA (dashed line); a bar above it
    is a field-significant excess of locally significant cells in the outcrop band."""
    return _plot_monthly_bar_summary(
        band_stats_by_threshold, region_code, output_dir,
        value_col="band_local_sig_fraction_sur_pct",
        consistent_test=lambda v: v > 0,
        color_fn=lambda d: d["band_local_sig_fraction_sur_pct"] > d["band_local_sig_fraction_sur_pct_null_hi"],
        filename_suffix="local_sig_frac_sur",
        ylabel="Outcrop-band cells locally significant\n(surrogate-calibrated, %)",
        suptitle=(
            "Fraction of the Isotherm Outcrop Band That Is Locally Significant (Surrogate-Calibrated) — {pretty_region}\n"
            f"(share of band cells whose coefficient is unusually large (p < {m.ALPHA}) compared with the same cell's "
            "coefficients from random-phase WWV tendencies; dashed line = nominal "
            f"{100 * m.ALPHA:g}%, the share expected by chance. Bars above the gray range are an excess)"
        ),
        legend_labels=("Above the surrogate range", "Within the surrogate range"),
        title_fmt=lambda thr, n_c, n_v: f"> {thr}°C   ({n_c}/{n_v} months above the surrogate range)",
        ref_line=100.0 * m.ALPHA,
        annotations=annotations,
    )


def plot_band_contrast_summary(
    band_stats_by_threshold: dict[int, pd.DataFrame],
    region_code: str, output_dir: Path,
    annotations: dict[int, str] | None = None,
) -> Path:
    """One figure per region: the SIGNED in-band minus out-of-band mean coefficient per month.

    Tests whether a negative (entrainment-consistent) wind response is specific to the outcrop
    or is a region-wide feature that the band merely shares: a band-mean coefficient that is
    negative but no more negative than the rest of the region's latitude band would give a
    contrast near zero. The gray envelope is the surrogate range of the same contrast.
    """
    return _plot_monthly_bar_summary(
        band_stats_by_threshold, region_code, output_dir,
        value_col="band_minus_out_slope",
        consistent_test=lambda v: v < 0,
        filename_suffix="band_contrast",
        ylabel="In-band minus out-of-band\nmean coeff. (m/s per 1σ)",
        suptitle=(
            "Outcrop-Specific Wind Response: In-Band Minus Out-of-Band Coefficient — {pretty_region}\n"
            "(band-mean regression coefficient minus the mean coefficient over the rest of this region's latitude "
            "band; negative = the weak-wind response is stronger at the outcrop than elsewhere in the region)"
        ),
        legend_labels=(
            "Negative (outcrop more entrainment-like than the rest of the region)",
            "Positive (outcrop less entrainment-like than the rest of the region)",
        ),
        title_fmt=lambda thr, n_c, n_v: (
            f"> {thr}°C   ({n_c}/{n_v} months more negative at the outcrop)"
        ),
        annotations=annotations,
    )


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------


def main():
    m._check_netcdf_backends()

    wwv_diff = m.load_wwv_diff_csv(m.WWV_DIFF_CSV)
    wwv_anomaly = m.load_wwv_anomaly_csv(m.WWV_ANOMALY_CSV)

    by_region: dict[str, dict[int, str]] = {}
    for col in wwv_diff.columns:
        parsed = m._parse_wwv_diff_column(col)
        if parsed is None:
            continue
        threshold, region = parsed
        by_region.setdefault(region, {})[threshold] = col
    if not by_region:
        sys.exit(f"No WWV_<N>C_<region>_m3_ddt columns found in {m.WWV_DIFF_CSV}.")
    print(f"Loaded WWV tendency series for regions: {list(by_region.keys())}")

    m._ensure_ersst_download(m.ERSST_LOCAL_PATH, m.ERSST_URL, force=m.FORCE_REDOWNLOAD)
    print(f"Loading {m.ERSST_LOCAL_PATH}...")
    lon, lat, sst_time, sst = m.load_ersst(m.ERSST_LOCAL_PATH)
    ny, nx = len(lat), len(lon)
    sst_2d = sst.reshape(len(sst_time), ny * nx)
    lat_full_flat = np.repeat(lat, nx)
    area_full_flat = cell_area_flat(lat, lon)
    print(f"ERSST grid: {ny} lat x {nx} lon, {len(sst_time)} months")

    print(f"Loading {ERA5_WIND_PATH}...")
    wind_lon, wind_lat, wind_time, u, v = load_era5_wind(ERA5_WIND_PATH)
    print(f"ERA5 wind grid: {len(wind_lat)} lat x {len(wind_lon)} lon, {len(wind_time)} months -- "
          f"regridding onto the {ny}x{nx} ERSST grid...")
    u_on_ersst = regrid_bilinear_to_ersst_grid(wind_lon, wind_lat, u, lon, lat)
    v_on_ersst = regrid_bilinear_to_ersst_grid(wind_lon, wind_lat, v, lon, lat)
    u_2d = u_on_ersst.reshape(len(wind_time), ny * nx)
    v_2d = v_on_ersst.reshape(len(wind_time), ny * nx)

    print("Computing wind speed anomaly (seasonal cycle + reference-period trend removed)...")
    # fit_seasonal_trend() is called directly here (rather than through
    # compute_wind_speed_anomaly_2d(), which only returns the anomaly half
    # of its result) so the FITTED half -- the background/"monthly mean"
    # wind speed -- is also available, as the W_bg denominator of the
    # percent-modulation diagnostic below (module docstring, part 6).
    wind_speed_2d = np.sqrt(u_2d**2 + v_2d**2)
    wind_speed_fitted_2d, wind_speed_anom_2d = m.fit_seasonal_trend(
        wind_time, wind_speed_2d, m.REFERENCE_START, m.REFERENCE_END
    )

    print("Computing SST climatology by calendar month (for locating each threshold's isotherm)...")
    sst_clim_by_month = compute_sst_climatology_by_month(sst_time, sst_2d)
    sst_anom_2d = None
    if OUTCROP_MODE == "climatology_plus_pattern":
        print(f"OUTCROP_MODE = {OUTCROP_MODE}: isotherm band cut from climatological SST "
              f"{OUTCROP_PATTERN_SIGMA:+g}σ x the static SST regression pattern (same predictor/months as the wind map)")
        # SST anomaly exactly as the main script's step 1 (seasonal cycle + reference-period trend removed)
        _, sst_anom_2d = m.fit_seasonal_trend(sst_time, sst_2d, m.REFERENCE_START, m.REFERENCE_END)
    elif OUTCROP_MODE != "climatology":
        sys.exit(f"OUTCROP_MODE must be 'climatology_plus_pattern' or 'climatology', got {OUTCROP_MODE!r}")
    wind_speed_clim_by_month = compute_wind_speed_climatology_by_month(wind_time, wind_speed_fitted_2d)

    summary_rows = []
    global_rows = []   # one row per region/threshold: aggregate surrogate test results
    annotations_by_region: dict[str, dict[str, dict[int, str]]] = {}
    for region_code, thresholds in by_region.items():
        annotations_by_region[region_code] = {"band": {}, "pct": {}, "area": {}, "mag": {}, "sig": {}, "sigsur": {}, "conc": {}, "contrast": {}}
        lat_min, lat_max = _parse_region_lat_bounds(region_code)
        # Doesn't depend on threshold/month -- just this region's own
        # latitude band, with no isotherm restriction -- so it's computed
        # once per region and reused as the "in the region" side of the
        # in-band-vs-out-of-band concentration ratio below.
        in_region_flat = region_mask(lat_full_flat, lat_min, lat_max)
        print(f"\n=== {region_code} (latitude {lat_min}° to {lat_max}°) ===")

        for threshold, ddt_col in sorted(thresholds.items()):
            anomaly_col = ddt_col[: -len("_ddt")]
            if anomaly_col not in wwv_anomaly.columns:
                print(f"  Skipping {ddt_col}: no matching {anomaly_col!r} column in wwv_anomaly.csv")
                continue

            anomaly_series = wwv_anomaly[anomaly_col].dropna()
            anomaly_detrended = m.detrend_linear_quadratic(anomaly_series)
            anomaly_detrended_full = anomaly_detrended.reindex(wwv_anomaly.index)
            tendency_detrended = m.centered_diff(anomaly_detrended_full).dropna()
            predictor_std = (tendency_detrended - tendency_detrended.mean()) / tendency_detrended.std()

            monthly = m.regression_map_by_month(predictor_std, wind_speed_anom_2d, wind_time)
            slope_by_month = {mo: r["slope"].reshape(ny, nx) for mo, r in monthly.items()}
            pvalue_by_month = {mo: r["pvalue"].reshape(ny, nx) for mo, r in monthly.items()}

            # Static SST pattern for the SAME predictor and month windows: the SST field the
            # isotherm band is cut from is "climatology + sigma x pattern" (OUTCROP_MODE).
            sst_slope_by_month = {}
            if OUTCROP_MODE == "climatology_plus_pattern":
                sst_monthly = m.regression_map_by_month(predictor_std, sst_anom_2d, sst_time)
                sst_slope_by_month = {mo: r["slope"] for mo, r in sst_monthly.items()}

            band_mask_by_month, band_mask_flat_by_month = {}, {}
            band_rows = []
            first_summary_row = len(summary_rows)
            for month, slope_map in slope_by_month.items():
                clim = sst_clim_by_month.get(month)
                if clim is not None and OUTCROP_MODE == "climatology_plus_pattern":
                    pat = sst_slope_by_month.get(month)
                    clim = None if pat is None else clim + OUTCROP_PATTERN_SIGMA * pat
                wind_clim = wind_speed_clim_by_month.get(month)
                if clim is None or wind_clim is None:
                    continue
                mask_flat = isotherm_band_mask(clim, threshold, ISOTHERM_BAND_HALF_WIDTH_C,
                                                lat_full_flat, lat_min, lat_max)
                band_mask_flat_by_month[month] = mask_flat
                band_mask_by_month[month] = mask_flat.reshape(ny, nx)
                mean_slope, n_cells = band_average(slope_map.ravel(), mask_flat, lat_full_flat)

                # PERCENT MODULATION: the band-averaged slope against the
                # background ("climatological monthly mean") wind speed in
                # that same band -- is the tendency-associated wind change
                # large relative to the actual wind field there, not just
                # correctly signed? (module docstring, part 6)
                background_speed, _ = band_average(wind_clim, mask_flat, lat_full_flat)
                pct_modulation = 100.0 * _safe_ratio(mean_slope, background_speed)

                # CONCENTRATION RATIO: mean |slope| inside the isotherm
                # band vs. mean |slope| in the REST of this region's own
                # latitude band -- does the wind-tendency relationship
                # concentrate where the exposed threshold water actually
                # is, or is a similarly-sized signal present generically
                # across the whole region? (module docstring, part 6)
                out_of_band_flat = in_region_flat & ~mask_flat
                abs_slope_flat = np.abs(slope_map).ravel()
                mag_in_band, _ = band_average(abs_slope_flat, mask_flat, lat_full_flat)
                mag_out_of_band, _ = band_average(abs_slope_flat, out_of_band_flat, lat_full_flat)
                concentration_ratio = _safe_ratio(mag_in_band, mag_out_of_band)

                band_rows.append({
                    "month": month, "band_mean_slope": mean_slope, "n_cells": n_cells,
                    "background_wind_speed_m_s": background_speed, "pct_modulation": pct_modulation,
                    "band_mean_abs_slope_out_of_band": mag_out_of_band,
                    "concentration_ratio": concentration_ratio,
                })
                summary_rows.append({
                    "region": region_code, "threshold_C": threshold, "month": month,
                    "band_mean_wind_slope_m_s_per_sigma": mean_slope, "band_n_cells": n_cells,
                    "consistent_with_entrainment": (mean_slope < 0) if not np.isnan(mean_slope) else None,
                    "background_wind_speed_m_s": background_speed,
                    "pct_modulation_of_background_wind": pct_modulation,
                    "band_mean_abs_slope_out_of_band": mag_out_of_band,
                    "concentration_ratio": concentration_ratio,
                })
            if RUN_GLOBAL_EFFECT_TEST and band_mask_flat_by_month:
                print(f"    global-effect test: {N_SURROGATES} phase-randomized WWV-tendency surrogates "
                      "(outcrop band held fixed)...")
                null_res = surrogate_band_statistics(
                    predictor_std, wind_speed_anom_2d, wind_time, in_region_flat,
                    band_mask_flat_by_month, lat_full_flat,
                    n_surrogates=N_SURROGATES, seed=SURROGATE_SEED, chunk=SURROGATE_CHUNK,
                    area_flat=area_full_flat,
                )
                bg_by_month = {r["month"]: r["background_wind_speed_m_s"] for r in band_rows}
                per_month, agg = summarize_surrogate_statistics(null_res, bg_by_month)
                for row in summary_rows[first_summary_row:]:
                    if row["month"] in per_month.index:
                        row.update(per_month.loc[row["month"]].to_dict())
                global_rows.append({"region": region_code, "threshold_C": threshold, **agg})
                annotations_by_region[region_code]["band"][threshold] = (
                    f"Annual mean {agg['annual_band_slope']:+.4f} m/s per σ  "
                    f"(95% null {agg['annual_band_slope_null_lo']:+.4f} to {agg['annual_band_slope_null_hi']:+.4f})\n"
                    f"p (negative) {_fmt_p(agg['annual_band_slope_p_low'])},  p (two-sided) "
                    f"{_fmt_p(agg['annual_band_slope_p_two'])}\n"
                    f"{agg['n_negative_months']}/{agg['n_months']} months negative  "
                    f"(null median {agg['n_negative_months_null_median']:.0f}; p {_fmt_p(agg['n_negative_months_p_high'])})"
                )
                annotations_by_region[region_code]["pct"][threshold] = (
                    f"Annual mean {agg['annual_pct_modulation']:+.3f}% of background wind  "
                    f"(95% null {agg['annual_pct_modulation_null_lo']:+.3f} to {agg['annual_pct_modulation_null_hi']:+.3f})\n"
                    f"p (negative) {_fmt_p(agg['annual_band_slope_p_low'])},  p (two-sided) "
                    f"{_fmt_p(agg['annual_band_slope_p_two'])}\n"
                    f"{agg['n_negative_months']}/{agg['n_months']} months negative  "
                    f"(null median {agg['n_negative_months_null_median']:.0f}; p {_fmt_p(agg['n_negative_months_p_high'])})"
                )
                annotations_by_region[region_code]["area"][threshold] = (
                    f"Annual mean {agg['annual_area_integrated_wind_response']:+.4f} (m/s) x 10$^6$ km$^2$ per σ  "
                    f"(95% null {agg['annual_area_integrated_null_lo']:+.4f} to {agg['annual_area_integrated_null_hi']:+.4f})\n"
                    f"p (negative) {_fmt_p(agg['annual_area_integrated_p_low'])},  p (two-sided) "
                    f"{_fmt_p(agg['annual_area_integrated_p_two'])}\n"
                    f"mean outcrop area {agg['annual_mean_band_area_Mkm2']:.2f} x 10$^6$ km$^2$"
                )
                annotations_by_region[region_code]["mag"][threshold] = (
                    f"Annual mean |coeff.| {agg['annual_band_mean_abs_slope']:.4f}  (surrogate median "
                    f"{agg['annual_band_mean_abs_slope_null_median']:.4f}, 95% range "
                    f"{agg['annual_band_mean_abs_slope_null_lo']:.4f} to {agg['annual_band_mean_abs_slope_null_hi']:.4f})\n"
                    f"p (above chance) {_fmt_p(agg['annual_band_mean_abs_slope_p_high'])}\n"
                    f"sign coherence |mean|/mean|·| = {agg['annual_sign_coherence']:.2f}  "
                    f"(chance {agg['annual_sign_coherence_null_median']:.2f}; p {_fmt_p(agg['annual_sign_coherence_p_high'])})"
                )
                annotations_by_region[region_code]["sig"][threshold] = (
                    f"Annual mean {agg['annual_band_local_sig_fraction_pct']:.1f}% of band cells locally significant "
                    f"(nominal {100 * m.ALPHA:g}%)\n"
                    f"surrogates: median {agg['annual_band_local_sig_fraction_pct_null_median']:.1f}%, 95% range "
                    f"{agg['annual_band_local_sig_fraction_pct_null_lo']:.1f} to {agg['annual_band_local_sig_fraction_pct_null_hi']:.1f}%;  "
                    f"p (excess) {_fmt_p(agg['annual_band_local_sig_fraction_pct_p_high'])}\n"
                    f"negative-sign share: {agg['annual_band_local_sig_fraction_neg_pct']:.1f}% "
                    f"(surrogate median {agg['annual_band_local_sig_fraction_neg_pct_null_median']:.1f}%; "
                    f"p {_fmt_p(agg['annual_band_local_sig_fraction_neg_pct_p_high'])})"
                )
                annotations_by_region[region_code]["sigsur"][threshold] = (
                    f"Annual mean {agg['annual_band_local_sig_fraction_sur_pct']:.1f}% of band cells locally significant "
                    f"(chance {100 * m.ALPHA:g}%)\n"
                    f"surrogates: median {agg['annual_band_local_sig_fraction_sur_pct_null_median']:.1f}%, 95% range "
                    f"{agg['annual_band_local_sig_fraction_sur_pct_null_lo']:.1f} to {agg['annual_band_local_sig_fraction_sur_pct_null_hi']:.1f}%;  "
                    f"p (excess) {_fmt_p(agg['annual_band_local_sig_fraction_sur_pct_p_high'])}\n"
                    f"negative-sign share: {agg['annual_band_local_sig_fraction_sur_neg_pct']:.1f}% "
                    f"(surrogate median {agg['annual_band_local_sig_fraction_sur_neg_pct_null_median']:.1f}%; "
                    f"p {_fmt_p(agg['annual_band_local_sig_fraction_sur_neg_pct_p_high'])})"
                )
                annotations_by_region[region_code]["conc"][threshold] = (
                    f"Annual mean {agg['annual_concentration_ratio']:.2f};  chance level "
                    f"{agg['annual_concentration_null_median']:.2f}\n"
                    f"(95% null {agg['annual_concentration_null_lo']:.2f} to {agg['annual_concentration_null_hi']:.2f})\n"
                    f"p (more concentrated than chance) {_fmt_p(agg['annual_concentration_p_high'])}"
                )
                annotations_by_region[region_code]["contrast"][threshold] = (
                    f"Annual mean {agg['annual_contrast']:+.4f} m/s per σ  "
                    f"(95% null {agg['annual_contrast_null_lo']:+.4f} to {agg['annual_contrast_null_hi']:+.4f})\n"
                    f"p (more negative in band) {_fmt_p(agg['annual_contrast_p_low'])},  p (two-sided) "
                    f"{_fmt_p(agg['annual_contrast_p_two'])}"
                )
                print(f"      annual-mean band coeff {agg['annual_band_slope']:+.4f}: p(neg) "
                      f"{_fmt_p(agg['annual_band_slope_p_low'])}, p(2-sided) {_fmt_p(agg['annual_band_slope_p_two'])}; "
                      f"{agg['n_negative_months']}/{agg['n_months']} months negative "
                      f"(p {_fmt_p(agg['n_negative_months_p_high'])}); contrast p(neg) "
                      f"{_fmt_p(agg['annual_contrast_p_low'])}; concentration {agg['annual_concentration_ratio']:.2f} vs chance "
                      f"{agg['annual_concentration_null_median']:.2f} (p {_fmt_p(agg['annual_concentration_p_high'])})")
                print(f"      band |coeff| {agg['annual_band_mean_abs_slope']:.4f} (surrogate median "
                      f"{agg['annual_band_mean_abs_slope_null_median']:.4f}; p(above) {_fmt_p(agg['annual_band_mean_abs_slope_p_high'])}), "
                      f"sign coherence {agg['annual_sign_coherence']:.2f} (chance {agg['annual_sign_coherence_null_median']:.2f}); "
                      f"locally significant band cells {agg['annual_band_local_sig_fraction_pct']:.1f}% "
                      f"(surrogate median {agg['annual_band_local_sig_fraction_pct_null_median']:.1f}%, "
                      f"p(excess) {_fmt_p(agg['annual_band_local_sig_fraction_pct_p_high'])})")
                print(f"      surrogate-calibrated locally significant band cells "
                      f"{agg['annual_band_local_sig_fraction_sur_pct']:.1f}% (chance {100 * m.ALPHA:g}%; surrogate median "
                      f"{agg['annual_band_local_sig_fraction_sur_pct_null_median']:.1f}%, 95% up to "
                      f"{agg['annual_band_local_sig_fraction_sur_pct_null_hi']:.1f}%; p(excess) "
                      f"{_fmt_p(agg['annual_band_local_sig_fraction_sur_pct_p_high'])})")
                print(f"      area-integrated response {agg['annual_area_integrated_wind_response']:+.4f} (m/s) x 10^6 km^2 per sigma "
                      f"(outcrop {agg['annual_mean_band_area_Mkm2']:.2f} x 10^6 km^2): p(neg) "
                      f"{_fmt_p(agg['annual_area_integrated_p_low'])}, p(2-sided) {_fmt_p(agg['annual_area_integrated_p_two'])}")

            band_df = pd.DataFrame(band_rows)
            n_consistent = int((band_df["band_mean_slope"] < 0).sum())
            n_valid = int(band_df["band_mean_slope"].notna().sum())
            print(f"  {ddt_col}: isotherm band consistent with wind-driven entrainment in "
                  f"{n_consistent}/{n_valid} months")

            vmax = np.nanpercentile(np.abs(np.concatenate([s.ravel() for s in slope_by_month.values()])), 99)
            vmax = max(vmax, 1e-6)
            out_path = plot_wind_regression_by_month(
                lon, lat, slope_by_month, pvalue_by_month, band_mask_by_month,
                region_code, threshold, OUTPUT_DIR, vmax,
            )
            print(f"    wrote {out_path}")

        band_stats_by_threshold = {
            thr: pd.DataFrame([r for r in summary_rows if r["region"] == region_code and r["threshold_C"] == thr])
                .rename(columns={"band_mean_wind_slope_m_s_per_sigma": "band_mean_slope", "band_n_cells": "n_cells"})
            for thr in thresholds
        }
        ann = annotations_by_region[region_code]
        out_path = plot_band_consistency_summary(band_stats_by_threshold, region_code, OUTPUT_DIR,
                                                 annotations=ann["band"])
        print(f"  wrote {out_path}")

        out_path = plot_percent_modulation_summary(band_stats_by_threshold, region_code, OUTPUT_DIR,
                                                   annotations=ann["pct"])
        print(f"  wrote {out_path}")

        if RUN_GLOBAL_EFFECT_TEST and ann["area"]:
            out_path = plot_area_integrated_summary(band_stats_by_threshold, region_code, OUTPUT_DIR,
                                                    annotations=ann["area"])
            print(f"  wrote {out_path}")

        if RUN_GLOBAL_EFFECT_TEST and ann["mag"]:
            out_path = plot_abs_slope_summary(band_stats_by_threshold, region_code, OUTPUT_DIR,
                                              annotations=ann["mag"])
            print(f"  wrote {out_path}")
            out_path = plot_local_sig_fraction_summary(band_stats_by_threshold, region_code, OUTPUT_DIR,
                                                       annotations=ann["sig"])
            print(f"  wrote {out_path}")
            out_path = plot_local_sig_fraction_sur_summary(band_stats_by_threshold, region_code, OUTPUT_DIR,
                                                           annotations=ann["sigsur"])
            print(f"  wrote {out_path}")

        if PLOT_SPECIFICITY_DIAGNOSTICS:
            out_path = plot_concentration_ratio_summary(band_stats_by_threshold, region_code, OUTPUT_DIR,
                                                        annotations=ann["conc"])
            print(f"  wrote {out_path}")
            if RUN_GLOBAL_EFFECT_TEST and ann["contrast"]:
                out_path = plot_band_contrast_summary(band_stats_by_threshold, region_code, OUTPUT_DIR,
                                                      annotations=ann["contrast"])
                print(f"  wrote {out_path}")

    summary_df = pd.DataFrame(summary_rows)
    summary_path = OUTPUT_DIR / m.abbreviate_filename(f"era5_wind_band_consistency{_oc_file_tag()}.csv")
    summary_df.to_csv(summary_path, index=False)
    print(f"\nWrote {summary_path}")
    if global_rows:
        global_path = OUTPUT_DIR / m.abbreviate_filename(f"era5_wind_global_effect_tests{_oc_file_tag()}.csv")
        pd.DataFrame(global_rows).to_csv(global_path, index=False)
        print(f"Wrote {global_path}")


if __name__ == "__main__":
    main()
