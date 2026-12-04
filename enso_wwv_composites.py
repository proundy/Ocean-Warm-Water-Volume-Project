"""
enso_wwv_composites.py

December-centered ENSO COMPOSITES of the 90S-90N warm water volume (WWV) TENDENCY, integrated
forward and backward in time from the event's December, with BOOTSTRAP 95% CONFIDENCE INTERVALS --
plus a second composite that splits El Nino events by the DIRECTION in which their warm SST
anomalies moved (west -> east vs. east -> west).

Companion to ersst_wwv_regression_detrended_projection.py (imported below as `m`, for its paths,
ERSST loader, volcano-marker helper and filename abbreviations). Run it from the same folder:

    python enso_wwv_composites.py

WHAT IT DOES
------------
1. WWV TENDENCY.  Reads m.WWV_DIFF_CSV (the centered-difference tendency, trend NOT removed -- the
   same series the rest of the pipeline reconstructs) and picks the column for each threshold in
   THRESHOLDS_C whose region is 90S-90N (columns are named WWV_<thr>C_<region>_m3_ddt).

2. NINO 3.4 AND EVENT CLASSES.  Nino 3.4 (5S-5N, 170W-120W) is computed from the local ERSST file
   (or read from a PSL ascii file, NINO34_SOURCE). The event amplitude for year Y is the Nov-Dec-Jan
   mean (EVENT_SEASON_MONTHS) centred on December of year Y; LAG 0 IS THAT DECEMBER. Classes:
       strong El Nino  : amplitude >= +1.0 C          (STRONG_THRESHOLD)
       weak   El Nino  : +0.5 C <= amplitude < +1.0 C (WEAK_THRESHOLD)
       weak   La Nina  : -1.0 C <  amplitude <= -0.5 C
       strong La Nina  : amplitude <= -1.0 C
   Successive years can each count as an event (e.g. 1986 and 1987).

3. LAGGED TENDENCY AND ITS INTEGRAL.  For every event the tendency is extracted for lags
   -MAX_LAG_YEARS*12 ... +MAX_LAG_YEARS*12 months about its December. Then, per event:
       forward  (lag > 0):  F(L)  =  sum_{l=1..L} tendency(l)            F(0) = 0
       backward (lag < 0):  B(-L) = -sum_{l=-L..-1} tendency(l)           B(0) = 0
   so BOTH halves are "the WWV change relative to lag 0" -- V(lag) - V(0) -- and join continuously
   at (0, 0). (Backward sign: the sum of the tendency from -L up to just before 0 is V(0) - V(-L);
   it is negated so that the whole curve reads as the WWV anomaly relative to December. Set
   BACKWARD_AS_CHANGE_FROM_LAG0 = False to plot the plain, un-negated backward sum instead.)
   Units are those of the CSV tendency times one month (km^3 if the CSV is km^3/month).

4. BOOTSTRAP CONFIDENCE INTERVALS.  Events are resampled WITH REPLACEMENT (N_BOOTSTRAP draws, the
   same number of events as the class has), each draw's composite mean is recomputed at every lag,
   and the 2.5th and 97.5th percentiles give the 95% interval at each lag, separately for every
   class and threshold. For the west->east vs. east->west comparison the two groups are resampled
   independently and the interval of their DIFFERENCE is also drawn, which is the direct test of
   whether the two kinds of event behave differently. Lags with fewer than MIN_EVENTS_PER_LAG
   events that have data (events near the ends of the record lose their far lags) are left blank.
   CAVEATS: percentile-bootstrap intervals are too narrow when a class has only a handful of
   events (the number of distinct resamples is small), and events a few years apart share part of
   their +/-10-year windows, so treat the intervals as a guide, most trustworthy for the classes
   with the most members, and read them together with the per-class n printed in each legend.

5. BACKGROUND TENDENCY.  The CSV tendency still contains the long-term WWV trend, which adds a
   straight ramp to every integrated curve. BACKGROUND_MODES produces one set of composites per mode:
     "raw"          the tendency as in the CSV, trend included.
     "minus_mean"   the record-mean tendency subtracted before integrating (so a curve shows what
                    happens beyond the trend-rate drift). This removes only the LINEAR trend of WWV;
                    any curvature (quadratic trend) is left in place.
     "minus_linear" a least-squares STRAIGHT LINE in time is subtracted from the tendency (not just
                    its mean). Because the tendency is the time derivative of WWV, that removes a
                    linear + QUADRATIC trend from WWV itself -- but the quadratic is the one whose
                    derivative best fits the TENDENCY, not the one that best fits WWV.
     "detrended_wwv" the pipeline's own detrending, exactly as in the other scripts: the
                    least-squares linear + quadratic trend is fitted to the WWV ANOMALY series
                    (m.WWV_ANOMALY_CSV) with m.detrend_linear_quadratic(), and the tendency is the
                    centered difference of that detrended series (m.centered_diff()). Use this one
                    when the comparison must match the datasets earlier in the pipeline that had
                    the linear and quadratic trends removed.
   Why the modes matter: "minus_mean" leaves any curvature in the WWV trend in place, so an event
   late in the record carries a positive residual tendency and an early one a negative residual,
   and classes whose events are unevenly spread in time (e.g. strong El Ninos later than strong La
   Ninas) get offset from each other at long leads by an amount that grows with lag. If a separation
   between classes at long lead disappears in "minus_linear" / "detrended_wwv", it came from trend
   curvature acting on event timing. The original "raw" and "minus_mean" figures/CSVs are
   unchanged; each extra mode adds its own set of files.

6. WEST->EAST vs. EAST->WEST.  Two SST amplitude series are built from the tropical Pacific
   (EOF_LAT_RANGE x EOF_LON_RANGE) anomaly field. By default (ROTATION_DEG = None) the two series are the
   leading EOFs themselves, as in the earlier EOF paper: MODE 1 = EOF1, the east-Pacific mode (warm from the
   South American coast westward toward the Dateline), signed POSITIVE over the east box (Nino 3 region);
   MODE 2 = EOF2, the central-Pacific mode (warm in the central Pacific, cold in the east), signed positive
   over the central box (Nino 4 region). The run prints each mode's explained variance and mode 1's westward
   reach (for comparison with ~57% and ~7% and the Dateline in that paper; the exact percentages depend on
   the domain, period, detrending and any filtering), and es_direction_modes.png maps both patterns. Setting
   ROTATION_DEG to a number instead rotates EOFs 1 and 2 by that angle (45 gives two blob-like modes;
   a+ = (PC1+PC2)/sqrt(2), a- = (PC1-PC2)/sqrt(2), PCs in physical units, so the rotated pair is an exact
   re-expression of the first two EOFs) and then calls the mode with the more east-concentrated loading
   mode 1. (To use your own published EP/CP PCs instead, set
   EXTERNAL_PC_CSV to a csv with columns date,east,central.) For each year a windowed lag
   correlation r(k) = corr(C(t), E(t+k)) is computed in the window
   [Dec - DIRECTION_WINDOW_BEFORE, Dec + DIRECTION_WINDOW_AFTER] months, and the direction score
       DELTA = mean_{k=1..K} r(k) - mean_{k=-K..-1} r(k),      K = DIRECTION_MAX_LAG_MONTHS
   is positive when E lags C (warm anomalies appear in the central/west Pacific first and spread
   east: "W->E") and negative when E leads C (anomalies grow westward from the South American
   coast: "E->W"). DELTA is also evaluated in a sliding window through the whole record and
   plotted. El Nino events (amplitude >= EL_NINO_DIRECTION_MIN, 0.5 C) are split into W->E and
   E->W composites on the sign of DELTA (|DELTA| < DIRECTION_DEADBAND is dropped).
   KNOWN_EVENT_DIRECTIONS lists the events you named; the printed table shows whether the
   algorithm agrees with them, and EVENT_DIRECTION_OVERRIDES lets you force any label by hand.
   NOTE ON 2026: the December-centered composite needs Nov 2026 - Jan 2027 of Nino 3.4, which
   does not exist yet, so 2026 appears in the direction table (when the data allow) but is not in
   any composite.

7. COMPOSITES WITH THE POST-ERUPTION EL NINOS REMOVED.  Two El Nino events developed right after major
   tropical eruptions -- 1982 (El Chichon, 4 April 1982) and 1991 (Pinatubo, 15 June 1991) -- so
   their WWV response may mix volcanic and ENSO effects. When RUN_VOLCANO_EXCLUDED is True, every
   composite above is repeated, for every BACKGROUND_MODES entry, with those events dropped from the
   EL NINO groups only (strong/weak El Nino, and the west->east / east->west split): an El Nino
   event is dropped when its December (lag 0) falls 0 to VOLCANO_FOLLOW_MONTHS months after an
   eruption listed in VOLCANO_ERUPTIONS_FOR_EXCLUSION (1982 is 8 months after El Chichon, 1991 is 6
   after Pinatubo). La Nina composites do not change and are copied unaltered from the original
   run. The ORIGINAL calculations, files and figures are untouched; the new run adds files with
   a "_novolc" tag, the list of dropped events, and a printed summary. The bootstrap for the
   recomputed El Nino groups uses its own fixed seed (BOOTSTRAP_SEED + 101).

OUTPUTS (in OUTPUT_DIR)
-----------------------
  enso_wwv_composite_curves_<mode>.csv        mean, lo95, hi95, n per class/threshold/lag
  enso_wwv_composite_events.csv               each event's year, amplitude, class, direction
  enso_wwv_composite_summary_<mode>.csv       curve value and CI at selected lags
  figures: es_composite_nino_<mode>.png, es_composite_direction_<mode>.png,
           es_direction_diagnostic.png
  (<mode> is raw, minus_mean, minus_linear or detrended_wwv; panels are lettered (a), (b), ...)
  with the post-eruption El Ninos removed (RUN_VOLCANO_EXCLUDED), one more set per mode:
  enso_wwv_composite_curves_<mode>_novolc.csv, enso_wwv_composite_summary_<mode>_novolc.csv,
  es_composite_nino_<mode>_novolc.png, es_composite_direction_<mode>_novolc.png, and
  enso_wwv_composite_volcano_excluded_events.csv
"""
from __future__ import annotations

import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.lines import Line2D

try:
    import ersst_wwv_regression_detrended_projection as m
except Exception as exc:  # pragma: no cover - only if run outside the pipeline folder
    m = None
    print(f"NOTE: could not import ersst_wwv_regression_detrended_projection ({exc}); "
          "using local defaults for paths and no volcano markers.")

# --------------------------------------------------------------------------
# CONFIGURATION -- edit these
# --------------------------------------------------------------------------

WWV_DIFF_CSV = m.WWV_DIFF_CSV if m else Path("wwv_anomaly_centered_diff.csv")
WWV_ANOMALY_CSV = m.WWV_ANOMALY_CSV if m else Path("wwv_anomaly.csv")   # for the "detrended_wwv" mode
ERSST_LOCAL_PATH = m.ERSST_LOCAL_PATH if m else Path("sst.mnmean.nc")
OUTPUT_DIR = (m.OUTPUT_DIR / "enso_composites") if m else Path("enso_composites")

THRESHOLDS_C = (15, 20, 25, 30)
REGION_LAT_BOUNDS = (-90.0, 90.0)      # which WWV region to use (column name parsed as e.g. 90S-90N)
REGION_COLUMN_OVERRIDE: dict[int, str] = {}   # {20: "WWV_20C_90S-90N_m3_ddt"} to force a column
WWV_UNITS = "km$^3$"

# --- Nino 3.4 -------------------------------------------------------------
NINO34_SOURCE = "ersst"                 # "ersst" (computed from ERSST_LOCAL_PATH) or "psl"
NINO34_PSL_URL = "https://psl.noaa.gov/data/correlation/nina34.anom.data"
NINO34_PSL_PATH = Path("./climate_indices/nina34.anom.data")
NINO34_LAT = (-5.0, 5.0)
NINO34_LON = (190.0, 240.0)             # 170W-120W in 0-360
NINO34_CLIM_YEARS = (1991, 2020)        # monthly climatology base period (ersst source)
NINO34_TREND_REMOVAL = "none"           # "none" | "linear" | "quadratic" (fit over the full record).
                                        # "none" = plain anomalies from the base period; with it
                                        # 1960s events are biased cool by the warming trend. "linear"
                                        # gives a trend-relative index.
EVENT_SEASON_MONTHS = (11, 12, 1)       # averaged to give the event amplitude; centred on December
STRONG_THRESHOLD = 1.0
WEAK_THRESHOLD = 0.5
EL_NINO_DIRECTION_MIN = 0.5             # Nino 3.4 >= this is an El Nino for the direction split

# --- composites / bootstrap ----------------------------------------------
MAX_LAG_YEARS = 10
MIN_EVENTS_PER_LAG = 3
N_BOOTSTRAP = 5000
CI_PERCENT = 95.0
BOOTSTRAP_SEED = 20261025
BACKWARD_AS_CHANGE_FROM_LAG0 = True
BACKGROUND_MODES = ("raw", "minus_mean", "minus_linear", "detrended_wwv")
SUMMARY_LAGS_YEARS = (-5, -3, -2, -1, 1, 2, 3, 5, 10)

# --- composites with the post-eruption El Ninos removed -------------------
RUN_VOLCANO_EXCLUDED = True
VOLCANO_ERUPTIONS_FOR_EXCLUSION = {"El Chichón": "1982-04-04", "Pinatubo": "1991-06-15"}
# (add e.g. "Agung": "1963-03-17" to also drop the 1963 event)
VOLCANO_FOLLOW_MONTHS = 12      # an El Nino is removed if its December is 0..this many months after an eruption
VOLCANO_EXCLUDED_NAME = "El Niño events following El Chichón (1982) and Pinatubo (1991) removed"

# --- west->east vs east->west --------------------------------------------
EXTERNAL_PC_CSV: Path | None = None     # optional csv: date,east,central (monthly), bypasses the EOFs
EOF_LAT_RANGE = (-20.0, 20.0)
EOF_LON_RANGE = (120.0, 280.0)
EOF_START = "1958-01-01"                # ORAS5 start; also avoids sparse early ERSST
EOF_TREND_REMOVAL = "quadratic"         # per-grid-cell trend removed before the EOFs
EOF_CLIM_YEARS = (1991, 2020)
ROTATION_DEG: float | None = None       # None = use EOF1 as mode 1 and EOF2 as mode 2 (unrotated, as in the
                                        # earlier EOF paper: mode 1 east-Pacific, mode 2 central-warm/east-cold
                                        # dipole). A number rotates EOFs 1-2 by that angle in degrees instead
                                        # (45 gives the two 'pure' blob-like modes) and the east/central
                                        # assignment is then made from the loadings.
# Mode 1 = EAST-Pacific mode, signed positive over EAST_BOX; mode 2 = CENTRAL-Pacific mode, signed
# positive over CENTRAL_BOX (equatorial band |lat| <= EOF_BOX_LAT; longitudes in 0-360 east).
EOF_BOX_LAT = 5.0
EAST_BOX_LON = (210.0, 270.0)           # 150W-90W (Nino 3)
CENTRAL_BOX_LON = (160.0, 210.0)        # 160E-150W (Nino 4)
DIRECTION_WINDOW_BEFORE = 15            # months before December
DIRECTION_WINDOW_AFTER = 3              # months after December
DIRECTION_MAX_LAG_MONTHS = 6
DIRECTION_DEADBAND = 0.0
SLIDING_WINDOW_MONTHS = 24
SERIES_SMOOTH_MONTHS = 3                # running mean applied to E and C before lag correlation
KNOWN_EVENT_DIRECTIONS = {1982: "W2E", 1997: "W2E", 2015: "W2E", 2023: "E2W", 2026: "W2E"}
EVENT_DIRECTION_OVERRIDES: dict[int, str] = {}   # {1991: "W2E"} to force a label ("W2E"/"E2W"/"ambig")

# --- appearance -----------------------------------------------------------
CLASS_COLORS = {"strong_el": "#a50f15", "weak_el": "#f08a5d", "weak_la": "#74a9cf", "strong_la": "#0b4f8a"}
CLASS_LABELS = {"strong_el": "Strong El Niño", "weak_el": "Weak El Niño",
                "weak_la": "Weak La Niña", "strong_la": "Strong La Niña"}
DIR_COLORS = {"W2E": "#7b3294", "E2W": "#1b7837"}
DIR_LABELS = {"W2E": "West → east", "E2W": "East → west"}
SURFACE = getattr(m, "CHART_SURFACE", "#fcfcfb") if m else "#fcfcfb"


# --------------------------------------------------------------------------
# Small helpers
# --------------------------------------------------------------------------

def _month_start(idx) -> pd.DatetimeIndex:
    return pd.DatetimeIndex(idx).to_period("M").to_timestamp()


def _fname(name: str) -> str:
    return m.abbreviate_filename(name) if m else name


def _letter(i: int) -> str:
    """Panel letter "(a)", "(b)", ... for panel index i."""
    return f"({chr(ord('a') + i)})"


def _month_offset_from_december(month: int) -> int:
    """Month number -> offset in months relative to December (Nov -> -1, Jan -> +1)."""
    return ((month - 12 + 6) % 12) - 6


def _running_mean(x: np.ndarray, n: int) -> np.ndarray:
    if n <= 1:
        return x.copy()
    out = np.full_like(x, np.nan, dtype=float)
    h = n // 2
    for i in range(len(x)):
        a, b = max(0, i - h), min(len(x), i + h + 1)
        seg = x[a:b]
        if np.isfinite(seg).sum() >= max(1, (b - a) // 2 + 1):
            out[i] = np.nanmean(seg)
    return out


# --------------------------------------------------------------------------
# WWV tendency
# --------------------------------------------------------------------------

def find_wwv_columns(columns, thresholds, lat_bounds=REGION_LAT_BOUNDS,
                     overrides=REGION_COLUMN_OVERRIDE) -> dict[int, str]:
    """Pick, for each threshold, the *_m3_ddt column whose region is the requested lat band."""
    pat = re.compile(r"^WWV_(\d+)C_(.+)_m3_ddt$")
    found: dict[int, str] = {}
    for col in columns:
        mt = pat.match(col)
        if not mt:
            continue
        thr, region = int(mt.group(1)), mt.group(2)
        rm = re.search(r"(\d+(?:\.\d+)?)([NSns])[-_ ]+(?:to[-_ ]+)?(\d+(?:\.\d+)?)([NSns])", region)
        if not rm:
            continue
        lo = float(rm.group(1)) * (-1 if rm.group(2).upper() == "S" else 1)
        hi = float(rm.group(3)) * (-1 if rm.group(4).upper() == "S" else 1)
        lo, hi = min(lo, hi), max(lo, hi)
        if abs(lo - lat_bounds[0]) < 1e-6 and abs(hi - lat_bounds[1]) < 1e-6:
            found[thr] = col
    for thr, col in overrides.items():
        found[thr] = col
    return {t: found[t] for t in thresholds if t in found}


def load_wwv_tendencies(csv_path: Path, thresholds=THRESHOLDS_C) -> dict[int, pd.Series]:
    df = pd.read_csv(csv_path, index_col="date", parse_dates=["date"]).sort_index()
    df.index = _month_start(df.index)
    df = df[~df.index.duplicated(keep="last")]
    cols = find_wwv_columns(df.columns, thresholds)
    missing = [t for t in thresholds if t not in cols]
    if missing:
        print(f"WARNING: no 90S-90N column for threshold(s) {missing} in {csv_path}; "
              f"available: {sorted(c for c in df.columns if c.endswith('_m3_ddt'))[:12]}...")
    if not cols:
        sys.exit("No WWV tendency columns found for the requested region/thresholds.")
    full = pd.date_range(df.index.min(), df.index.max(), freq="MS")
    out = {}
    for thr, col in cols.items():
        s = df[col].reindex(full).astype(float)
        s.name = col
        out[thr] = s
        print(f"  WWV {thr}C -> column {col}  ({s.first_valid_index():%Y-%m} to {s.last_valid_index():%Y-%m})")
    return out


def load_detrended_wwv_tendencies(tendencies: dict[int, pd.Series], anomaly_csv: Path | None = None) -> dict[int, pd.Series]:
    """Tendency of the linear+quadratic-DETRENDED WWV anomaly, built exactly as the other pipeline
    scripts do it: m.detrend_linear_quadratic() on the WWV anomaly series (least-squares line + parabola
    fitted to WWV itself), then the centered difference m.centered_diff() of the detrended series.
    Each result is returned on the same monthly grid as the matching CSV tendency. Thresholds whose
    anomaly column is missing are skipped (with a message)."""
    if m is None:
        print("NOTE: 'detrended_wwv' mode needs the main pipeline module (for detrend_linear_quadratic); skipped.")
        return {}
    path = Path(anomaly_csv or WWV_ANOMALY_CSV)
    if not path.exists():
        print(f"NOTE: {path} not found; the 'detrended_wwv' mode is skipped.")
        return {}
    an = pd.read_csv(path, index_col="date", parse_dates=["date"]).sort_index()
    an.index = _month_start(an.index)
    an = an[~an.index.duplicated(keep="last")]
    grid = pd.date_range(an.index.min(), an.index.max(), freq="MS")      # centered_diff needs a continuous monthly grid
    out: dict[int, pd.Series] = {}
    for thr, s in tendencies.items():
        col = s.name or ""
        acol = col[: -len("_ddt")] if col.endswith("_ddt") else col
        if acol not in an.columns:
            print(f"  detrended WWV {thr}C: no anomaly column {acol!r} in {path.name}; skipped")
            continue
        series = an[acol].reindex(grid).astype(float)
        series.name = acol
        detr = m.detrend_linear_quadratic(series.dropna()).reindex(grid)
        detr.name = acol
        tend = m.centered_diff(detr).reindex(s.index)
        tend.name = f"{acol}_detrended_ddt"
        out[thr] = tend
        ratio = np.nanstd(tend.to_numpy(dtype=float)) / max(np.nanstd(s.to_numpy(dtype=float)), 1e-30)
        print(f"  detrended WWV {thr}C -> {acol} detrended, centered difference "
              f"(tendency std = {ratio:.2f} x the CSV tendency's)")
    return out


# --------------------------------------------------------------------------
# SST: anomalies, Nino 3.4
# --------------------------------------------------------------------------

def monthly_anomalies(values: np.ndarray, time: pd.DatetimeIndex, clim_years: tuple[int, int]) -> np.ndarray:
    """Subtract the calendar-month mean over clim_years (axis 0 = time)."""
    out = np.array(values, dtype=float, copy=True)
    months = time.month.to_numpy()
    yrs = time.year.to_numpy()
    base = (yrs >= clim_years[0]) & (yrs <= clim_years[1])
    for mo in range(1, 13):
        sel = months == mo
        bsel = sel & base
        if not bsel.any():
            bsel = sel
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            clim = np.nanmean(values[bsel], axis=0)
        out[sel] = values[sel] - clim
    return out


def _poly_design(time: pd.DatetimeIndex, kind: str) -> np.ndarray | None:
    if kind == "none":
        return None
    t = np.asarray((time - time[0]).days / 365.25, dtype=float)
    t = (t - t.mean()) / max(t.std(), 1e-9)
    cols = [np.ones_like(t), t]
    if kind == "quadratic":
        cols.append(t * t)
    elif kind != "linear":
        raise ValueError(f"trend removal must be none/linear/quadratic, got {kind!r}")
    return np.column_stack(cols)


def remove_trend(values: np.ndarray, time: pd.DatetimeIndex, kind: str) -> np.ndarray:
    """Remove a least-squares polynomial trend along axis 0, ignoring NaNs (flattened trailing dims)."""
    design = _poly_design(time, kind)
    if design is None:
        return values
    shp = values.shape
    y = values.reshape(shp[0], -1)
    out = y.copy()
    for j in range(y.shape[1]):
        ok = np.isfinite(y[:, j])
        if ok.sum() < design.shape[1] + 2:
            continue
        coef, *_ = np.linalg.lstsq(design[ok], y[ok, j], rcond=None)
        out[:, j] = y[:, j] - design @ coef + coef[0]   # keep the mean level
    return out.reshape(shp)


def nino34_from_sst(lon, lat, time, sst) -> pd.Series:
    """Area-weighted Nino 3.4 SST anomaly from an ERSST-like (time, lat, lon) array."""
    time = _month_start(time)
    lon360 = np.mod(lon, 360.0)
    jlat = (lat >= NINO34_LAT[0]) & (lat <= NINO34_LAT[1])
    jlon = (lon360 >= NINO34_LON[0]) & (lon360 <= NINO34_LON[1])
    box = sst[:, jlat][:, :, jlon]
    w = np.cos(np.deg2rad(lat[jlat]))[None, :, None] * np.ones_like(box)
    w = np.where(np.isfinite(box), w, 0.0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        mean = np.nansum(np.where(np.isfinite(box), box, 0.0) * w, axis=(1, 2)) / np.where(
            w.sum(axis=(1, 2)) > 0, w.sum(axis=(1, 2)), np.nan)
    anom = monthly_anomalies(mean, time, NINO34_CLIM_YEARS)
    anom = remove_trend(anom, time, NINO34_TREND_REMOVAL)
    return pd.Series(anom, index=time, name="nino34")


def load_nino34(lon=None, lat=None, time=None, sst=None) -> pd.Series:
    if NINO34_SOURCE == "psl":
        s = m.load_climate_index(NINO34_PSL_PATH, NINO34_PSL_URL, "nino34")
        return s.copy()
    return nino34_from_sst(lon, lat, time, sst)


# --------------------------------------------------------------------------
# Events
# --------------------------------------------------------------------------

def event_amplitudes(nino: pd.Series, months=EVENT_SEASON_MONTHS) -> pd.Series:
    """Season-mean Nino 3.4 for each year Y, season referenced to December of year Y.
    Years with any season month missing are dropped. Index = Timestamp(Y-12-01)."""
    nino = nino.copy()
    nino.index = _month_start(nino.index)
    amps = {}
    for yr in range(nino.index.year.min(), nino.index.year.max() + 1):
        dec = pd.Timestamp(year=yr, month=12, day=1)
        vals = []
        for mo in months:
            d = dec + pd.DateOffset(months=_month_offset_from_december(mo))
            vals.append(nino.get(d, np.nan))
        if np.all(np.isfinite(vals)):
            amps[dec] = float(np.mean(vals))
    return pd.Series(amps, name="amplitude")


def classify_amplitude(a: float) -> str | None:
    if a >= STRONG_THRESHOLD:
        return "strong_el"
    if a >= WEAK_THRESHOLD:
        return "weak_el"
    if a <= -STRONG_THRESHOLD:
        return "strong_la"
    if a <= -WEAK_THRESHOLD:
        return "weak_la"
    return None


def lagged_windows(series: pd.Series, lag0_dates, max_lag_months: int) -> np.ndarray:
    """(n_events, 2*max_lag+1) array of `series` about each lag-0 date; NaN outside the record."""
    series = series.copy()
    series.index = _month_start(series.index)
    idx = series.index
    vals = series.to_numpy(dtype=float)
    lags = np.arange(-max_lag_months, max_lag_months + 1)
    out = np.full((len(lag0_dates), len(lags)), np.nan)
    for i, d in enumerate(lag0_dates):
        if d not in idx:
            continue
        p0 = idx.get_loc(d)
        pos = p0 + lags
        ok = (pos >= 0) & (pos < len(vals))
        out[i, ok] = vals[pos[ok]]
    return out


def integrate_from_lag0(tend: np.ndarray, max_lag_months: int,
                        backward_as_change: bool = BACKWARD_AS_CHANGE_FROM_LAG0) -> np.ndarray:
    """Per-event forward/backward sums of the tendency, both zero at lag 0 (see module docstring).
    NaNs propagate outward from where the data stop, so an event only contributes to a lag if it
    has data for every month between 0 and that lag. Lag-0 tendency itself is not included in either
    sum (the forward sum starts at lag +1, the backward sum ends at lag -1)."""
    n_ev, n_lag = tend.shape
    c = max_lag_months
    out = np.full((n_ev, n_lag), np.nan)
    out[:, c] = 0.0
    fwd = np.cumsum(tend[:, c + 1:], axis=1)                        # lags +1..+c
    out[:, c + 1:] = fwd
    bwd = np.cumsum(tend[:, :c][:, ::-1], axis=1)[:, ::-1]          # at lag -L: sum_{l=-L..-1}
    out[:, :c] = -bwd if backward_as_change else bwd
    return out


# --------------------------------------------------------------------------
# Bootstrap
# --------------------------------------------------------------------------

def _boot_means(X: np.ndarray, n_boot: int, rng: np.random.Generator, min_events: int,
                chunk: int = 250) -> np.ndarray:
    n = X.shape[0]
    M = np.isfinite(X)
    X0 = np.where(M, X, 0.0)
    out = np.empty((n_boot, X.shape[1]))
    for a in range(0, n_boot, chunk):
        b = min(n_boot, a + chunk)
        idx = rng.integers(0, n, size=(b - a, n))
        s = X0[idx].sum(axis=1)
        c = M[idx].sum(axis=1)
        with np.errstate(invalid="ignore", divide="ignore"):
            out[a:b] = np.where(c >= min_events, s / np.maximum(c, 1), np.nan)
    return out


def composite_with_ci(X: np.ndarray, n_boot=N_BOOTSTRAP, ci=CI_PERCENT, min_events=MIN_EVENTS_PER_LAG,
                      rng=None) -> dict:
    """Mean curve over events (rows of X) with percentile-bootstrap CI at every lag."""
    rng = rng or np.random.default_rng(BOOTSTRAP_SEED)
    n_valid = np.isfinite(X).sum(axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        mean = np.where(n_valid >= min_events, np.nanmean(np.where(np.isfinite(X), X, np.nan), axis=0), np.nan)
    lo = hi = np.full(X.shape[1], np.nan)
    if X.shape[0] >= 2:
        bm = _boot_means(X, n_boot, rng, min_events)
        q = (100 - ci) / 2
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            lo = np.nanpercentile(bm, q, axis=0)
            hi = np.nanpercentile(bm, 100 - q, axis=0)
        bad = n_valid < min_events
        lo, hi = np.where(bad, np.nan, lo), np.where(bad, np.nan, hi)
    return {"mean": mean, "lo": lo, "hi": hi, "n": n_valid, "n_events": X.shape[0]}


def difference_with_ci(XA: np.ndarray, XB: np.ndarray, n_boot=N_BOOTSTRAP, ci=CI_PERCENT,
                       min_events=MIN_EVENTS_PER_LAG, rng=None) -> dict:
    """Composite A minus composite B; groups resampled independently."""
    rng = rng or np.random.default_rng(BOOTSTRAP_SEED + 1)
    na, nb = np.isfinite(XA).sum(axis=0), np.isfinite(XB).sum(axis=0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        ma, mb = np.nanmean(XA, axis=0), np.nanmean(XB, axis=0)
    ok = (na >= min_events) & (nb >= min_events)
    mean = np.where(ok, ma - mb, np.nan)
    lo = hi = np.full(XA.shape[1], np.nan)
    if XA.shape[0] >= 2 and XB.shape[0] >= 2:
        d = _boot_means(XA, n_boot, rng, min_events) - _boot_means(XB, n_boot, rng, min_events)
        q = (100 - ci) / 2
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            lo = np.where(ok, np.nanpercentile(d, q, axis=0), np.nan)
            hi = np.where(ok, np.nanpercentile(d, 100 - q, axis=0), np.nan)
    return {"mean": mean, "lo": lo, "hi": hi}


def _mode_note(mode: str, short: bool = False) -> str:
    if mode == "raw":
        return "trend included" if short else "tendency as in the CSV, trend included"
    if mode == "minus_mean":
        return "record-mean tendency removed" if short else "record-mean tendency removed before integrating"
    if mode == "minus_linear":
        return ("linear+quadratic WWV trend removed" if short else
                "linear trend removed from the tendency (= linear+quadratic WWV trend) before integrating")
    if mode == "detrended_wwv":
        return ("WWV linear+quadratic detrended" if short else
                "linear+quadratic trend removed from the WWV anomaly, then differenced")
    return mode


def background_adjusted(tend: pd.Series, mode: str) -> pd.Series:
    if mode == "raw":
        return tend
    if mode == "minus_mean":
        return tend - np.nanmean(tend.to_numpy(dtype=float))
    if mode == "minus_linear":
        # Remove a least-squares line in time (= linear + quadratic trend of WWV itself).
        y = tend.to_numpy(dtype=float)
        t = (tend.index.year.to_numpy() + (tend.index.month.to_numpy() - 0.5) / 12.0).astype(float)
        ok = np.isfinite(y)
        if ok.sum() < 24:
            raise ValueError("not enough valid tendency months to fit a linear trend")
        tc = t - np.mean(t[ok])
        slope, intercept = np.polyfit(tc[ok], y[ok], 1)
        return tend - (intercept + slope * tc)
    raise ValueError(f"unknown background mode {mode!r}")


# --------------------------------------------------------------------------
# East-Pacific / Central-Pacific series and the direction score
# --------------------------------------------------------------------------

def pacific_eof_series(lon, lat, time, sst) -> tuple[pd.DataFrame, dict]:
    """Rotated first-two-EOF amplitude series; returns (DataFrame[east, central], info)."""
    time = _month_start(time)
    lon360 = np.mod(lon, 360.0)
    jlat = (lat >= EOF_LAT_RANGE[0]) & (lat <= EOF_LAT_RANGE[1])
    jlon = (lon360 >= EOF_LON_RANGE[0]) & (lon360 <= EOF_LON_RANGE[1])
    tsel = time >= pd.Timestamp(EOF_START)
    sub = sst[tsel][:, jlat][:, :, jlon]
    tt = time[tsel]
    la, lo = lat[jlat], lon360[jlon]
    anom = monthly_anomalies(sub, tt, EOF_CLIM_YEARS)
    good_cell = np.isfinite(anom).mean(axis=0) > 0.95
    anom = np.where(np.isfinite(anom), anom, 0.0)
    anom = remove_trend(anom, tt, EOF_TREND_REMOVAL)
    wlat = np.sqrt(np.cos(np.deg2rad(la)))[:, None] * np.ones((1, len(lo)))
    cells = good_cell.ravel()
    X = (anom * wlat[None]).reshape(len(tt), -1)[:, cells]
    X = X - X.mean(axis=0)
    U, S, Vt = np.linalg.svd(X, full_matrices=False)
    pcs = U[:, :2] * S[:2]
    pats = Vt[:2]
    th = np.deg2rad(0.0 if ROTATION_DEG is None else ROTATION_DEG)
    a_plus = np.cos(th) * pcs[:, 0] + np.sin(th) * pcs[:, 1]
    a_minus = -np.sin(th) * pcs[:, 0] + np.cos(th) * pcs[:, 1]
    p_plus = np.cos(th) * pats[0] + np.sin(th) * pats[1]
    p_minus = -np.sin(th) * pats[0] + np.cos(th) * pats[1]
    wflat = wlat.ravel()[cells]
    lat2d = (la[:, None] * np.ones((1, len(lo)))).ravel()[cells]
    lon2d = (np.ones((len(la), 1)) * lo[None, :]).ravel()[cells]
    eq = np.abs(lat2d) <= 10.0
    cosw = np.cos(np.deg2rad(lat2d))

    boxes_lat = np.abs(lat2d) <= EOF_BOX_LAT
    east_box = boxes_lat & (lon2d >= EAST_BOX_LON[0]) & (lon2d <= EAST_BOX_LON[1])
    cent_box = boxes_lat & (lon2d >= CENTRAL_BOX_LON[0]) & (lon2d <= CENTRAL_BOX_LON[1])

    def box_mean(field, box):
        return float((field[box] * cosw[box]).sum() / cosw[box].sum())

    def box_rms(field, box):
        return float(np.sqrt((field[box] ** 2 * cosw[box]).sum() / cosw[box].sum()))

    def loading(pat):
        return pat / wflat                       # undo the sqrt(cos) weighting -> loading per cell

    f_plus, f_minus = loading(p_plus), loading(p_minus)
    # Which rotated mode is the EAST-Pacific one? The one whose loading is concentrated more in the east
    # box than in the central box (sign-independent, so EOF sign conventions cannot affect the choice).
    contrast = lambda f: box_rms(f, east_box) - box_rms(f, cent_box)
    if ROTATION_DEG is None:
        (a_e, f_e), (a_c, f_c) = (a_plus, f_plus), (a_minus, f_minus)   # mode 1 = EOF1, mode 2 = EOF2
    elif contrast(f_plus) >= contrast(f_minus):
        (a_e, f_e), (a_c, f_c) = (a_plus, f_plus), (a_minus, f_minus)
    else:
        (a_e, f_e), (a_c, f_c) = (a_minus, f_minus), (a_plus, f_plus)
    # Sign convention (MODE 1 = east Pacific, positive there; MODE 2 = central Pacific, positive there):
    sg_e = 1.0 if box_mean(f_e, east_box) >= 0 else -1.0
    sg_c = 1.0 if box_mean(f_c, cent_box) >= 0 else -1.0
    a_e, f_e = a_e * sg_e, f_e * sg_e
    a_c, f_c = a_c * sg_c, f_c * sg_c

    def centroid(f):
        pos = np.clip(f, 0, None) * cosw * eq
        return float((pos * lon2d).sum() / pos.sum()) if pos.sum() > 0 else np.nan

    ce, cc = centroid(f_e), centroid(f_c)
    var = (S ** 2) / (S ** 2).sum()
    # explained variance of each reported mode (exact EOF fractions when unrotated; for a rotated pair
    # the variance of the amplitude series as a share of the total)
    tot = float((X ** 2).sum())
    var_modes = np.array([float((a_e ** 2).sum()), float((a_c ** 2).sum())]) / tot
    # westward reach of mode 1 along the equator: westernmost longitude where the equatorial-band mean
    # loading is at least 25% of its maximum
    band = boxes_lat
    prof = np.array([f_e[band & (lon2d == lv)].mean() if (band & (lon2d == lv)).any() else np.nan for lv in lo])
    pmax = np.nanmax(prof)
    west_reach = float(lo[np.where(prof >= 0.25 * pmax)[0].min()]) if pmax > 0 else np.nan

    def to_grid(f):
        g = np.full(len(la) * len(lo), np.nan)
        g[cells] = f
        return g.reshape(len(la), len(lo))

    info = {"east_centroid_lon": ce, "central_centroid_lon": cc, "eof_variance_fraction": var[:2], "mode_variance_fraction": var_modes,
            "mode1_west_reach_lon": west_reach,
            "lat": la, "lon": lo, "east_pattern": to_grid(f_e), "central_pattern": to_grid(f_c),
            "east_in_east_box": box_mean(f_e, east_box), "central_in_central_box": box_mean(f_c, cent_box),
            "east_in_central_box": box_mean(f_e, cent_box), "central_in_east_box": box_mean(f_c, east_box)}
    if not (np.isfinite(ce) and np.isfinite(cc)) or ce - cc < 10.0:
        print(f"WARNING: the two rotated modes' warm centroids are {ce:.0f}E and {cc:.0f}E -- they may not "
              "separate east- from central-Pacific structure; inspect es_direction_modes.png (or set "
              "EXTERNAL_PC_CSV / ROTATION_DEG).")
    return pd.DataFrame({"east": a_e, "central": a_c}, index=tt), info


def load_external_pcs(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, index_col=0, parse_dates=True)
    df.index = _month_start(df.index)
    return df[["east", "central"]].astype(float)


def lag_corr_asymmetry(east: np.ndarray, central: np.ndarray, max_lag: int) -> float:
    """DELTA = mean_{k=1..K} r(k) - mean_{k=-K..-1} r(k), r(k)=corr(central(t), east(t+k)) over the
    overlapping samples of one window. Positive: east lags central (west -> east)."""
    rs_pos, rs_neg = [], []
    n = len(east)
    for k in range(1, max_lag + 1):
        for sign, bucket in ((1, rs_pos), (-1, rs_neg)):
            kk = sign * k
            a = central[max(0, -kk): n - max(0, kk)]
            b = east[max(0, kk): n - max(0, -kk)]
            ok = np.isfinite(a) & np.isfinite(b)
            if ok.sum() >= 6 and a[ok].std() > 0 and b[ok].std() > 0:
                bucket.append(np.corrcoef(a[ok], b[ok])[0, 1])
    if not rs_pos or not rs_neg:
        return np.nan
    return float(np.mean(rs_pos) - np.mean(rs_neg))


def direction_score_for_year(pcs: pd.DataFrame, year: int, before=DIRECTION_WINDOW_BEFORE,
                             after=DIRECTION_WINDOW_AFTER, max_lag=DIRECTION_MAX_LAG_MONTHS) -> float:
    dec = pd.Timestamp(year=year, month=12, day=1)
    win = pcs.loc[dec - pd.DateOffset(months=before): dec + pd.DateOffset(months=after)]
    if len(win) < 2 * max_lag:
        return np.nan
    return lag_corr_asymmetry(win["east"].to_numpy(), win["central"].to_numpy(), max_lag)


def sliding_direction_score(pcs: pd.DataFrame, window=SLIDING_WINDOW_MONTHS,
                            max_lag=DIRECTION_MAX_LAG_MONTHS) -> pd.Series:
    e, c = pcs["east"].to_numpy(), pcs["central"].to_numpy()
    h = window // 2
    out = np.full(len(pcs), np.nan)
    for i in range(h, len(pcs) - h):
        out[i] = lag_corr_asymmetry(e[i - h: i + h + 1], c[i - h: i + h + 1], max_lag)
    return pd.Series(out, index=pcs.index, name="delta")


def direction_label(delta: float, year: int) -> str:
    if year in EVENT_DIRECTION_OVERRIDES:
        return EVENT_DIRECTION_OVERRIDES[year]
    if not np.isfinite(delta):
        return "ambig"
    if delta > DIRECTION_DEADBAND:
        return "W2E"
    if delta < -DIRECTION_DEADBAND:
        return "E2W"
    return "ambig"


# --------------------------------------------------------------------------
# Plotting
# --------------------------------------------------------------------------

def _style(ax):
    ax.set_facecolor(SURFACE)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(True, color="#888888", alpha=0.22, linewidth=0.6)
    ax.axhline(0, color="#444444", alpha=0.6, linewidth=0.8)
    ax.axvline(0, color="#444444", alpha=0.6, linewidth=0.8, linestyle="--")


def _plot_curve(ax, lags_yr, res, color, label, lw=1.8):
    """Mean curve with CI shading. The line is solid where every event in the group has data and
    dashed where some events have run off the end of the record (the curve's membership changes there)."""
    if not np.isfinite(res["mean"]).any():
        ax.plot([], [], color=color, linewidth=lw, label=f"{label} -- too few events to draw")
        return
    ax.fill_between(lags_yr, res["lo"], res["hi"], color=color, alpha=0.20, linewidth=0)
    full = res["n"] >= res["n_events"]
    ax.plot(lags_yr, np.where(full, res["mean"], np.nan), color=color, linewidth=lw, label=label)
    if (~full & np.isfinite(res["mean"])).any():
        # dashed overlay (include the neighbouring solid point so the line stays continuous)
        part = ~full
        part = part | np.roll(part, 1) | np.roll(part, -1)
        ax.plot(lags_yr, np.where(part, res["mean"], np.nan), color=color, linewidth=lw * 0.8, linestyle=(0, (3, 2)))


def _lag_axis(ax, max_lag_years):
    ax.set_xlim(-max_lag_years, max_lag_years)
    ax.set_xticks(np.arange(-max_lag_years, max_lag_years + 1, 2))


def plot_nino_composites(curves: dict, thresholds, mode: str, path: Path, max_lag_years: int, tag: str = ""):
    lags = np.arange(-max_lag_years * 12, max_lag_years * 12 + 1) / 12.0
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.2), sharex=True, facecolor=SURFACE)
    for i_panel, (ax, thr) in enumerate(zip(axes.ravel(), thresholds)):
        _style(ax)
        for cls in ("strong_el", "weak_el", "weak_la", "strong_la"):
            res = curves.get((thr, cls))
            if res is None:
                continue
            nmin = int(np.nanmin(res["n"][np.isfinite(res["mean"])])) if np.isfinite(res["mean"]).any() else 0
            _plot_curve(ax, lags, res, CLASS_COLORS[cls],
                        f"{CLASS_LABELS[cls]} (n={res['n_events']}; {nmin} at the far lags)")
        ax.set_title(f"{_letter(i_panel)} WWV above {thr}°C, 90°S–90°N", fontsize=11, loc="left")
        ax.set_ylabel(f"Integrated tendency from December ({WWV_UNITS})")
        _lag_axis(ax, max_lag_years)
        ax.legend(fontsize=7.5, frameon=True, framealpha=0.8, facecolor=SURFACE, edgecolor="none", loc="best")
    for ax in axes[-1]:
        ax.set_xlabel("Lag from December of the event year (years)")
    fig.text(0.985, 0.005, "dashed: some events have no data at that lag", ha="right", va="bottom", fontsize=7.5, color="#555555")
    note = _mode_note(mode)
    fig.suptitle(f"ENSO composites of integrated WWV tendency; shading = {CI_PERCENT:.0f}% bootstrap CI\n{note}"
                 + (f"\n{tag}" if tag else ""), fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.94 if not tag else 0.935))
    fig.savefig(path, dpi=150, facecolor=SURFACE)
    plt.close(fig)


def plot_direction_composites(curves: dict, diffs: dict, thresholds, mode: str, path: Path, max_lag_years: int,
                              tag: str = ""):
    lags = np.arange(-max_lag_years * 12, max_lag_years * 12 + 1) / 12.0
    fig, axes = plt.subplots(len(thresholds), 2, figsize=(12.5, 2.9 * len(thresholds)),
                             sharex=True, facecolor=SURFACE)
    axes = np.atleast_2d(axes)
    for r, thr in enumerate(thresholds):
        ax, axd = axes[r]
        _style(ax)
        _style(axd)
        for d in ("W2E", "E2W"):
            res = curves.get((thr, d))
            if res is not None:
                _plot_curve(ax, lags, res, DIR_COLORS[d], f"{DIR_LABELS[d]} (n={res['n_events']})")
        df = diffs.get(thr)
        if df is not None:
            axd.fill_between(lags, df["lo"], df["hi"], color="#555555", alpha=0.22, linewidth=0)
            axd.plot(lags, df["mean"], color="#222222", linewidth=1.8)
        axd.set_title(f"{_letter(2 * r + 1)} {thr}°C: W→E minus E→W (with {CI_PERCENT:.0f}% CI)", fontsize=10, loc="left")
        ax.set_title(f"{_letter(2 * r)} WWV above {thr}°C, 90°S–90°N, El Niño ≥ {EL_NINO_DIRECTION_MIN} °C",
                     fontsize=10, loc="left")
        ax.set_ylabel(f"Integrated tendency ({WWV_UNITS})")
        ax.legend(fontsize=8, frameon=True, framealpha=0.8, facecolor=SURFACE, edgecolor="none", loc="best")
        _lag_axis(ax, max_lag_years)
        _lag_axis(axd, max_lag_years)
    for ax in axes[-1]:
        ax.set_xlabel("Lag from December of the event year (years)")
    fig.text(0.985, 0.003, "dashed: some events have no data at that lag", ha="right", va="bottom", fontsize=7.5, color="#555555")
    fig.suptitle(f"El Niño events by direction of SST anomaly movement ({_mode_note(mode, short=True)})"
                 + (f"\n{tag}" if tag else ""), fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.97 if not tag else 0.94))
    fig.savefig(path, dpi=150, facecolor=SURFACE)
    plt.close(fig)


def plot_direction_diagnostic(nino: pd.Series, sliding: pd.Series, events: pd.DataFrame, path: Path):
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(13, 6.5), sharex=True, facecolor=SURFACE)
    for ax in (a1, a2):
        ax.set_facecolor(SURFACE)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.grid(True, color="#888888", alpha=0.22, linewidth=0.6)
    a1.plot(nino.index, nino.values, color="#444444", linewidth=1.0)
    a1.axhline(0, color="#444444", alpha=0.6, linewidth=0.8)
    for thr in (WEAK_THRESHOLD, STRONG_THRESHOLD):
        a1.axhline(thr, color="#cc4444", alpha=0.35, linewidth=0.7, linestyle=":")
    for _, row in events.iterrows():
        if row.get("direction") in DIR_COLORS:
            a1.plot(row["date"], row["amplitude"], "o", color=DIR_COLORS[row["direction"]], ms=6)
            a1.text(row["date"], row["amplitude"] + 0.12, str(int(row["year"])), fontsize=6.5,
                    ha="center", color=DIR_COLORS[row["direction"]])
    a1.set_ylabel("Niño 3.4 anomaly (°C)")
    a1.set_title("(a)", fontsize=11, loc="left")
    a2.plot(sliding.index, sliding.values, color="#222222", linewidth=1.0)
    a2.axhline(0, color="#444444", alpha=0.6, linewidth=0.8)
    a2.fill_between(sliding.index, 0, sliding.values, where=sliding.values > 0, color=DIR_COLORS["W2E"], alpha=0.25)
    a2.fill_between(sliding.index, 0, sliding.values, where=sliding.values < 0, color=DIR_COLORS["E2W"], alpha=0.25)
    a2.set_ylabel(f"Direction score Δ\n(+: west→east, −: east→west)")
    a2.set_title("(b)", fontsize=11, loc="left")
    handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=DIR_COLORS[d], ms=7, label=DIR_LABELS[d])
               for d in ("W2E", "E2W")]
    if m is not None:
        a1.set_xlim(nino.index.min(), nino.index.max())
        m.add_volcano_markers(a1)
        a2.set_xlim(a1.get_xlim())
        m.add_volcano_markers(a2, label=False)
        handles.append(m.volcano_legend_handle())
    fig.legend(handles=handles, fontsize=8, frameon=False, loc="lower center", ncol=3)
    a2.xaxis.set_major_locator(mdates.YearLocator(10))
    fig.suptitle("Direction of El Niño SST-anomaly movement from the windowed lag correlation of the "
                 "east- and central-Pacific series", fontsize=11)
    fig.tight_layout(rect=(0, 0.05, 1, 0.96))
    fig.savefig(path, dpi=150, facecolor=SURFACE)
    plt.close(fig)


def plot_eof_modes(info: dict, path: Path):
    """Loading maps of the two rotated modes (mode 1 east-Pacific, mode 2 central-Pacific)."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 3.6), facecolor=SURFACE, sharey=True)
    lon, lat = info["lon"], info["lat"]
    vmax = np.nanmax(np.abs([info["east_pattern"], info["central_pattern"]]))
    for ax, key, ttl in ((axes[0], "east_pattern", "(a) Mode 1: east Pacific (positive over 150W-90W)"),
                         (axes[1], "central_pattern", "(b) Mode 2: central Pacific (positive over 160E-150W)")):
        pc = ax.pcolormesh(lon, lat, info[key], cmap="RdBu_r", vmin=-vmax, vmax=vmax, shading="auto")
        ax.set_title(ttl, fontsize=10, loc="left")
        ax.set_xlabel("Longitude (°E)")
        ax.set_facecolor("#dddddd")
    axes[0].set_ylabel("Latitude")
    fig.colorbar(pc, ax=axes, shrink=0.85, label="loading (arbitrary units)")
    fig.savefig(path, dpi=150, facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)


# --------------------------------------------------------------------------
# Orchestration
# --------------------------------------------------------------------------

def build_event_table(nino: pd.Series, pcs: pd.DataFrame | None) -> pd.DataFrame:
    amps = event_amplitudes(nino)
    rows = []
    years = set(amps.index.year)
    if pcs is not None:
        years |= set(KNOWN_EVENT_DIRECTIONS)
    for yr in sorted(years):
        dec = pd.Timestamp(year=yr, month=12, day=1)
        amp = amps.get(dec, np.nan)
        cls = classify_amplitude(amp) if np.isfinite(amp) else None
        delta = direction_score_for_year(pcs, yr) if pcs is not None else np.nan
        el = np.isfinite(amp) and amp >= EL_NINO_DIRECTION_MIN
        direction = direction_label(delta, yr) if (el or yr in KNOWN_EVENT_DIRECTIONS) else ""
        rows.append({"year": yr, "date": dec, "amplitude": amp, "class": cls or "",
                     "delta": delta, "direction": direction,
                     "known_direction": KNOWN_EVENT_DIRECTIONS.get(yr, "")})
    return pd.DataFrame(rows)


def print_event_table(ev: pd.DataFrame):
    sel = ev[(ev["class"] != "") | (ev["known_direction"] != "")]
    print("\nEvents (amplitude = Nino 3.4 season mean centred on December; DELTA>0 west->east):")
    print(f"{'year':>5} {'amp':>6} {'class':>10} {'delta':>7} {'direction':>9} {'you said':>9}")
    agree = tot = 0
    for _, r in sel.iterrows():
        mark = ""
        if r["known_direction"]:
            tot += 1
            ok = r["direction"] == r["known_direction"]
            agree += int(ok)
            mark = "  ok" if ok else "  <-- differs"
        amp = f"{r['amplitude']:6.2f}" if np.isfinite(r["amplitude"]) else "   n/a"
        dl = f"{r['delta']:7.2f}" if np.isfinite(r["delta"]) else "    n/a"
        print(f"{int(r['year']):>5} {amp} {r['class']:>10} {dl} {r['direction']:>9} {r['known_direction']:>9}{mark}")
    if tot:
        print(f"Direction labels agree with KNOWN_EVENT_DIRECTIONS for {agree} of {tot} events.")


def run_composites(tendencies: dict[int, pd.Series], events: pd.DataFrame, out_dir: Path,
                   max_lag_years=MAX_LAG_YEARS, n_boot=N_BOOTSTRAP, modes=BACKGROUND_MODES,
                   thresholds=None, make_figs=True, detrended_tendencies: dict[int, pd.Series] | None = None):
    thresholds = thresholds or sorted(tendencies)
    c = max_lag_years * 12
    lags_m = np.arange(-c, c + 1)
    dated = events[events["date"].notna()]
    groups_nino = {cls: dated[dated["class"] == cls] for cls in CLASS_COLORS}
    el = dated[np.isfinite(dated["amplitude"]) & (dated["amplitude"] >= EL_NINO_DIRECTION_MIN)]
    groups_dir = {d: el[el["direction"] == d] for d in ("W2E", "E2W")}
    results = {}
    for mode in modes:
        if mode == "detrended_wwv" and not detrended_tendencies:
            print("  skipping mode 'detrended_wwv': no detrended tendencies available (see message above)")
            continue
        rng = np.random.default_rng(BOOTSTRAP_SEED)
        curves_n, curves_d, diffs = {}, {}, {}
        rows = []
        thr_mode = [t for t in thresholds if mode != "detrended_wwv" or t in detrended_tendencies]
        for thr in thr_mode:
            tend = (detrended_tendencies[thr] if mode == "detrended_wwv"
                    else background_adjusted(tendencies[thr], mode))
            integ = {}
            for key, grp in list(groups_nino.items()) + list(groups_dir.items()):
                if len(grp) == 0:
                    continue
                T = lagged_windows(tend, list(grp["date"]), c)
                keep = np.isfinite(T).any(axis=1)          # events entirely outside the record drop out
                X = integrate_from_lag0(T[keep], c)
                integ[key] = X
                res = composite_with_ci(X, n_boot=n_boot, rng=rng)
                (curves_n if key in groups_nino else curves_d)[(thr, key)] = res
                for i, lg in enumerate(lags_m):
                    rows.append({"threshold_C": thr, "group": key, "lag_months": int(lg), "mean": res["mean"][i],
                                 "lo": res["lo"][i], "hi": res["hi"][i], "n": int(res["n"][i])})
            if "W2E" in integ and "E2W" in integ:
                diffs[thr] = difference_with_ci(integ["W2E"], integ["E2W"], n_boot=n_boot, rng=rng)
        curves_d_all = dict(curves_d)
        df = pd.DataFrame(rows)
        out_dir.mkdir(parents=True, exist_ok=True)
        df.to_csv(out_dir / _fname(f"enso_wwv_composite_curves_{mode}.csv"), index=False)
        summ = df[df["lag_months"].isin([12 * y for y in SUMMARY_LAGS_YEARS])].copy()
        summ["excludes_zero"] = (summ["lo"] > 0) | (summ["hi"] < 0)
        summ.to_csv(out_dir / _fname(f"enso_wwv_composite_summary_{mode}.csv"), index=False)
        if make_figs:
            plot_nino_composites(curves_n, thr_mode, mode, out_dir / _fname(f"es_composite_nino_{mode}.png"), max_lag_years)
            if groups_dir["W2E"].shape[0] and groups_dir["E2W"].shape[0]:
                plot_direction_composites(curves_d_all, diffs, thr_mode, mode,
                                          out_dir / _fname(f"es_composite_direction_{mode}.png"), max_lag_years)
        results[mode] = {"nino": curves_n, "direction": curves_d_all, "diff": diffs, "table": df, "summary": summ}
    return results


def volcano_following_el_nino_years(events: pd.DataFrame, eruptions: dict | None = None,
                                    follow_months: int = VOLCANO_FOLLOW_MONTHS) -> pd.DataFrame:
    """El Nino events (amplitude >= EL_NINO_DIRECTION_MIN) whose December falls 0..follow_months months
    after an eruption. Returns a table (year, amplitude, class, direction, eruption, months_after)."""
    eruptions = VOLCANO_ERUPTIONS_FOR_EXCLUSION if eruptions is None else eruptions
    rows = []
    for _, r in events.iterrows():
        if not (np.isfinite(r["amplitude"]) and r["amplitude"] >= EL_NINO_DIRECTION_MIN):
            continue
        dec = pd.Timestamp(r["date"])
        for name, d in eruptions.items():
            d = pd.Timestamp(d)
            months_after = (dec.year - d.year) * 12 + (dec.month - d.month) + (0 - (d.day - 1) / 30.0)
            if 0.0 <= months_after <= follow_months:
                rows.append({"year": int(r["year"]), "amplitude": float(r["amplitude"]), "class": r["class"],
                             "direction": r["direction"], "eruption": name, "eruption_date": d.date().isoformat(),
                             "months_after": round(months_after, 1)})
    return pd.DataFrame(rows, columns=["year", "amplitude", "class", "direction", "eruption",
                                       "eruption_date", "months_after"])


def run_volcano_excluded(tendencies: dict[int, pd.Series], events: pd.DataFrame, original: dict,
                         excluded_years, out_dir: Path, max_lag_years=MAX_LAG_YEARS, n_boot=N_BOOTSTRAP,
                         detrended_tendencies: dict[int, pd.Series] | None = None, make_figs=True) -> dict:
    """Repeat the El Nino composites (classes and west->east / east->west groups) without the events in
    `excluded_years`, for every background mode already present in `original` (the output of
    run_composites). La Nina curves are copied unchanged from `original`; nothing in `original` is
    modified. Writes the *_novolc CSVs and figures."""
    c = max_lag_years * 12
    lags_m = np.arange(-c, c + 1)
    ev = events.copy()
    drop = ev["year"].isin(list(excluded_years)) & np.isfinite(ev["amplitude"]) & (ev["amplitude"] >= EL_NINO_DIRECTION_MIN)
    ev.loc[drop, "class"] = ""
    ev.loc[drop, "direction"] = ""
    dated = ev[ev["date"].notna()]
    el = dated[np.isfinite(dated["amplitude"]) & (dated["amplitude"] >= EL_NINO_DIRECTION_MIN)]
    groups_el = {cls: dated[dated["class"] == cls] for cls in ("strong_el", "weak_el")}
    groups_dir = {d: el[el["direction"] == d] for d in ("W2E", "E2W")}
    results = {}
    for mode, orig in original.items():
        rng = np.random.default_rng(BOOTSTRAP_SEED + 101)
        curves_n = {k: v for k, v in orig["nino"].items() if k[1] in ("weak_la", "strong_la")}
        curves_d, diffs = {}, {}
        thr_mode = sorted({k[0] for k in orig["nino"]})
        for thr in thr_mode:
            tend = (detrended_tendencies[thr] if mode == "detrended_wwv"
                    else background_adjusted(tendencies[thr], mode))
            integ = {}
            for key, grp in list(groups_el.items()) + list(groups_dir.items()):
                if len(grp) == 0:
                    continue
                T = lagged_windows(tend, list(grp["date"]), c)
                keep = np.isfinite(T).any(axis=1)
                X = integrate_from_lag0(T[keep], c)
                integ[key] = X
                res = composite_with_ci(X, n_boot=n_boot, rng=rng)
                (curves_n if key in groups_el else curves_d)[(thr, key)] = res
            if "W2E" in integ and "E2W" in integ:
                diffs[thr] = difference_with_ci(integ["W2E"], integ["E2W"], n_boot=n_boot, rng=rng)
        rows = []
        for (thr, key), res in list(curves_n.items()) + list(curves_d.items()):
            for i, lg in enumerate(lags_m):
                rows.append({"threshold_C": thr, "group": key, "lag_months": int(lg), "mean": res["mean"][i],
                             "lo": res["lo"][i], "hi": res["hi"][i], "n": int(res["n"][i])})
        df = pd.DataFrame(rows)
        df.to_csv(out_dir / _fname(f"enso_wwv_composite_curves_{mode}_novolc.csv"), index=False)
        summ = df[df["lag_months"].isin([12 * y for y in SUMMARY_LAGS_YEARS])].copy()
        summ["excludes_zero"] = (summ["lo"] > 0) | (summ["hi"] < 0)
        summ.to_csv(out_dir / _fname(f"enso_wwv_composite_summary_{mode}_novolc.csv"), index=False)
        if make_figs:
            plot_nino_composites(curves_n, thr_mode, mode, out_dir / _fname(f"es_composite_nino_{mode}_novolc.png"),
                                 max_lag_years, tag=VOLCANO_EXCLUDED_NAME)
            if groups_dir["W2E"].shape[0] and groups_dir["E2W"].shape[0]:
                plot_direction_composites(curves_d, diffs, thr_mode, mode,
                                          out_dir / _fname(f"es_composite_direction_{mode}_novolc.png"),
                                          max_lag_years, tag=VOLCANO_EXCLUDED_NAME)
        results[mode] = {"nino": curves_n, "direction": curves_d, "diff": diffs, "table": df, "summary": summ}
    return results


def print_summary(results: dict, mode: str, label: str = ""):
    summ = results[mode]["summary"]
    print(f"\nSelected-lag summary ({mode}{label}): mean [95% CI]; * = CI excludes zero")
    for (thr, grp), g in summ.groupby(["threshold_C", "group"]):
        parts = []
        for _, r in g.sort_values("lag_months").iterrows():
            if np.isfinite(r["mean"]):
                parts.append(f"{r['lag_months'] / 12:+.0f}y {r['mean']:.0f}[{r['lo']:.0f},{r['hi']:.0f}]{'*' if r['excludes_zero'] else ''}")
        print(f"  {thr}C {grp:>9}: " + "  ".join(parts))


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    print(f"Loading WWV tendency from {WWV_DIFF_CSV} ...")
    tendencies = load_wwv_tendencies(WWV_DIFF_CSV)
    detrended_tendencies = {}
    if "detrended_wwv" in BACKGROUND_MODES:
        print(f"Building the linear+quadratic-detrended WWV tendency from {WWV_ANOMALY_CSV} ...")
        detrended_tendencies = load_detrended_wwv_tendencies(tendencies)
    lon = lat = time = sst = None
    need_sst = NINO34_SOURCE == "ersst" or EXTERNAL_PC_CSV is None
    if need_sst:
        print(f"Loading ERSST from {ERSST_LOCAL_PATH} ...")
        lon, lat, time, sst = m.load_ersst(ERSST_LOCAL_PATH)
    nino = load_nino34(lon, lat, time, sst)
    if EXTERNAL_PC_CSV is not None:
        pcs = load_external_pcs(EXTERNAL_PC_CSV)
    else:
        pcs, info = pacific_eof_series(lon, lat, time, sst)
        print(f"mode 1 / mode 2 explain {100 * info['mode_variance_fraction'][0]:.0f}% / {100 * info['mode_variance_fraction'][1]:.0f}% of the "
              f"tropical Pacific SST variance (EOF1+EOF2 together {100 * info['eof_variance_fraction'].sum():.0f}%); mode 1 reaches west to "
              f"{info['mode1_west_reach_lon']:.0f}E along the equator; "
              f"warm centroids: mode 1 (east) {info['east_centroid_lon']:.0f}E, mode 2 (central) {info['central_centroid_lon']:.0f}E; "
              f"mean loading of mode 1 over the east box {info['east_in_east_box']:+.2f} (central box {info['east_in_central_box']:+.2f}), "
              f"mode 2 over the central box {info['central_in_central_box']:+.2f} (east box {info['central_in_east_box']:+.2f})")
        plot_eof_modes(info, OUTPUT_DIR / _fname("es_direction_modes.png"))
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    pcs = pcs.copy()
    for col in ("east", "central"):
        pcs[col] = _running_mean(pcs[col].to_numpy(), SERIES_SMOOTH_MONTHS)
    events = build_event_table(nino, pcs)
    print_event_table(events)
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    events.drop(columns=[]).to_csv(OUTPUT_DIR / _fname("enso_wwv_composite_events.csv"), index=False)
    sliding = sliding_direction_score(pcs)
    plot_direction_diagnostic(nino, sliding, events, OUTPUT_DIR / _fname("es_direction_diagnostic.png"))
    wlo = min(s.first_valid_index() for s in tendencies.values())
    print(f"\nWWV tendency record starts {wlo:%Y-%m}; events with no usable window are skipped automatically.")
    results = run_composites(tendencies, events, OUTPUT_DIR, detrended_tendencies=detrended_tendencies)
    for mode in results:
        print_summary(results, mode)
    if RUN_VOLCANO_EXCLUDED:
        removed = volcano_following_el_nino_years(events)
        if removed.empty:
            print("\nVolcano-excluded composites: no El Nino event follows a listed eruption; nothing to remove.")
        else:
            print("\nEl Nino events removed from the volcano-excluded composites "
                  f"(December within {VOLCANO_FOLLOW_MONTHS} months after the eruption):")
            print(removed.to_string(index=False))
            removed.to_csv(OUTPUT_DIR / _fname("enso_wwv_composite_volcano_excluded_events.csv"), index=False)
            results_nv = run_volcano_excluded(tendencies, events, results, removed["year"].unique(), OUTPUT_DIR,
                                              detrended_tendencies=detrended_tendencies)
            for mode in results_nv:
                print_summary(results_nv, mode, label=", post-eruption El Ninos removed")
    print(f"\nWrote figures and CSVs to {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
