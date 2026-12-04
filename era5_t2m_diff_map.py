#!/usr/bin/env python3
"""
ERA5 monthly-mean 2 m temperature: month-by-month mean difference
(2010-2025) minus (1960-1975), mapped over 30S-30N with a 0.25 C contour interval.

Reads the file as downloaded from the Copernicus Climate Data Store, handling
both the new CDS format (dims valid_time/latitude/longitude, var t2m) and the
legacy format (dim time, optional expver dimension for ERA5T).

Usage:
    python3 era5_t2m_diff_map.py
    python3 era5_t2m_diff_map.py --file /roundylab_rit/roundy/era5/Tmonthly.nc --outdir ./figs
    python3 era5_t2m_diff_map.py --vmax 2.0      # fix colour range (+/- 2 C)

Outputs (in --outdir):
    era5_t2m_diff_monthly_2010-2025_minus_1960-1975.png   12-panel figure (Jan-Dec)
    era5_t2m_diff_annual_2010-2025_minus_1960-1975.png    annual-mean difference
    era5_t2m_diff_monthly_2010-2025_minus_1960-1975.nc    the difference field
"""
import argparse
import calendar
import os
import warnings

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

try:
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature
    from cartopy.util import add_cyclic_point
    HAVE_CARTOPY = True
except ImportError:
    HAVE_CARTOPY = False

DEFAULT_FILE = "/roundylab_rit/roundy/era5/Tmonthly.nc"
LATE = (2010, 2025)
EARLY = (1960, 1975)
LAT_S, LAT_N = -30.0, 30.0
CINT = 0.25  # contour interval, deg C


# ----------------------------------------------------------------------------
# Data loading
# ----------------------------------------------------------------------------
def _pick(names, candidates, what):
    for c in candidates:
        if c in names:
            return c
    raise KeyError(f"Could not find {what} among {list(names)}")


def load_difference(path, late=LATE, early=EARLY):
    """Return (diff[12, lat, lon] in C, lat, lon, info) for late-minus-early."""
    import xarray as xr

    ds = xr.open_dataset(path)
    var = "t2m" if "t2m" in ds.data_vars else _pick(
        ds.data_vars, ["2t", "T2M", "tas", "VAR_2T"], "2 m temperature variable")
    da = ds[var]

    tname = _pick(da.dims, ["valid_time", "time"], "time dimension")
    latn = _pick(da.dims, ["latitude", "lat"], "latitude dimension")
    lonn = _pick(da.dims, ["longitude", "lon"], "longitude dimension")

    # Legacy CDS files mixing ERA5 and ERA5T carry an 'expver' dimension where
    # only one expver is non-missing at each time -> collapse it.
    if "expver" in da.dims:
        da = da.max("expver", skipna=True)
    # Ensemble 'number' dim of length 1 (new CDS format), or any other singleton
    for d in list(da.dims):
        if d not in (tname, latn, lonn) and da.sizes[d] == 1:
            da = da.squeeze(d, drop=True)

    # Subset tropics (latitude is usually descending in ERA5 files)
    lat = da[latn]
    if lat[0] > lat[-1]:
        da = da.sel({latn: slice(LAT_N, LAT_S)})
    else:
        da = da.sel({latn: slice(LAT_S, LAT_N)})

    def clim(y0, y1):
        sub = da.sel({tname: slice(f"{y0}-01-01", f"{y1}-12-31")})
        counts = sub[tname].dt.month.to_series().value_counts().sort_index()
        nyears = y1 - y0 + 1
        short = counts[counts < nyears]
        if len(counts) < 12 or len(short):
            warnings.warn(
                f"Period {y0}-{y1}: not all months have {nyears} years of data "
                f"(counts by month: {counts.to_dict()}). Using what is available.")
        return sub.groupby(f"{tname}.month").mean(tname).load(), counts

    late_c, late_n = clim(*late)
    early_c, early_n = clim(*early)
    diff = (late_c - early_c)  # K difference == C difference

    info = dict(var=var, late_counts=late_n.to_dict(), early_counts=early_n.to_dict(),
                units=da.attrs.get("units", "K"))
    diff = diff.transpose("month", latn, lonn)
    return (diff.values.astype("float64"), diff[latn].values, diff[lonn].values,
            info, diff.rename({latn: "latitude", lonn: "longitude"}))


# ----------------------------------------------------------------------------
# Plotting
# ----------------------------------------------------------------------------
def choose_levels(diff, vmax=None):
    if vmax is None:
        v = np.nanpercentile(np.abs(diff), 99.5)
        vmax = max(CINT, np.ceil(v / CINT) * CINT)
    vmax = np.ceil(vmax / CINT) * CINT
    levels = np.arange(-vmax, vmax + CINT / 2, CINT)
    return levels


def _ticks(levels):
    """Colour-bar ticks on multiples of 0.5 C (always includes 0)."""
    step = 0.5 if len(levels) <= 25 else 1.0
    return levels[np.isclose(np.mod(levels + 1e-9, step), 0, atol=1e-6)]


def _draw_panel(ax, lon, lat, field, levels, cmap, lines=True):
    kw = {}
    if HAVE_CARTOPY:
        kw["transform"] = ccrs.PlateCarree()
    cf = ax.contourf(lon, lat, field, levels=levels, cmap=cmap, extend="both", **kw)
    if lines:
        nz = levels[np.abs(levels) > 1e-9]
        ax.contour(lon, lat, field, levels=nz, colors="k",
                   linewidths=0.2, alpha=0.5, **kw)
        ax.contour(lon, lat, field, levels=[0.0], colors="k", linewidths=0.6, **kw)
    if HAVE_CARTOPY:
        ax.set_extent([0, 359.99, LAT_S, LAT_N], crs=ccrs.PlateCarree())
        ax.add_feature(cfeature.COASTLINE, linewidth=0.5)
        gl = ax.gridlines(draw_labels=True, linewidth=0.3, color="gray", alpha=0.5,
                          xlocs=range(-180, 181, 60), ylocs=[-30, -15, 0, 15, 30])
        gl.top_labels = False
        gl.right_labels = False
        gl.xlabel_style = gl.ylabel_style = {"size": 7}
    else:
        ax.set_xlim(lon.min(), lon.max())
        ax.set_ylim(LAT_S, LAT_N)
        ax.set_yticks([-30, -15, 0, 15, 30])
        ax.tick_params(labelsize=7)
    return cf


def _prep_lon(field, lon):
    """Add cyclic point so there is no seam at the dateline/prime meridian."""
    if HAVE_CARTOPY:
        return add_cyclic_point(field, coord=lon, axis=-1)
    return field, lon


def _new_axes(fig, nrows, ncols, idx):
    if HAVE_CARTOPY:
        proj = ccrs.PlateCarree(central_longitude=180)
        return fig.add_subplot(nrows, ncols, idx, projection=proj)
    return fig.add_subplot(nrows, ncols, idx)


def plot_monthly(diff, lat, lon, levels, outfile, late=LATE, early=EARLY, lines=True):
    cmap = plt.get_cmap("RdBu_r", len(levels) - 1)
    fig = plt.figure(figsize=(16, 11.5))
    cf = None
    for m in range(12):
        ax = _new_axes(fig, 6, 2, m + 1)
        f, lo = _prep_lon(diff[m], lon)
        cf = _draw_panel(ax, lo, lat, f, levels, cmap, lines)
        ax.set_title(calendar.month_name[m + 1], fontsize=10, loc="left")
    fig.suptitle(
        f"ERA5 2 m temperature: mean {late[0]}–{late[1]} minus {early[0]}–{early[1]}"
        f"  (contour interval {CINT} °C)", fontsize=13, y=0.995)
    fig.subplots_adjust(left=0.04, right=0.98, top=0.95, bottom=0.08,
                        hspace=0.35, wspace=0.10)
    cax = fig.add_axes([0.2, 0.035, 0.6, 0.015])
    cb = fig.colorbar(cf, cax=cax, orientation="horizontal", ticks=_ticks(levels))
    cb.set_label("Temperature difference (°C)")
    cb.ax.tick_params(labelsize=8)
    fig.savefig(outfile, dpi=200)
    plt.close(fig)


def plot_annual(diff, lat, lon, levels, outfile, late=LATE, early=EARLY, lines=True):
    cmap = plt.get_cmap("RdBu_r", len(levels) - 1)
    ann = np.nanmean(diff, axis=0)
    fig = plt.figure(figsize=(14, 3.6))
    ax = _new_axes(fig, 1, 1, 1)
    f, lo = _prep_lon(ann, lon)
    cf = _draw_panel(ax, lo, lat, f, levels, cmap, lines)
    ax.set_title(
        f"ERA5 2 m temperature, annual mean: {late[0]}–{late[1]} minus "
        f"{early[0]}–{early[1]}  (CI {CINT} °C)", fontsize=11)
    cb = fig.colorbar(cf, ax=ax, orientation="horizontal", fraction=0.08, pad=0.15,
                      aspect=50, ticks=_ticks(levels))
    cb.set_label("°C")
    cb.ax.tick_params(labelsize=8)
    fig.savefig(outfile, dpi=200, bbox_inches="tight")
    plt.close(fig)


# ----------------------------------------------------------------------------
def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--file", default=DEFAULT_FILE)
    p.add_argument("--outdir", default=".")
    p.add_argument("--vmax", type=float, default=None,
                   help="colour-scale half-range in C (default: 99.5th pct of |diff|)")
    p.add_argument("--no-lines", action="store_true",
                   help="shading only (no 0.25 C contour lines)")
    a = p.parse_args()

    if not HAVE_CARTOPY:
        warnings.warn("cartopy not found: plotting without coastlines/projection.")

    os.makedirs(a.outdir, exist_ok=True)
    diff, lat, lon, info, diff_da = load_difference(a.file)
    print(f"Variable: {info['var']}  ({info['units']})")
    print(f"Months per calendar month, {LATE[0]}-{LATE[1]}: {info['late_counts']}")
    print(f"Months per calendar month, {EARLY[0]}-{EARLY[1]}: {info['early_counts']}")
    print(f"Grid: {len(lat)} lat x {len(lon)} lon;  diff range "
          f"{np.nanmin(diff):.2f} to {np.nanmax(diff):.2f} C; "
          f"tropical-mean annual diff {np.nanmean(np.average(diff, axis=1, weights=np.cos(np.deg2rad(lat)))):.2f} C")

    levels = choose_levels(diff, a.vmax)
    tag = f"{LATE[0]}-{LATE[1]}_minus_{EARLY[0]}-{EARLY[1]}"
    f1 = os.path.join(a.outdir, f"era5_t2m_diff_monthly_{tag}.png")
    f2 = os.path.join(a.outdir, f"era5_t2m_diff_annual_{tag}.png")
    f3 = os.path.join(a.outdir, f"era5_t2m_diff_monthly_{tag}.nc")
    plot_monthly(diff, lat, lon, levels, f1, lines=not a.no_lines)
    plot_annual(diff, lat, lon, levels, f2, lines=not a.no_lines)
    diff_da.name = "t2m_diff"
    diff_da.attrs = {"units": "degC",
                     "long_name": f"2 m temperature mean {LATE[0]}-{LATE[1]} minus {EARLY[0]}-{EARLY[1]}"}
    diff_da.to_netcdf(f3)
    for f in (f1, f2, f3):
        print("Wrote", f)


if __name__ == "__main__":
    main()
