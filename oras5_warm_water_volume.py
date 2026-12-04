"""
oras5_warm_water_volume.py

Compute monthly "warm water volume" (WWV) time series -- the total volume of
ocean water exceeding given temperature thresholds -- from the ECMWF ORAS5
ocean reanalysis.

WHY ORAS5
---------
Of the current global ocean reanalyses, ORAS5 is the best fit for a
large-scale, full-depth, long-record diagnostic like this:
  - Full water column: 75 vertical levels, surface to ~5500 m.
  - Long, homogeneous monthly record: 1958-present (consolidated 1958-2014,
    operational 2015-present), all on the same model/grid.
  - Resolution (nominal 1/4 deg, ORCA025 tripolar grid) is coarse enough to
    keep basin/hemisphere-scale volume sums fast and the downloads
    tractable, but still eddy-permitting enough to be a credible modern
    reanalysis (it underpins ECMWF's seasonal forecasting system).
  - GLORYS12 (1/12 deg, 50 levels) is higher resolution than this problem
    needs and is far more expensive to download/process for a bulk 3D
    volume sum across 60+ years. ORAS6 (ECMWF's successor system) was still
    being consolidated as of mid-2026 and isn't yet fully available for
    the historical record. SODA/GECCO2/GODAS have shorter records, coarser
    vertical resolution, or less current data assimilation.

THE ONE WRINKLE: ORAS5 IS ON A TRIPOLAR (ORCA025) GRID
--------------------------------------------------------
ORAS5's 3D fields (e.g. "votemper") are NOT on a simple regular lat/lon
grid -- they're on NEMO's native ORCA025 tripolar grid, with 2D coordinate
arrays nav_lat(y,x) / nav_lon(y,x). To turn "temperature > threshold" into a
volume you need each grid cell's real horizontal area and vertical
thickness, not just deg-lat x deg-lon. Those metrics come from the ORCA025
"mesh mask" (e1t, e2t, e3t, tmask), which ECMWF does not bundle inside the
CDS ORAS5 files themselves, but which is mirrored publicly (no login
required) by the University of Hamburg's ICDC:

    https://icdc.cen.uni-hamburg.de/thredds/catalog/ftpthredds/EASYInit/oras5/ORCA025/mesh/

Download "mesh_mask.nc" from that page once and point MESH_MASK_PATH at it.

SETUP
-----
1. pip install cdsapi xarray netCDF4 h5netcdf pandas numpy
   (netCDF4 and h5netcdf are xarray's NetCDF backends -- xarray itself
   doesn't read files without one of them installed.)
2. Register at https://cds.climate.copernicus.eu, accept the ORAS5 dataset
   license on its page (https://cds.climate.copernicus.eu/datasets/reanalysis-oras5),
   and create ~/.cdsapirc with your API key as described at
   https://cds.climate.copernicus.eu/how-to-api
3. Download the ORCA025 mesh_mask.nc from the ICDC link above and set
   MESH_MASK_PATH below.
4. Set START_YEAR / END_YEAR and run:  python oras5_warm_water_volume.py

TROUBLESHOOTING: "ValueError: did not find a match in any of xarray's
currently installed IO backends"
----------------------------------------------------------------------
This means the file being opened isn't actually NetCDF/HDF5, whatever its
extension says. `_ensure_netcdf()` below catches the two data-pipeline
causes automatically (CDS returning a zip bundle instead of a plain .nc;
a failed download that saved an HTML error page as .nc) and will raise a
specific error telling you which one it was. If it instead complains that
the file passes the magic-byte check but xarray still can't open it,
you're missing a backend -- run `pip install netCDF4 h5netcdf`.

OUTPUT
------
A CSV (oras5_warm_water_volume.csv) with one row per month and columns for
each region x threshold combination, e.g. "WWV_10C_60S-60N_m3".

NOTE ON EXACT NAMES
--------------------
CDS/ICDC file layouts do shift occasionally. This script inspects the
downloaded/opened datasets defensively (it looks for the temperature
variable and mesh variables among a short list of known aliases) and will
raise a clear error telling you what it found if something doesn't match,
rather than silently computing nonsense. If that happens, run
`ncdump -h <file>` (or `xr.open_dataset(path)`) once and update the
*_CANDIDATES lists near the top of the file.
"""

from __future__ import annotations

import os
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

# --------------------------------------------------------------------------
# CONFIGURATION -- edit these
# --------------------------------------------------------------------------

START_YEAR = 1960
END_YEAR = 2026  # inclusive

DATA_DIR = Path("./oras5_data")           # where monthly ORAS5 files are cached
MESH_MASK_PATH = Path("./mesh_mask.nc")   # ORCA025 mesh mask (download manually, see docstring)
OUTPUT_CSV = Path("./oras5_warm_water_volume.csv")

THRESHOLDS_C = [15.0, 20.0,25, 30.0]

# (name, lat_min, lat_max) -- lat bounds are inclusive, applied to nav_lat
#
# "90S-90N" is the fully global (pole-to-pole) ocean volume: since ORCA025's
# nav_lat is a full 2D tripolar-grid coordinate covering the entire ocean
# domain (no pole singularity -- the Arctic is fully represented), this mask
# includes every ocean grid cell with no latitude truncation at all. Unlike
# every other (necessarily latitude-bounded) region here, the "90S-90N"
# column is the only one where the classic warm-water-volume closure
# argument applies exactly: volume above a fixed temperature threshold in a
# CLOSED domain can only change via diabatic processes (surface fluxes,
# vertical mixing) -- never by pure horizontal advection, since there's no
# boundary left to transport across. Any latitude-bounded region, including
# 60S-60N, can in principle have its volume altered by wind-stress-driven
# Ekman transport across its poleward edges, independent of any local
# entrainment/mixing mechanism -- so "90S-90N" is the region to use when the
# goal is to isolate the wind-mixing mechanism from that transport confound.
REGIONS = [
    ("90S-90N", -90.0, 90.0),
    ("60S-60N", -60.0, 60.0),
    ("30N-60N", 30.0, 60.0),
    ("20S-20N", -20.0, 20.0),
]

# Re-download an existing cached file if True
FORCE_REDOWNLOAD = False

# --------------------------------------------------------------------------
# Known variable/dimension name aliases (ORAS5/NEMO ORCA025 conventions)
# --------------------------------------------------------------------------

TEMP_VAR_CANDIDATES = ["votemper", "thetao", "temperature"]
DEPTH_DIM_CANDIDATES = ["deptht", "depth", "z"]
LAT2D_CANDIDATES = ["nav_lat", "gphit", "latitude"]
LON2D_CANDIDATES = ["nav_lon", "glamt", "longitude"]

E1T_CANDIDATES = ["e1t"]
E2T_CANDIDATES = ["e2t"]
E3T_CANDIDATES = ["e3t_0", "e3t", "e3t_1d"]
TMASK_CANDIDATES = ["tmask"]


def _first_present(ds: xr.Dataset, candidates: list[str]) -> str:
    for name in candidates:
        if name in ds.variables or name in ds.coords:
            return name
    raise KeyError(
        f"None of {candidates} found in dataset. "
        f"Available variables: {list(ds.variables)}"
    )


def _ensure_netcdf(path: Path) -> Path:
    """Guard against the classic 'ValueError: did not find a match in any
    of xarray's currently installed IO backends' failure mode.

    That error almost always means the file at `path` isn't actually a
    NetCDF/HDF5 file, even though it's named .nc -- most commonly because:
      (a) the CDS API silently returned a zip archive (it does this for
          some requests even when data_format='netcdf' is requested), or
      (b) the "download" is actually an HTML error/login page (bad URL,
          license not accepted, server hiccup), or
      (c) netCDF4/h5netcdf just aren't installed.
    This checks the file's magic bytes and, for (a), transparently unzips
    and returns the single .nc file inside. For (b) it raises immediately
    with a message that says exactly what's wrong, instead of leaving you
    to decode xarray's generic backend error.
    """
    with open(path, "rb") as f:
        head = f.read(8)

    if head == b"":
        size = path.stat().st_size
        raise ValueError(
            f"{path} is empty (0 bytes). This is not a parsing problem -- "
            "the download never actually retrieved any content. Common "
            "causes: the URL 404'd/403'd and the download tool wrote an "
            "empty file anyway instead of failing loudly; the link needs "
            "interactive navigation (a 'click through' page) rather than "
            "a bare HTTP GET; or the transfer was interrupted. Re-check "
            f"the URL in a browser first (file size on disk: {size} bytes)."
        )

    if head[:2] == b"PK":  # zip local-file-header signature (PK\x03\x04) or empty-archive (PK\x05\x06)
        extract_dir = path.with_suffix("")  # e.g. foo.nc -> foo/
        extract_dir.mkdir(exist_ok=True)
        with zipfile.ZipFile(path) as zf:
            names = zf.namelist()
            zf.extractall(extract_dir)
        nc_names = [n for n in names if n.lower().endswith((".nc", ".nc4"))]
        if len(nc_names) == 1:
            return extract_dir / nc_names[0]
        raise ValueError(
            f"{path} is a zip archive, not a NetCDF file (the CDS API "
            f"returned a bundle instead of a single .nc -- this happens "
            f"occasionally even when data_format='netcdf' is requested). "
            f"It contains {len(nc_names)} .nc file(s): {nc_names or names}. "
            f"Extracted to {extract_dir} -- point the script at the right "
            f"file inside it, or adjust this function to pick one."
        )

    if head[:1] == b"<" or head[:5] == b"<?xml" or head.lstrip()[:1] == b"<":
        raise ValueError(
            f"{path} looks like an HTML/XML page, not a NetCDF file. "
            "The download itself failed (a dead/redirected link, an "
            "unaccepted dataset license on the CDS site, or a server "
            "error page saved with a .nc extension). Open the file in a "
            "text editor to see the actual message, fix the download, "
            "and retry -- this is not an xarray parsing problem."
        )

    is_hdf5 = head == b"\x89HDF\r\n\x1a\n"
    is_classic_netcdf = head[:3] == b"CDF"
    if not (is_hdf5 or is_classic_netcdf):
        raise ValueError(
            f"{path} does not look like NetCDF (classic or HDF5-based) or "
            f"a zip archive -- first bytes were {head!r}. Inspect the file "
            "directly before proceeding."
        )

    # The header can look valid while the body is truncated (an interrupted
    # download, a quota/disk hiccup mid-write, etc.) -- that still passes
    # the magic-byte check above but makes every xarray backend's own
    # "can I actually open this" probe fail, which is what produces the
    # opaque 'did not find a match in any of xarray's currently installed
    # IO backends' error even when netCDF4/h5netcdf are installed fine.
    # Do a real trial-open here so we surface the actual low-level reason.
    try:
        import netCDF4

        with netCDF4.Dataset(str(path)):
            pass
    except ImportError:
        pass  # netCDF4 not installed -- _check_netcdf_backends() covers this
    except Exception as exc:  # noqa: BLE001
        size = path.stat().st_size
        raise ValueError(
            f"{path} ({size} bytes) has a valid-looking NetCDF header but "
            f"failed to actually open: {exc!r}. This usually means the "
            "download was truncated (interrupted transfer, a disk-quota "
            "hiccup mid-write on a shared/NFS filesystem, etc.) rather "
            "than a real xarray problem. Delete this file and re-download "
            "it (set FORCE_REDOWNLOAD=True or just delete the file so it "
            "re-fetches), and check available disk space / quota first."
        ) from exc

    return path


# --------------------------------------------------------------------------
# Step 1: download monthly ORAS5 potential temperature fields
# --------------------------------------------------------------------------

def download_oras5_month(year: int, month: int, target: Path) -> Path:
    """Download one month of ORAS5 3D potential temperature (all levels).

    ORAS5 has two product streams sharing the same grid/variables:
      - 'consolidated': 1958-2014
      - 'operational':  2015-present
    """
    if target.exists() and not FORCE_REDOWNLOAD:
        return target

    import cdsapi  # imported lazily so the rest of the script works w/o it installed

    product_type = "consolidated" if year <= 2014 else "operational"

    client = cdsapi.Client()
    request = {
        "product_type": [product_type],
        "vertical_resolution": "all_levels",
        "variable": ["potential_temperature"],
        "year": [f"{year:04d}"],
        "month": [f"{month:02d}"],
        # Pin this explicitly: the CDS API's format keyword is 'data_format'
        # (the older 'format' keyword is deprecated), and leaving it unset
        # is what most often leads to a surprise GRIB file or a zip bundle
        # instead of a plain .nc -- see _ensure_netcdf() below.
        "data_format": "netcdf",
    }
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp_target = target.with_suffix(".download")
    client.retrieve("reanalysis-oras5", request, str(tmp_target))
    tmp_target.rename(target)
    # CDS occasionally still hands back a zip even when netcdf is requested;
    # unwrap it here so every downstream consumer of `target` sees real .nc.
    return _ensure_netcdf(target)


# --------------------------------------------------------------------------
# Step 2: mesh mask -> per-cell volume (m^3) and region masks
# --------------------------------------------------------------------------

def _rename_vertical_dim(da: xr.DataArray) -> xr.DataArray:
    """Rename whatever the vertical dim is called (z / nav_lev / deptht ...)
    to a canonical 'nz', by elimination (the one dim that isn't y or x)."""
    vert_dims = [d for d in da.dims if d not in ("y", "x")]
    if len(vert_dims) != 1:
        raise ValueError(
            f"Expected exactly one non-horizontal dim on {da.name!r}, "
            f"found dims {da.dims}. Inspect the file and adjust the script."
        )
    return da.rename({vert_dims[0]: "nz"})


def load_mesh_geometry(mesh_mask_path: Path):
    """Return (cell_volume[nz,y,x] in m^3, tmask[nz,y,x], nav_lat[y,x])."""
    mesh_mask_path = _ensure_netcdf(mesh_mask_path)
    ds = xr.open_dataset(mesh_mask_path)

    e1t_name = _first_present(ds, E1T_CANDIDATES)
    e2t_name = _first_present(ds, E2T_CANDIDATES)
    e3t_name = _first_present(ds, E3T_CANDIDATES)
    tmask_name = _first_present(ds, TMASK_CANDIDATES)
    lat_name = _first_present(ds, LAT2D_CANDIDATES)

    def squeeze_leading(da: xr.DataArray) -> xr.DataArray:
        # mesh_mask variables often carry a length-1 'time_counter' dim
        for d in list(da.dims):
            if da.sizes[d] == 1 and d not in ("y", "x"):
                da = da.isel({d: 0})
        return da

    e1t = squeeze_leading(ds[e1t_name])          # (y, x)      [m]
    e2t = squeeze_leading(ds[e2t_name])          # (y, x)      [m]
    e3t = squeeze_leading(ds[e3t_name])          # (nz,y,x) or (nz,) [m]
    tmask = squeeze_leading(ds[tmask_name])      # (nz, y, x)
    nav_lat = squeeze_leading(ds[lat_name])      # (y, x)

    if "y" not in e1t.dims or "x" not in e1t.dims:
        raise ValueError(
            f"Expected e1t to have dims ('y','x') after squeezing, got {e1t.dims}. "
            "Check the mesh_mask file's dimension names."
        )

    if e3t.ndim > 1:
        e3t = _rename_vertical_dim(e3t)
    else:
        e3t = e3t.rename({e3t.dims[0]: "nz"})
    tmask = _rename_vertical_dim(tmask)

    if tmask.sizes["nz"] != e3t.sizes["nz"]:
        raise ValueError(
            f"tmask has {tmask.sizes['nz']} vertical levels but e3t has "
            f"{e3t.sizes['nz']} -- mesh_mask file looks inconsistent."
        )

    area = e1t * e2t  # (y, x), m^2
    cell_volume = area * e3t  # broadcasts (nz,y,x)*(y,x) -> (nz,y,x)
    cell_volume = (cell_volume * tmask).astype("float64")  # zero out land/below-bottom
    cell_volume.name = "cell_volume_m3"
    return cell_volume, tmask, nav_lat


def region_masks(nav_lat: xr.DataArray) -> dict[str, xr.DataArray]:
    masks = {}
    for name, lat_min, lat_max in REGIONS:
        masks[name] = (nav_lat >= lat_min) & (nav_lat <= lat_max)
    return masks


# --------------------------------------------------------------------------
# Step 3: per-month warm-water-volume calculation
# --------------------------------------------------------------------------

def compute_month_wwv(
    temp_path: Path,
    cell_volume: xr.DataArray,
    region_masks_dict: dict[str, xr.DataArray],
) -> dict[str, float]:
    """Return {'<region>_<threshold>C': volume_m3} for one month's file."""
    temp_path = _ensure_netcdf(temp_path)
    ds = xr.open_dataset(temp_path)
    temp_name = _first_present(ds, TEMP_VAR_CANDIDATES)
    temp = ds[temp_name]

    # identify the depth dim by name first (deptht etc.), falling back to
    # "whatever's left after removing y/x and any size-1 time dim"
    depth_dim = next((d for d in temp.dims if d in DEPTH_DIM_CANDIDATES), None)
    other_dims = [d for d in temp.dims if d not in ("y", "x") and d != depth_dim]
    for d in other_dims:
        if temp.sizes[d] == 1:
            temp = temp.isel({d: 0})
        else:
            raise ValueError(
                f"Unexpected non-singleton dim {d!r} (size {temp.sizes[d]}) "
                f"in {temp_name}; dims were {ds[temp_name].dims}. "
                "Update DEPTH_DIM_CANDIDATES / the squeeze logic."
            )
    if depth_dim is None:
        depth_dim = next(d for d in temp.dims if d not in ("y", "x"))
    temp = temp.rename({depth_dim: "nz"})

    # Safety net: if the temperature file's grid doesn't line up with the
    # mesh mask's grid, fail loudly instead of silently broadcasting wrong.
    if temp.sizes.get("nz") != cell_volume.sizes["nz"]:
        raise ValueError(
            f"{temp_path}: {temp.sizes.get('nz')} vertical levels in the "
            f"temperature field vs {cell_volume.sizes['nz']} in the mesh "
            "mask. Grids don't match -- check MESH_MASK_PATH."
        )
    temp_hw = (temp.sizes.get("y"), temp.sizes.get("x"))
    mesh_hw = (cell_volume.sizes.get("y"), cell_volume.sizes.get("x"))
    if temp_hw != mesh_hw:
        raise ValueError(
            f"{temp_path}: horizontal shape {temp_hw} in the temperature "
            f"field vs {mesh_hw} in the mesh mask. Grids don't match -- "
            "check MESH_MASK_PATH."
        )

    results: dict[str, float] = {}
    for region_name, mask2d in region_masks_dict.items():
        vol_region = cell_volume.where(mask2d, 0.0)
        for thr in THRESHOLDS_C:
            warm = (temp > thr) & mask2d
            vol_m3 = float((vol_region.where(warm, 0.0)).sum().values)
            results[f"WWV_{int(thr)}C_{region_name}_m3"] = vol_m3

    ds.close()
    return results


# --------------------------------------------------------------------------
# Main driver
# --------------------------------------------------------------------------

def _check_netcdf_backends() -> None:
    """Fail fast, with a clear message, if xarray has no way to read
    NetCDF/HDF5 files -- rather than downloading a large file first and
    only then hitting 'ValueError: did not find a match in any of
    xarray's currently installed IO backends' deep inside guess_engine().
    That error means the *file* is fine but no engine package (netCDF4 /
    h5netcdf) is importable in *this* Python interpreter -- a very common
    mismatch when pip/conda installed into a different environment than
    the one running this script.
    """
    missing = []
    for engine in ("netCDF4", "h5netcdf"):
        try:
            __import__(engine)
        except ImportError:
            missing.append(engine)
    if len(missing) == 2:
        sys.exit(
            "Neither netCDF4 nor h5netcdf is importable in this Python "
            f"interpreter ({sys.executable}), so xarray has no backend to "
            "read NetCDF files with. Install one into THIS interpreter:\n"
            f"  {sys.executable} -m pip install netCDF4 h5netcdf\n"
            "(If netCDF4 fails to build from source, use conda instead: "
            "conda install -c conda-forge netcdf4 h5netcdf)"
        )


def main():
    _check_netcdf_backends()

    if not MESH_MASK_PATH.exists():
        sys.exit(
            f"Mesh mask not found at {MESH_MASK_PATH}.\n"
            "Download mesh_mask.nc from:\n"
            "  https://icdc.cen.uni-hamburg.de/thredds/catalog/ftpthredds/EASYInit/oras5/ORCA025/mesh/\n"
            "and update MESH_MASK_PATH at the top of this script."
        )

    print("Loading ORCA025 mesh geometry (cell volumes, region masks)...")
    cell_volume, tmask, nav_lat = load_mesh_geometry(MESH_MASK_PATH)
    masks = region_masks(nav_lat)
    for name, m in masks.items():
        n_pts = int(m.sum().values)
        print(f"  region '{name}': {n_pts} horizontal grid columns")

    rows = []
    dates = []

    for year in range(START_YEAR, END_YEAR + 1):
        for month in range(1, 13):
            target = DATA_DIR / f"oras5_votemper_{year:04d}{month:02d}.nc"
            print(f"[{year:04d}-{month:02d}] downloading/checking file...")
            try:
                path = download_oras5_month(year, month, target)
            except Exception as exc:  # noqa: BLE001
                print(f"  WARNING: could not obtain {year:04d}-{month:02d}: {exc}")
                continue

            print(f"[{year:04d}-{month:02d}] computing warm water volumes...")
            month_result = compute_month_wwv(path, cell_volume, masks)
            rows.append(month_result)
            dates.append(pd.Timestamp(year=year, month=month, day=1))

    df = pd.DataFrame(rows, index=pd.DatetimeIndex(dates, name="date"))
    df = df.sort_index()
    df.to_csv(OUTPUT_CSV)
    print(f"\nSaved {len(df)} monthly rows to {OUTPUT_CSV.resolve()}")
    print(df.head())


if __name__ == "__main__":
    main()
