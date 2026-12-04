#!/usr/bin/env python3
"""Fetch a USGS 3DEP elevation grid for a bounding box and write it as a NICEOPS --terrain file.

  mcp/.venv/bin/python mcp/evals/studies/fetch_3dep.py OUT.nc [W S E N] [NX NY]
Default: East Hampton, bbox -72.42 40.88 -72.13 41.14, 1160 x 1040 (about 25 m). Needs tifffile.
The request carries only the bounding box. Heights are NAVD88 meters; no-data cells become 0 m.
"""
import sys
import urllib.request

import netCDF4
import numpy as np
import tifffile

out = sys.argv[1]
W, S, E, N = map(float, sys.argv[2:6]) if len(sys.argv) >= 6 else (-72.42, 40.88, -72.13, 41.14)
NX, NY = map(int, sys.argv[6:8]) if len(sys.argv) >= 8 else (1160, 1040)
url = ("https://elevation.nationalmap.gov/arcgis/rest/services/3DEPElevation/ImageServer/exportImage"
       f"?bbox={W},{S},{E},{N}&bboxSR=4326&imageSR=4326&size={NX},{NY}&format=tiff&pixelType=F32"
       "&noDataInterpretation=esriNoDataMatchAny&interpolation=RSP_BilinearInterpolation&f=image")
tif = out + ".tif"
urllib.request.urlretrieve(url, tif)
page = tifffile.TiffFile(tif).pages[0]
a = page.asarray().astype(float)
tags = {t.name: t.value for t in page.tags.values()}
sx, sy, _ = tags["ModelPixelScaleTag"]
tp = tags["ModelTiepointTag"]
ny, nx = a.shape
lon = tp[3] + sx * (np.arange(nx) + 0.5)
lat = tp[4] - sy * (np.arange(ny) + 0.5)
a[(a < -1000) | ~np.isfinite(a)] = 0.0
lat, a = lat[::-1], a[::-1]
with netCDF4.Dataset(out, "w") as d:
    d.createDimension("latitude", ny)
    d.createDimension("longitude", nx)
    d.createVariable("latitude", "f8", ("latitude",))[:] = lat
    d.createVariable("longitude", "f8", ("longitude",))[:] = lon
    v = d.createVariable("elevation", "f4", ("latitude", "longitude"), zlib=True)
    v[:] = a
    v.units = "m"
    v.vertical_datum = "NAVD88 (USGS 3DEP)"
    d.source = f"USGS 3DEP ImageServer exportImage, bbox {W},{S},{E},{N}, {NX}x{NY}, bilinear; no-data set to 0 m"
print(f"{out}: {ny} x {nx}, {a.min():.1f} to {a.max():.1f} m")
