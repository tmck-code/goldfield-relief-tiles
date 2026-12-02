#!/usr/bin/env python3
"""Generate a grayscale hillshade tile pyramid from the Vicmap 10 m DEM.

Source: Vicmap Elevation DEM 10 m, State of Victoria (DEECA/DTP),
CC BY 4.0, served by the ArcGIS ImageServer at
https://tiles-ap1.arcgis.com/P744lA0wf4LlBZ84/arcgis/rest/services/Vicmap_10m_DEM/ImageServer

The service returns LERC Float32 elevation tiles. This script fetches a
tile-aligned block covering the study area, mosaics it, computes a hillshade
once per zoom level, and writes 8-bit grayscale+alpha PNG tiles as

    tiles/hillshade/{z}/{x}/{y}.png

Dependencies:  pip install lerc numpy pillow

Usage:  python3 generate_tiles.py [--force]

--force re-downloads cached LERC tiles.
"""

import argparse
import concurrent.futures
import math
import os
import sys
import time
import urllib.request

import numpy as np
from PIL import Image

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

# Study area: the Nillumbik gold page's map bounds.
WEST, SOUTH, EAST, NORTH = 144.93, -37.86, 145.48, -37.49

ZMIN, ZMAX = 10, 14

# Fetch block is aligned to this many z14 tiles so every output zoom level
# stays exactly tile-aligned (10..14 needs a factor of at most 16).
ALIGN = 16

TILE = 256
EXTRA = 257  # ImageServer LERC tiles carry one extra edge sample

WORLD = 2 * math.pi * 6378137.0  # 40075016.68557849 m
R = 6378137.0

SERVICE = ("https://tiles-ap1.arcgis.com/P744lA0wf4LlBZ84/arcgis/rest/services/"
           "Vicmap_10m_DEM/ImageServer/tile/{z}/{r}/{c}")

AZIMUTH = 315.0
ALTITUDE = 45.0
ZFACTOR = 1.5

ROOT = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(ROOT, ".cache", "tiles")
OUT = os.path.join(ROOT, "tiles", "hillshade")


# ---------------------------------------------------------------------------
# Web Mercator tile maths
# ---------------------------------------------------------------------------

def tile_x(lon, z):
    return (lon + 180.0) / 360.0 * (2 ** z)


def tile_y(lat, z):
    r = math.radians(lat)
    return (1.0 - math.log(math.tan(r) + 1.0 / math.cos(r)) / math.pi) / 2.0 * (2 ** z)


def tile_range(z):
    """Inclusive col/row range covering the study bbox at zoom z."""
    c0, c1 = int(tile_x(WEST, z)), int(tile_x(EAST, z))
    r0, r1 = int(tile_y(NORTH, z)), int(tile_y(SOUTH, z))
    return c0, c1, r0, r1


def base_range():
    """z14 fetch block, aligned outward to ALIGN tiles."""
    c0, c1, r0, r1 = tile_range(ZMAX)
    C0 = (c0 // ALIGN) * ALIGN
    C1 = ((c1 // ALIGN) + 1) * ALIGN
    R0 = (r0 // ALIGN) * ALIGN
    R1 = ((r1 // ALIGN) + 1) * ALIGN
    return C0, C1, R0, R1


# ---------------------------------------------------------------------------
# Download + decode
# ---------------------------------------------------------------------------

def cache_path(z, r, c):
    return os.path.join(CACHE, str(z), str(r), f"{c}.lerc")


def fetch_one(z, r, c, force=False):
    path = cache_path(z, r, c)
    if not force and os.path.exists(path) and os.path.getsize(path) > 0:
        return path
    os.makedirs(os.path.dirname(path), exist_ok=True)
    url = SERVICE.format(z=z, r=r, c=c)
    last = None
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "goldfield-relief-tiles/1.0"})
            with urllib.request.urlopen(req, timeout=60) as resp:
                data = resp.read()
            if not data:
                raise IOError("empty response")
            tmp = path + ".part"
            with open(tmp, "wb") as f:
                f.write(data)
            os.replace(tmp, path)
            return path
        except Exception as exc:  # noqa: BLE001 - report and retry
            last = exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"failed to fetch {z}/{r}/{c}: {last}")


def download_block(C0, C1, R0, R1, force=False):
    tasks = [(ZMAX, r, c) for r in range(R0, R1) for c in range(C0, C1)]
    print(f"fetching {len(tasks)} z{ZMAX} LERC tiles ...", flush=True)
    done = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
        futures = [pool.submit(fetch_one, z, r, c, force) for z, r, c in tasks]
        for fut in concurrent.futures.as_completed(futures):
            fut.result()
            done += 1
            if done % 100 == 0 or done == len(tasks):
                print(f"  {done}/{len(tasks)}", flush=True)


def build_mosaic(C0, C1, R0, R1):
    import lerc  # imported here so --help works without the dependency

    h = (R1 - R0) * TILE + 1
    w = (C1 - C0) * TILE + 1
    print(f"mosaicking {w} x {h} px ...", flush=True)
    dem = np.full((h, w), np.nan, dtype=np.float32)
    for i, r in enumerate(range(R0, R1)):
        for j, c in enumerate(range(C0, C1)):
            with open(cache_path(ZMAX, r, c), "rb") as f:
                _, arr, mask = lerc.decode(f.read())
            a = np.asarray(arr, dtype=np.float32)
            if mask is not None:
                a = np.where(mask, a, np.nan)
            ah, aw = a.shape
            dem[i * TILE:i * TILE + ah, j * TILE:j * TILE + aw] = a[:min(ah, h - i * TILE),
                                                                     :min(aw, w - j * TILE)]
    valid = np.isfinite(dem)
    missing = np.count_nonzero(~valid)
    if missing:
        print(f"  {missing} nodata pixels ({missing / dem.size * 100:.1f}%) "
              "will be transparent; filling for gradient continuity ...")
        # The fill only has to keep gradients finite. It is masked out of the
        # output alpha, so a flat fill is invisible.
        dem[~valid] = np.nanmean(dem)
    print(f"  elevation range {np.nanmin(dem):.1f} .. {np.nanmax(dem):.1f} m")
    return dem, valid


# ---------------------------------------------------------------------------
# Hillshade
# ---------------------------------------------------------------------------

def down2(a):
    h = (a.shape[0] // 2) * 2
    w = (a.shape[1] // 2) * 2
    return a[:h, :w].reshape(h // 2, 2, w // 2, 2).mean(axis=(1, 3), dtype=np.float32)


def down2_valid(v):
    h = (v.shape[0] // 2) * 2
    w = (v.shape[1] // 2) * 2
    frac = v[:h, :w].reshape(h // 2, 2, w // 2, 2).mean(axis=(1, 3), dtype=np.float32)
    return frac >= 0.5


def crop_pad(a, y, x, h, w, m):
    y0, y1, x0, x1 = y - m, y + h + m, x - m, x + w + m
    cy0, cy1 = max(0, y0), min(a.shape[0], y1)
    cx0, cx1 = max(0, x0), min(a.shape[1], x1)
    c = a[cy0:cy1, cx0:cx1]
    return np.pad(c, ((cy0 - y0, y1 - cy1), (cx0 - x0, x1 - cx1)), mode="edge")


def hillshade(dem, dx):
    """Horn-style hillshade on a padded crop; returns 0..255 uint8."""
    gy, gx = np.gradient(dem * ZFACTOR, dx, dx)
    slope = np.arctan(np.hypot(gx, gy))
    aspect = np.arctan2(-gx, gy)
    az, alt = math.radians(AZIMUTH), math.radians(ALTITUDE)
    hs = (math.sin(alt) * np.cos(slope) +
          math.cos(alt) * np.sin(slope) * np.cos(az - aspect))
    return (np.clip(hs, 0.0, 1.0) * 255.0).astype(np.uint8)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--force", action="store_true", help="re-download cached LERC tiles")
    args = ap.parse_args()

    C0, C1, R0, R1 = base_range()
    print(f"study bbox {WEST},{SOUTH} .. {EAST},{NORTH}")
    print(f"z{ZMAX} block rows {R0}..{R1 - 1}, cols {C0}..{C1 - 1} "
          f"({(C1 - C0) * (R1 - R0)} tiles)")

    download_block(C0, C1, R0, R1, force=args.force)
    dem, valid = build_mosaic(C0, C1, R0, R1)

    base_dx = WORLD / (2 ** ZMAX) / TILE
    M = 2
    total = 0

    ds, vs = dem, valid
    for z in range(ZMAX, ZMIN - 1, -1):
        if z < ZMAX:
            ds = down2(ds)
            vs = down2_valid(vs)
        s = 2 ** (ZMAX - z)
        dx = base_dx * s
        c0, c1, r0, r1 = tile_range(z)
        outdir = os.path.join(OUT, str(z))
        print(f"z{z}: {c1 - c0 + 1} x {r1 - r0 + 1} tiles (dx {dx:.2f} m)", flush=True)
        for r in range(r0, r1 + 1):
            for c in range(c0, c1 + 1):
                ty = (r - R0 // s) * TILE
                tx = (c - C0 // s) * TILE
                crop = crop_pad(ds, ty, tx, TILE, TILE, M)
                vcrop = crop_pad(vs, ty, tx, TILE, TILE, M)
                img = hillshade(crop, dx)[M:M + TILE, M:M + TILE]
                alpha = np.where(vcrop[M:M + TILE, M:M + TILE], 255, 0).astype(np.uint8)
                d = os.path.join(outdir, str(c))
                os.makedirs(d, exist_ok=True)
                Image.merge("LA", (Image.fromarray(img, mode="L"),
                                   Image.fromarray(alpha, mode="L"))).save(
                    os.path.join(d, f"{r}.png"), optimize=True, compress_level=9)
                total += 1
        # only the current level and the next (smaller) level need to coexist
        if z == ZMAX:
            dem = valid = None

    print(f"wrote {total} tiles to {OUT}")


if __name__ == "__main__":
    sys.exit(main())
