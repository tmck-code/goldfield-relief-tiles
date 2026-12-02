# goldfield-relief-tiles

Pre-rendered hillshade tiles derived from the **Vicmap Elevation DEM 10 m**
for the Nillumbik goldfield / Warrandyte study area in Victoria, Australia.

Used by the interactive map at
[tmck-code.github.io/pages/nillumbik-gold](https://tmck-code.github.io/pages/nillumbik-gold/).

## What this is

- 8-bit grayscale hillshade tiles with an alpha channel (`LA` PNG, `256 × 256`
  px), in a standard Web Mercator (EPSG:3857) `{z}/{x}/{y}` pyramid. Areas
  outside the DEM coverage are transparent.
- Zoom levels **10–14** (native 10 m detail at z14; the map upscales beyond).
- Coverage: longitude **144.93–145.48 E**, latitude **37.86–37.49 S**.
- Azimuth 315°, altitude 45°, vertical exaggeration 1.5.

These show **landform only** — gullies, terraces, river bends, and the flat
dredged floor of the Pound Bend loop. At 10 m they do not resolve individual
shafts, races, or tailings.

## Tile URL

```
https://blog.tmck.io/goldfield-relief-tiles/tiles/hillshade/{z}/{x}/{y}.png
```

The equivalent `https://tmck-code.github.io/goldfield-relief-tiles/...` URL also works.

## Attribution and licence

The hillshade is a derived, modified product of:

> © State of Victoria (DEECA / DTP), **Vicmap Elevation DEM 10 m**,
> [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) — modified.

Source service: `Vicmap_10m_DEM` ArcGIS ImageServer
(`https://tiles-ap1.arcgis.com/P744lA0wf4LlBZ84/arcgis/rest/services/Vicmap_10m_DEM/ImageServer`).

The rendered tiles in this repository are released under **CC BY 4.0** with the
attribution above. The source elevation data is not redistributed here.

## Regenerating

Requires Python 3 with `lerc`, `numpy`, and `pillow`:

```sh
pip install lerc numpy pillow
python3 generate_tiles.py
```

Tiles are written to `tiles/hillshade/`. Downloads are cached in `.cache/tiles/`
(git-ignored); pass `--force` to refetch. The script fetches a tile-aligned
z14 block covering the study area (plus a small margin), mosaics it, and
builds lower zoom levels by 2× box-downsampling before hillshading, so there
are no tile seams.

Configuration (bounding box, zoom range, azimuth, exaggeration) is at the top
of `generate_tiles.py`.

## Repository layout

```
generate_tiles.py          generator (source of truth for the tiles)
tiles/hillshade/{z}/{x}/{y}.png
.nojekyll                  serve tiles verbatim on GitHub Pages
```
