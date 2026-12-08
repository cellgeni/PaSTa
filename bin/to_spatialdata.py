#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# Copyright (c) 2024 Wellcome Sanger Institute

import fire
from dask_image.imread import imread
from spatialdata.models import Image2DModel
from spatialdata import SpatialData, rasterize
from spatialdata.models import ShapesModel, TableModel, PointsModel, Labels2DModel
from geopandas import GeoDataFrame
from xarray import DataArray
from spatialdata.transformations.transformations import Identity, Scale
import pandas as pd
import anndata
from shapely import from_wkt, from_geojson, MultiPoint, MultiPolygon
from shapely.geometry import Polygon
from shapely.geometry.collection import GeometryCollection
import numpy as np
from skimage.segmentation import expand_labels
from skimage.measure import regionprops_table, regionprops, find_contours

from collections.abc import Mapping
import contextlib
import functools
from types import MappingProxyType
from typing import Any
import logging

logging.basicConfig(level=logging.INFO)

logger = logging.getLogger(__name__)

VERSION = "0.2.0"


def load_shapemodel(cells: str):
    if cells.endswith(".wkt"):
        loader = from_wkt
    elif cells.endswith(".geojson"):
        loader = from_geojson
    else:
        raise ValueError(
            f"Cell file format not recognized: {cells}. Please provide a .wkt or .geojson file"
        )
    with open(cells, "r") as f:
        geometry = loader(f.read())

    if isinstance(geometry, Polygon):
        polys = [geometry]
    elif isinstance(geometry, (MultiPolygon, GeometryCollection)):
        polys = list(geometry.geoms)
    else:
        raise ValueError(
            f"Cell file must contain a Polygon, MultiPolygon or GeometryCollection "
            f"of polygons, got {geometry.geom_type}"
        )
    # Non-polygon members cannot be rasterized; dropping them would break the
    # instance_id <-> label correspondence below, so refuse the file instead.
    non_polygons = [
        i for i, p in enumerate(polys) if not isinstance(p, (Polygon, MultiPolygon))
    ]
    if non_polygons:
        raise ValueError(
            f"{len(non_polygons)} of {len(polys)} cell geometries are not polygons "
            f"(first at positions {non_polygons[:5]}, types "
            f"{sorted({polys[i].geom_type for i in non_polygons})})"
        )

    ids = np.arange(1, len(polys) + 1)
    # Index by instance_id so the shapes can be annotated by the table directly.
    # The rasterized label values equal instance_id: rasterize assigns
    # (sorted index position + 1), and this index is 1..n ascending.
    df = GeoDataFrame({"instance_id": ids, "geometry": polys}, index=ids)
    return ShapesModel.parse(df)


def zarr_supports_sharding() -> bool:
    """Sharding needs zarr v3 (spatialdata >= 0.7 writes raster data as zarr v3)."""
    import zarr

    return int(zarr.__version__.split(".")[0]) >= 3


@contextlib.contextmanager
def sharded_raster_writes(shard_size: int, chunk_size: int):
    """Make SpatialData.write() store images and labels as sharded zarr v3.

    spatialdata has no option for this, so its write_image/write_labels are wrapped
    while the write runs to pass `storage_options` on to ome-zarr. ome-zarr then
    rechunks the dask array to the shard shape, so each dask task writes whole
    shards (no concurrent writes to one shard). Images are (c, y, x) and get one
    channel per chunk; labels are (y, x).

    This relies on spatialdata internals (SpatialData.write_element importing
    write_image/write_labels from spatialdata._io at call time); checked with
    spatialdata 0.9.0. Recheck after upgrading spatialdata.
    """
    import spatialdata._io as sdio

    image_options = {
        "shards": (1, shard_size, shard_size),
        "chunks": (1, chunk_size, chunk_size),
    }
    label_options = {
        "shards": (shard_size, shard_size),
        "chunks": (chunk_size, chunk_size),
    }
    original_write_image, original_write_labels = sdio.write_image, sdio.write_labels

    def with_storage_options(write_fn, options):
        @functools.wraps(write_fn)
        def wrapped(*args, storage_options=None, **kwargs):
            return write_fn(
                *args, storage_options=storage_options or dict(options), **kwargs
            )

        return wrapped

    sdio.write_image = with_storage_options(original_write_image, image_options)
    sdio.write_labels = with_storage_options(original_write_labels, label_options)
    try:
        yield
    finally:
        sdio.write_image, sdio.write_labels = (
            original_write_image,
            original_write_labels,
        )


def zarr_v2_formats() -> list:
    """spatialdata formats that write every part of the store as zarr v2.

    The container, raster (OME-NGFF 0.4) and table formats decide the zarr version;
    shapes and points data are parquet, but their groups follow the container.
    Format names checked against spatialdata 0.9.0.
    """
    from spatialdata._io import format as sdformat

    names = [
        "SpatialDataContainerFormatV01",
        "RasterFormatV02",
        "ShapesFormatV02",
        "PointsFormatV01",
        "TablesFormatV01",
    ]
    missing = [name for name in names if not hasattr(sdformat, name)]
    if missing:
        raise RuntimeError(
            f"Installed spatialdata has no format(s) {missing}; cannot write zarr v2"
        )
    return [getattr(sdformat, name)() for name in names]


def check_zarr_v2(store_path: str):
    """Fail if any group or array of the store was not written as zarr v2."""
    import os

    v3_files = [
        os.path.join(dirpath, "zarr.json")
        for dirpath, _, filenames in os.walk(store_path)
        if "zarr.json" in filenames
    ]
    if v3_files:
        raise RuntimeError(
            f"zarr v2 was requested but {len(v3_files)} zarr v3 node(s) were written, "
            f"e.g. {v3_files[:3]}"
        )


def consolidate_zarr_metadata(store_path: str):
    """Consolidate the metadata of every element of a written SpatialData store, and of
    the store itself.

    Each element (images/raw_image, labels/cell_labels, tables/table, ...) is a zarr
    group that tools such as viewers open as a zarr root of its own, so each gets its
    own consolidated metadata. The store root is consolidated last so that it covers
    the updated element metadata. For zarr v2 groups this writes a `.zmetadata` file;
    for zarr v3 groups zarr stores it in the group's `zarr.json` instead.
    """
    import os
    import warnings
    import zarr

    with warnings.catch_warnings():
        # zarr warns that the points/shapes parquet files are not zarr nodes, and
        # that v3 consolidated metadata is not in the spec: both expected here.
        warnings.filterwarnings("ignore", message=".*parquet.*")
        warnings.filterwarnings("ignore", message="Consolidated metadata is currently")
        root = zarr.open_group(store_path, mode="r")
        for element_type, type_group in root.groups():
            for element_name, _ in type_group.groups():
                element_path = os.path.join(store_path, element_type, element_name)
                logger.info(f"Consolidating zarr metadata of {element_path}")
                zarr.consolidate_metadata(element_path)
        logger.info(f"Consolidating zarr metadata of {store_path}")
        zarr.consolidate_metadata(store_path)


def expand_labels_tiled(labels: np.ndarray, distance: int, tile: int = 4096):
    """Same result as skimage's expand_labels, computed tile by tile to bound memory.

    A pixel is claimed only by cells within `distance` of it, so expanding each
    tile together with a `distance`-pixel border and keeping the tile's own pixels
    gives the full-image result (up to tie-breaking between equidistant cells).
    """
    out = np.empty_like(labels)
    height, width = labels.shape
    for y0 in range(0, height, tile):
        for x0 in range(0, width, tile):
            y1, x1 = min(y0 + tile, height), min(x0 + tile, width)
            ya, xa = max(0, y0 - distance), max(0, x0 - distance)
            yb, xb = min(height, y1 + distance), min(width, x1 + distance)
            expanded = expand_labels(labels[ya:yb, xa:xb], distance)
            out[y0:y1, x0:x1] = expanded[y0 - ya : y1 - ya, x0 - xa : x1 - xa]
    return out


def main(
    transcripts: str,
    cells: str,
    registered_image: str,
    out_name: str,
    pixelsize: float = 1,
    y_col: str = "y_int",
    x_col: str = "x_int",
    feature_col: str = "feature_name",
    multiscale_image: bool = True,
    raw_image_channels_to_save: list = [0],
    expansion_in_pixels: int = -1,
    image_models_kwargs: Mapping[str, Any] = MappingProxyType({}),
    imread_kwargs: Mapping[str, Any] = MappingProxyType({}),
    save_label_img: bool = False,
    cell_props: list = ["label", "bbox"],
    shard_size: int = 8192,
    chunk_size: int = 1024,
    zarr_format: int = 3,
    min_prob: float = None,
    prob_col: str = "Probability",
    # cell_props:list = ['label', 'area', 'intensity_mean', "centroid", "axis_major_length", "axis_minor_length"]
):
    # fire passes a single value as a scalar (e.g. `--raw_image_channels_to_save 0`
    # gives an int, `--cell_props area` a str) and "a,b" as a tuple: normalise to lists.
    if isinstance(raw_image_channels_to_save, (int, str)):
        raw_image_channels_to_save = [raw_image_channels_to_save]
    raw_image_channels_to_save = [int(c) for c in raw_image_channels_to_save]
    if isinstance(cell_props, str):
        cell_props = [cell_props]
    cell_props = list(cell_props)
    if "label" not in cell_props:
        # "label" is needed to link table rows to cells
        cell_props = ["label"] + cell_props

    # zarr_format=2 writes the whole store as zarr v2, which gives a .zmetadata file
    # at each zarr root but cannot be sharded.
    zarr_format = int(zarr_format)
    if zarr_format not in (2, 3):
        raise ValueError(f"zarr_format must be 2 or 3, got {zarr_format}")
    sdata_formats = zarr_v2_formats() if zarr_format == 2 else None

    # Images and labels are written as sharded zarr v3: shard_size x shard_size
    # shards of chunk_size x chunk_size chunks (y, x). shard_size <= 0 disables it.
    use_sharding = shard_size > 0
    if use_sharding and zarr_format == 2:
        logger.info("zarr v2 does not support sharding; writing images and labels unsharded")
        use_sharding = False
    if use_sharding and shard_size % chunk_size != 0:
        raise ValueError(
            f"shard_size ({shard_size}) must be a multiple of chunk_size ({chunk_size})"
        )
    if use_sharding and not zarr_supports_sharding():
        logger.warning(
            "Installed zarr does not support sharding (needs zarr v3); "
            "writing images and labels unsharded"
        )
        use_sharding = False

    # Prefix for the CSV outputs; avoids writing them to out_name itself when it
    # does not end in ".sdata"
    out_prefix = out_name[: -len(".sdata")] if out_name.endswith(".sdata") else out_name

    raw_image = imread(registered_image, **imread_kwargs)[raw_image_channels_to_save]
    raw_image = DataArray(raw_image, dims=("c", "y", "x"))

    raw_image_parsed = Image2DModel.parse(
        raw_image,
        scale_factors=[2, 2, 2, 2] if multiscale_image else None,
        transformations={"global": Identity()},
        **image_models_kwargs,
    )

    if transcripts.endswith(".csv"):
        spots = pd.read_csv(transcripts, header=0, sep=",")
    elif transcripts.endswith(".tsv"):
        spots = pd.read_csv(transcripts, header=0, sep="\t")
    elif transcripts.endswith(".wkt"):
        # Assuming that the wkt file contains a multipoint geometry
        with open(transcripts, "r") as f:
            multispots = from_wkt(f.read())
        if not isinstance(multispots, MultiPoint):
            raise ValueError("Please provide a wkt file with multipoint geometry")
        spots = pd.DataFrame(
            [(geom.y, geom.x) for geom in multispots.geoms], columns=[y_col, x_col]
        )
        spots[feature_col] = "spot"
    else:
        raise ValueError("Format not recognized. Please provide a csv, tsv or wkt file")

    # Decoders such as PoSTcode report a probability per spot: keep only confident ones
    if min_prob is not None:
        if prob_col in spots.columns:
            n_spots = len(spots)
            spots = spots[spots[prob_col] > float(min_prob)].reset_index(drop=True)
            logger.info(
                f"Kept {len(spots)} of {n_spots} spots with {prob_col} > {min_prob}"
            )
        else:
            logger.warning(
                f"min_prob is set but transcripts have no '{prob_col}' column; not filtering"
            )

    required_columns = {y_col, x_col, feature_col}
    missing_columns = required_columns.difference(spots.columns)
    if missing_columns:
        raise ValueError(
            f"Missing required columns in transcripts file: {sorted(missing_columns)}"
        )

    logger.info("Load cell polygons from file")
    cell_shape = load_shapemodel(cells)

    sdata = SpatialData(
        shapes={"cell_shapes": cell_shape},
    )
    logger.info("Rasterizing cell shapes")
    cell_labels = rasterize(
        sdata["cell_shapes"],
        ["y", "x"],
        min_coordinate=[0, 0],
        max_coordinate=[raw_image.shape[-2], raw_image.shape[-1]],
        target_coordinate_system="global",
        target_unit_to_pixels=1.0,
    )
    sdata["raw_image"] = raw_image_parsed

    # rasterize returns a float64 (1, y, x) image: convert once to a 2D int32
    # label image and free the float copy.
    lab_img = np.asarray(cell_labels.data[0]).astype(np.int32)
    del cell_labels

    logger.info("Assigning spots to cells")
    if expansion_in_pixels > 0:
        lab_img = expand_labels_tiled(lab_img, expansion_in_pixels)
        expanded_polys = {}
        for prop in regionprops(lab_img):
            r0, c0, r1, c1 = prop.bbox
            r0p = max(0, r0 - 1)
            c0p = max(0, c0 - 1)
            r1p = min(lab_img.shape[0], r1 + 1)
            c1p = min(lab_img.shape[1], c1 + 1)
            contours = find_contours(
                (lab_img[r0p:r1p, c0p:c1p] == prop.label).astype(np.uint8), level=0.5
            )
            if not contours:
                continue
            contour = max(contours, key=len)
            # find_contours puts pixel i at coordinate i; rasterize and the input
            # polygons treat pixel i as covering [i, i + 1), so shift by half a pixel.
            expanded_polys[prop.label] = Polygon(
                [(c[1] + c0p + 0.5, c[0] + r0p + 0.5) for c in contour]
            )
        ids = sorted(expanded_polys.keys())
        expanded_df = GeoDataFrame(
            {"instance_id": ids, "geometry": [expanded_polys[i] for i in ids]},
            index=ids,
        )
        sdata["cell_shapes_expanded"] = ShapesModel.parse(expanded_df)

    # Only load the raw image into memory when an intensity-based property needs it
    needs_intensity = any(
        "intensity" in prop or "weighted" in prop for prop in cell_props
    )
    props_dict = regionprops_table(
        lab_img,
        intensity_image=(
            np.asarray(raw_image).transpose(1, 2, 0) if needs_intensity else None
        ),
        properties=cell_props,
    )
    props_df = pd.DataFrame(props_dict)
    props_df = props_df[props_df["label"] != 0]
    # Name table rows by cell label so that e.g. adata["42"] is cell 42
    props_df.index = props_df["label"].astype(str).to_numpy()
    props_df.to_csv(f"{out_prefix}_cell_props.csv")

    n_lost = len(cell_shape) - len(props_df)
    if n_lost > 0:
        logger.warning(
            f"{n_lost} of {len(cell_shape)} cell polygons have no pixels in the label "
            "image (fully overlapped by another cell or smaller than a pixel) and are "
            "not in the table"
        )
    if expansion_in_pixels > 0 and len(expanded_polys) < len(props_df):
        logger.warning(
            f"{len(props_df) - len(expanded_polys)} cells have no outline in "
            "cell_shapes_expanded"
        )

    if save_label_img:
        sdata["cell_labels"] = Labels2DModel.parse(
            lab_img,
            dims=("y", "x"),
            scale_factors=[2, 2, 2, 2] if multiscale_image else None,
            transformations={"global": Identity()},
        )

    # Spots outside the label image (or with NaN coordinates) are assigned to
    # background (0) instead of wrapping around or raising an IndexError.
    ys = np.floor(spots[y_col].to_numpy(dtype=float) / pixelsize)
    xs = np.floor(spots[x_col].to_numpy(dtype=float) / pixelsize)
    height, width = lab_img.shape[-2:]
    in_bounds = (ys >= 0) & (ys < height) & (xs >= 0) & (xs < width)
    n_out_of_bounds = int((~in_bounds).sum())
    if n_out_of_bounds:
        logger.warning(
            f"{n_out_of_bounds} spots fall outside the image and are assigned to background"
        )
    cell_ids = np.zeros(len(spots), dtype=int)
    cell_ids[in_bounds] = lab_img[ys[in_bounds].astype(int), xs[in_bounds].astype(int)]
    spots["cell_id"] = cell_ids

    logger.info("Create count matrix")
    count_matrix = spots.pivot_table(
        index="cell_id", columns=feature_col, aggfunc="size", fill_value=0
    )
    count_matrix = count_matrix.drop(count_matrix[count_matrix.index == 0].index)
    # Keep every cell, including those with no transcripts assigned (filled with 0 counts)
    count_matrix = count_matrix.reindex(props_df["label"].values, fill_value=0)
    # Summary columns go to the CSV only, not into the expression matrix
    count_matrix.assign(num_cells=len(props_df), num_spots=spots.shape[0]).to_csv(
        f"{out_prefix}_count_matrix.csv"
    )

    logger.info("Construct anndata object")
    adata = anndata.AnnData(X=count_matrix.values, obs=props_df)

    # The table annotates the label image when it is saved; otherwise the shapes
    # whose ids match the labels used for spot assignment.
    if save_label_img:
        REGION = "cell_labels"
    elif expansion_in_pixels > 0:
        REGION = "cell_shapes_expanded"
    else:
        REGION = "cell_shapes"
    REGION_KEY = "region"
    instance_key = "instance_id"
    adata.obs[instance_key] = props_df["label"].astype(int).to_numpy()
    adata.var_names = count_matrix.columns
    adata.var_names_make_unique()
    adata.obs[REGION_KEY] = REGION

    table = TableModel.parse(
        adata, region=REGION, region_key=REGION_KEY, instance_key=instance_key
    )

    # Spot coordinates are kept as given (pixelsize units); the transformation
    # maps them onto the image/label pixel grid used for the assignment above.
    points_transformation = (
        Identity()
        if pixelsize == 1
        else Scale([1 / pixelsize, 1 / pixelsize], axes=("x", "y"))
    )
    points = PointsModel.parse(
        spots,
        coordinates={"x": x_col, "y": y_col},
        feature_key=feature_col,
        transformations={"global": points_transformation},
    )
    sdata["transcripts"] = points
    sdata["table"] = table
    write_context = (
        sharded_raster_writes(shard_size, chunk_size)
        if use_sharding
        else contextlib.nullcontext()
    )
    with write_context:
        sdata.write(out_name, sdata_formats=sdata_formats)
    if zarr_format == 2:
        check_zarr_v2(out_name)
    consolidate_zarr_metadata(out_name)


if __name__ == "__main__":
    options = {"run": main, "version": VERSION}
    fire.Fire(options)
