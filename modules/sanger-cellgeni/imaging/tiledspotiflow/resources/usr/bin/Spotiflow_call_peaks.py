#!/usr/bin/env python
# -*- coding: utf-8 -*-
# Copyright (c) 2024 Wellcome Sanger Institute

import csv

import fire
import numpy as np
import tifffile
import zarr
from spotiflow.model import Spotiflow


def slice_and_crop_image(
    image_path,
    xmin,
    xmax,
    ymin,
    ymax,
    z,
    channel,
    timepoint,
):
    """Read one TCZYX tile while keeping the TIFF file open."""

    with tifffile.TiffFile(image_path) as tif:
        series = tif.series[0]
        store = series.aszarr()

        try:
            image = zarr.open(store, mode="r")

            crop = np.asarray(
                image[
                    timepoint,
                    channel,
                    z,
                    ymin:ymax,
                    xmin:xmax,
                ]
            ).copy()
        finally:
            store.close()

    return crop


def main(
    image_path: str,
    output_name: str,
    C: int,
    x_min: int,
    x_max: int,
    y_min: int,
    y_max: int,
    model_name: str = "general",
    Z: int = 0,
):
    crop = slice_and_crop_image(
        image_path,
        x_min,
        x_max,
        y_min,
        y_max,
        Z,
        C,
        0,
    )

    model = Spotiflow.from_pretrained(model_name)
    peaks, details = model.predict(crop)

    with open(output_name, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["y", "x"])

        if len(peaks) > 0:
            peaks[:, 0] += y_min
            peaks[:, 1] += x_min
            writer.writerows(peaks)


if __name__ == "__main__":
    options = {
        "run": main,
        "version": "0.1.0",
    }
    fire.Fire(options)