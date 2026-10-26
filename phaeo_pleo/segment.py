"""Cellpose-SAM segmentation of the brightfield fields, using the published Arcadia pipeline.

The segmentation itself comes from Kraemer and Lane 2026, "Scaling single-cell phenotyping
with Cellpose and cloud GPU compute" (https://doi.org/10.57844/arcadia-tb5a-ft98), code at
https://github.com/Arcadia-Science/cloud-scaled-cell-phenotyping. That package's
``analysis.segment`` module provides the configuration, the difference-of-Gaussians
bandpass, and the outline overlay; ``arcadia_microscopy_tools`` provides the
Cellpose-SAM model wrapper.

Its ``segment_nd2`` expects a single-channel 2D brightfield ND2. The files here are
ten-timepoint, three-color (LIDA RGB) brightfield time-lapses, so this module reads the
first timepoint and its first color plane (the plane the original analysis segmented),
and then runs the same steps as ``segment_nd2`` on that plane.
"""

from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path

import numpy as np


def load_first_brightfield_plane(path: Path | str) -> np.ndarray:
    """First timepoint of a brightfield ND2 as a 2D float32 image.

    Handles the axis layouts seen in this session: T, Y, X, S (RGB) for the time-lapses,
    and C, Y, X for the two-channel snapshots (the 'Mono' channel is used there).
    """
    import nd2

    with nd2.ND2File(str(path)) as handle:
        sizes = dict(handle.sizes)
        data = handle.asarray()
        channels = [c.channel.name for c in handle.metadata.channels]

    axes = list(sizes)
    if "T" in axes:
        data = np.take(data, 0, axis=axes.index("T"))
        axes.remove("T")
    if "Z" in axes:
        data = data.max(axis=axes.index("Z"))
        axes.remove("Z")
    if "C" in axes:
        index = channels.index("Mono") if "Mono" in channels else 0
        data = np.take(data, index, axis=axes.index("C"))
        axes.remove("C")
    if "S" in axes:
        # The LIDA brightfield is stored as RGB. The original analysis segmented the
        # first color plane, so this does the same rather than averaging the three.
        data = np.take(data, 0, axis=axes.index("S"))
        axes.remove("S")
    if data.ndim != 2:
        raise ValueError(f"Expected a 2D plane, got {data.shape} for {Path(path).name}")
    return data.astype("float32")


@dataclass
class Segmentation:
    mask: np.ndarray  # uint32 labels, background 0, border-touching cells removed
    overlay: np.ndarray  # uint8 RGB outline overlay for QC
    plane: np.ndarray  # the grayscale plane that was segmented


def segment_plane(plane: np.ndarray, config=None) -> Segmentation:
    """Run the Kraemer and Lane preprocessing and Cellpose-SAM on one grayscale plane.

    Mirrors ``analysis.segment.segment_nd2``: optional difference-of-Gaussians bandpass,
    percentile contrast stretch, Cellpose-SAM, and removal of border-touching masks.
    """
    import torch
    from analysis.segment import SegmentConfig, _difference_of_gaussians, outline_overlay
    from arcadia_microscopy_tools.model import SegmentationModel
    from arcadia_microscopy_tools.operations import rescale_by_percentile
    from cellpose.utils import remove_edge_masks

    config = config or SegmentConfig()
    image = plane.astype("float32")
    if config.dog_sigma_low is not None and config.dog_sigma_high is not None:
        image = _difference_of_gaussians(
            image, sigma_low=config.dog_sigma_low, sigma_high=config.dog_sigma_high
        )
    image = rescale_by_percentile(image, (config.percentile_low, config.percentile_high))
    device = None if config.use_gpu else torch.device("cpu")
    model = SegmentationModel(
        default_cell_diameter_px=config.diameter if config.diameter is not None else 30.0,
        default_flow_threshold=config.flow_threshold,
        default_cellprob_threshold=config.cellprob_threshold,
        device=device,
    )
    mask = model.segment(image.astype("float64"))
    mask = remove_edge_masks(mask, change_index=True).astype("uint32")
    return Segmentation(mask=mask, overlay=outline_overlay(plane, mask), plane=plane)
