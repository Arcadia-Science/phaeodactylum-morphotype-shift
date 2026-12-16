"""Unit and data-invariant tests for phaeo_pleo and analysis scripts."""

from __future__ import annotations
import importlib.util
import io
import math
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import tifffile
from scipy.stats import mannwhitneyu

from phaeo_pleo.config import (
    CY5_FIELDS,
    DATA,
    FIELDS,
    MAX_THICKNESS_UM,
    MEDIA,
    MIN_AREA_PX,
    MIN_WIDTH_UM,
    bia_safe_name,
    medium_of,
    resolve_raw_path,
)
from phaeo_pleo.labels import (
    EXCLUDE,
    EXCLUDE_GEOMETRY,
    FORCE_TRIRADIATE,
    FORCE_TRIRADIATE_GEOMETRY,
    filter_kept,
    match_overrides_by_geometry,
)
from phaeo_pleo.plotting import save_figure

ROOT = Path(__file__).resolve().parents[1]


def _load_script(name: str):
    path = ROOT / "scripts" / name
    spec = importlib.util.spec_from_file_location(path.stem, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class SaveFigureTests(unittest.TestCase):
    def test_preserves_dotted_stem_without_image_extension(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            fig, _ = plt.subplots()
            out = save_figure(fig, Path(tmpdir) / "fig3_v1.2")
            names = sorted(p.name for p in out)
            self.assertEqual(names, ["fig3_v1.2.pdf", "fig3_v1.2.png", "fig3_v1.2.svg"])
            for p in out:
                self.assertTrue(p.exists(), f"Expected output file {p}")

    def test_strips_known_image_extension(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            fig, _ = plt.subplots()
            out = save_figure(fig, Path(tmpdir) / "fig3_v1.2.png")
            names = sorted(p.name for p in out)
            self.assertEqual(names, ["fig3_v1.2.pdf", "fig3_v1.2.png", "fig3_v1.2.svg"])


class HandCountSummaryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.mod = _load_script("06_summarize_hand_counts.py")

    def test_committed_hand_counts_exact_table_and_chi2(self) -> None:
        counts = pd.read_csv(DATA / "hand_counts.csv")
        out, chi2, p, dof = self.mod.summarize_hand_counts(counts)
        self.assertEqual(list(out.index), MEDIA)
        self.assertEqual(out.loc[MEDIA[0], "oval"], "162 (44.8%)")
        self.assertEqual(out.loc[MEDIA[0], "fusiform"], "140 (38.7%)")
        self.assertEqual(out.loc[MEDIA[0], "triradiate"], "60 (16.6%)")
        self.assertEqual(int(out.loc[MEDIA[0], "total"]), 362)
        self.assertEqual(out.loc[MEDIA[1], "oval"], "14 (8.0%)")
        self.assertEqual(out.loc[MEDIA[1], "fusiform"], "76 (43.4%)")
        self.assertEqual(out.loc[MEDIA[1], "triradiate"], "85 (48.6%)")
        self.assertEqual(int(out.loc[MEDIA[1], "total"]), 175)
        self.assertAlmostEqual(chi2, 94.0, places=1)
        self.assertEqual(dof, 2)
        self.assertTrue(math.isclose(p, 3.9e-21, rel_tol=0.1))

    def test_rejects_nan_counts(self) -> None:
        counts = pd.read_csv(DATA / "hand_counts.csv")
        counts.loc[0, "oval"] = np.nan
        with self.assertRaises(ValueError):
            self.mod.summarize_hand_counts(counts)

    def test_rejects_negative_counts(self) -> None:
        counts = pd.read_csv(DATA / "hand_counts.csv")
        counts.loc[0, "fusiform"] = -1
        with self.assertRaises(ValueError):
            self.mod.summarize_hand_counts(counts)

    def test_rejects_zero_medium_or_morphotype_total(self) -> None:
        counts = pd.read_csv(DATA / "hand_counts.csv")
        zero_col = counts.copy()
        zero_col["triradiate"] = 0
        with self.assertRaises(ValueError):
            self.mod.summarize_hand_counts(zero_col)

        zero_row = counts.copy()
        zero_row.loc[zero_row["medium"] == MEDIA[1], ["oval", "fusiform", "triradiate"]] = 0
        with self.assertRaises(ValueError):
            self.mod.summarize_hand_counts(zero_row)

    def test_rejects_missing_column_or_medium(self) -> None:
        counts = pd.read_csv(DATA / "hand_counts.csv")
        with self.assertRaises(ValueError):
            self.mod.summarize_hand_counts(counts.drop(columns=["oval"]))
        with self.assertRaises(ValueError):
            self.mod.summarize_hand_counts(counts[counts["medium"] != MEDIA[1]])


class ReferenceTablesTests(unittest.TestCase):
    def test_spot_assay_schema_and_bgsub_invariant(self) -> None:
        df = pd.read_csv(DATA / "spot_assay_cy5_quantification.csv")
        self.assertEqual(len(df), 192)
        self.assertEqual(df[["medium", "plate"]].drop_duplicates().shape[0], 8)
        self.assertEqual(
            df.groupby(["medium", "plate", "strain"])["dilution"].nunique().unique().tolist(),
            [6],
        )
        expected_bgsub = np.maximum(0.0, df["cy5_mean_au"] - df["cy5_bg_au"]).round(2)
        self.assertTrue(np.allclose(df["cy5_mean_bgsub_au"], expected_bgsub, atol=0.02))

    def test_chloroplast_cy5_intensity_invariants(self) -> None:
        df = pd.read_csv(DATA / "chloroplast_cy5_intensity.csv")
        self.assertEqual(len(df), 210)
        self.assertTrue(
            ((df["equivalent_diameter"] >= 5.0) & (df["equivalent_diameter"] <= 15.0)).all()
        )
        is_supp = df["file"].str.contains("Peptone")
        f2 = df.loc[~is_supp, "mean_intensity"].to_numpy()
        supp = df.loc[is_supp, "mean_intensity"].to_numpy()
        self.assertEqual(len(f2), 131)
        self.assertEqual(len(supp), 79)
        test = mannwhitneyu(f2, supp)
        self.assertEqual(int(round(test.statistic)), 7882)
        self.assertTrue(math.isclose(test.pvalue, 2.21e-10, rel_tol=0.05))

    def test_cell_clusters_pre_and_post_qc_invariants(self) -> None:
        pre = pd.read_csv(DATA / "shape" / "cell_clusters.csv")
        self.assertEqual(len(pre), 436)
        self.assertEqual(pre["medium"].value_counts().to_dict(), {MEDIA[0]: 275, MEDIA[1]: 161})
        self.assertTrue(pre[["file", "cell_id"]].drop_duplicates().shape[0] == len(pre))
        self.assertTrue((pre["width_um"] >= MIN_WIDTH_UM).all())
        self.assertTrue((pre["primary_area"] >= MIN_AREA_PX).all())
        self.assertTrue((pre["thickness_um"] <= MAX_THICKNESS_UM).all())

        kept = filter_kept(pre).sort_values(["file", "cell_id"]).reset_index(drop=True)
        expected = (
            pd.read_csv(DATA / "shape" / "cell_clusters_postQC.csv")
            .sort_values(["file", "cell_id"])
            .reset_index(drop=True)
        )
        self.assertEqual(len(kept), 424)
        pd.testing.assert_frame_equal(expected, kept, check_exact=False)


class LabelsAndQcTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.cluster_mod = _load_script("05_cluster_cell_shapes.py")

    def test_geometric_override_matching_handles_shifted_ids_and_warns_when_missing(self) -> None:
        rows = []
        for (file_name, cell_id), (cy, cx, area) in EXCLUDE_GEOMETRY.items():
            rows.append(
                {
                    "file": file_name,
                    "cell_id": cell_id + 1000,
                    "centroid_y": cy + 1.5,
                    "centroid_x": cx - 1.5,
                    "area_px": int(round(area * 1.05)),
                    "n_arms": 2,
                    "morphotype": "oval-like",
                }
            )
        for (file_name, cell_id), (cy, cx, area) in FORCE_TRIRADIATE_GEOMETRY.items():
            rows.append(
                {
                    "file": file_name,
                    "cell_id": cell_id + 1000,
                    "centroid_y": cy - 1.0,
                    "centroid_x": cx + 1.0,
                    "area_px": int(round(area * 0.95)),
                    "n_arms": 2,
                    "morphotype": "fusiform-like",
                }
            )
        df = pd.DataFrame(rows)
        excl, force = match_overrides_by_geometry(df)
        self.assertEqual(len(excl), len(EXCLUDE))
        self.assertEqual(len(force), len(FORCE_TRIRADIATE))
        kept = filter_kept(df, match_by_geometry=True)
        self.assertEqual(len(kept), len(FORCE_TRIRADIATE))
        self.assertTrue((kept["shape"] == "triradiate").all())

        with self.assertWarns(RuntimeWarning):
            match_overrides_by_geometry(df.iloc[:-1])

    def test_verify_qc_raises_or_warns_with_skip_flag(self) -> None:
        pre = pd.read_csv(DATA / "shape" / "cell_clusters.csv").rename(
            columns={"primary_area": "area_px"}
        )
        expected_kept = self.cluster_mod.verify_pre_qc_against_reference(pre, skip=False)
        self.assertEqual(expected_kept, 424)
        self.cluster_mod.verify_post_qc_count(pre.iloc[:424], 424, skip=False)

        shifted = pre.copy()
        target = (shifted["file"] == "105518_F2_SW_001") & (shifted["cell_id"] == 12)
        shifted.loc[target, "cell_id"] = 999999
        with self.assertRaises(RuntimeError):
            self.cluster_mod.verify_pre_qc_against_reference(shifted, skip=False)
        with self.assertWarns(RuntimeWarning):
            self.cluster_mod.verify_pre_qc_against_reference(shifted, skip=True)

        with self.assertRaises(RuntimeError):
            self.cluster_mod.verify_post_qc_count(pre.iloc[:423], 424, skip=False)
        with self.assertWarns(RuntimeWarning):
            self.cluster_mod.verify_post_qc_count(pre.iloc[:423], 424, skip=True)

    def test_verify_pre_qc_rejects_swapped_equal_area_ids_at_shifted_centroids(self) -> None:
        pre = pd.read_csv(DATA / "shape" / "cell_clusters.csv").rename(
            columns={"primary_area": "area_px"}
        )
        # Attach reference centroids for all 22 override keys (and defaults elsewhere)
        pre["centroid_y"] = 100.0
        pre["centroid_x"] = 100.0
        for refs in (EXCLUDE_GEOMETRY, FORCE_TRIRADIATE_GEOMETRY):
            for (fname, cid), (cy, cx, _area) in refs.items():
                mask = (pre["file"] == fname) & (pre["cell_id"] == cid)
                pre.loc[mask, "centroid_y"] = cy
                pre.loc[mask, "centroid_x"] = cx

        self.assertEqual(self.cluster_mod.verify_pre_qc_against_reference(pre, skip=False), 424)

        # Swap two rows so both keep exact reference area_px? Even simpler: shift one
        # override's centroid > 3 px while preserving exact area_px (simulating swapped
        # equal-area masks at different positions).
        swapped = pre.copy()
        target_key = ("105518_F2_SW_001", 12)
        tmask = (swapped["file"] == target_key[0]) & (swapped["cell_id"] == target_key[1])
        swapped.loc[tmask, "centroid_y"] += 10.0
        with self.assertRaises(RuntimeError):
            self.cluster_mod.verify_pre_qc_against_reference(swapped, skip=False)
        with self.assertWarns(RuntimeWarning):
            self.cluster_mod.verify_pre_qc_against_reference(swapped, skip=True)

    def test_same_partition_requires_full_bijection(self) -> None:
        self.assertTrue(self.cluster_mod._same_partition([0, 0, 1, 2], [2, 2, 0, 1]))
        self.assertFalse(self.cluster_mod._same_partition([0, 0, 1, 2], [0, 0, 1, 1]))
        self.assertFalse(self.cluster_mod._same_partition([0, 0, 1, 1], [0, 0, 1, 2]))

    def test_from_table_writes_custom_output_path(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            out_csv = Path(tmpdir) / "nested" / "post_qc.csv"
            with mock.patch.object(
                sys,
                "argv",
                ["05_cluster_cell_shapes.py", "--from-table", "--out", str(out_csv)],
            ):
                self.cluster_mod.main()
            self.assertTrue(out_csv.is_file())
            written = pd.read_csv(out_csv)
            self.assertEqual(len(written), 424)


class ConfigAndPlottingEdgeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.supp1_mod = _load_script("plotting/plot_supp1_spot_rois.py")
        cls.fig2_mod = _load_script("plotting/plot_fig2_chloroplast_cy5.py")
        cls.fig3_mod = _load_script("plotting/plot_fig3_shape_clusters.py")
        cls.spot_mod = _load_script("02_quantify_spot_assays.py")

    def test_medium_of_resolves_all_brightfield_and_cy5_fields(self) -> None:
        bf_count = 0
        for medium, names in FIELDS.items():
            for name in names:
                bf_count += 1
                self.assertEqual(medium_of(name), medium)
                self.assertEqual(medium_of(bia_safe_name(name)), medium)
        self.assertEqual(bf_count, 9)

        cy5_count = 0
        for medium, names in CY5_FIELDS.items():
            for name in names:
                cy5_count += 1
                self.assertEqual(medium_of(name), medium)
                self.assertEqual(medium_of(bia_safe_name(name)), medium)
        self.assertEqual(cy5_count, 8)

        with self.assertRaises(KeyError):
            medium_of("unknown_field_001")

    def test_fig2_ylim_matches_published_floor_and_all_210_stats(self) -> None:
        raw = pd.read_csv(DATA / "chloroplast_cy5_intensity.csv")
        objects = pd.DataFrame(
            {
                "medium": raw.file.map(lambda name: MEDIA[1] if "Peptone" in name else MEDIA[0]),
                "cy5_mean": raw.mean_intensity,
            }
        )
        is_supp = (objects.medium == MEDIA[1]).to_numpy()
        reference = float(objects.loc[~is_supp, "cy5_mean"].median())
        normalized = (objects["cy5_mean"] / reference).to_numpy()
        self.assertEqual(len(normalized), 210)
        self.assertEqual(int((~is_supp).sum()), 131)
        self.assertEqual(int(is_supp.sum()), 79)
        self.assertEqual(int((normalized < 0.35).sum()), 3)
        self.assertEqual(
            int(round(mannwhitneyu(normalized[~is_supp], normalized[is_supp]).statistic)), 7882
        )

        captured_ylims: list[tuple[float, float]] = []

        with tempfile.TemporaryDirectory() as tmpdir:
            out_png = Path(tmpdir) / "fig2_chloroplast_cy5.png"
            orig_save = self.fig2_mod.save_figure

            def spy_save(fig, path, **kwargs):
                captured_ylims.append(fig.axes[0].get_ylim())
                return orig_save(fig, path, **kwargs)

            with (
                mock.patch.object(self.fig2_mod, "OUT_PNG", out_png),
                mock.patch.object(self.fig2_mod, "setup_style"),
                mock.patch.object(self.fig2_mod, "save_figure", side_effect=spy_save),
            ):
                self.fig2_mod.plot(objects)

            self.assertEqual(len(captured_ylims), 1)
            y_low, y_high = captured_ylims[0]
            self.assertEqual(y_low, 0.35)
            self.assertGreaterEqual(y_high, float(normalized.max()))

    def test_spot_assay_quantify_synthetic_2d_and_3d_and_blank_plate_error(self) -> None:
        def _make_plate(shape: tuple[int, ...], blank: bool = False) -> np.ndarray:
            img = np.full(shape, 1000.0, dtype=np.float32)
            if not blank:
                yy, xx = np.ogrid[: shape[0], : shape[1]]
                row_ys = [485.0, 625.0, 770.0, 915.0]
                for ry in row_ys:
                    for col in range(2):
                        rx = 270.0 + col * 115.0
                        spot = ((yy - ry) ** 2 + (xx - rx) ** 2) <= 22.0**2
                        if len(shape) == 3:
                            img[spot, 0] = 10000.0
                        else:
                            img[spot] = 10000.0
            return img

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            for idx, (medium, _plate, fname) in enumerate(self.spot_mod.PLATES):
                # Mix 2D and 3D TIFF inputs across plates
                shape = (1200, 1100) if idx % 2 == 0 else (1200, 1100, 3)
                arr = _make_plate(shape, blank=(medium == "Marine Broth"))
                tifffile.imwrite(tmp / fname, arr)

            table = self.spot_mod.quantify(tmp)
            self.assertEqual(len(table), 192)

            # Blank non-Marine-Broth plate must raise a clear ValueError
            tifffile.imwrite(tmp / "f2429p1cy5.tif", _make_plate((1200, 1100), blank=True))
            with self.assertRaises(ValueError):
                self.spot_mod.quantify(tmp)

    def test_fig3_empty_gallery_band_and_rebuild_gallery_guard(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fake_data = tmp / "data"
            fake_shape = fake_data / "shape"
            fake_results = tmp / "results"
            fake_masks = tmp / "original_masks"
            fake_shape.mkdir(parents=True)
            fake_results.mkdir(parents=True)
            fake_masks.mkdir(parents=True)

            # Copy committed tables/outlines so plot_fig3 runs fast without touching repo files
            for fn in ("cell_clusters.csv", "cell_clusters_postQC.csv", "cell_outlines.npz"):
                (fake_shape / fn).write_bytes((DATA / "shape" / fn).read_bytes())
            (fake_data / "hand_counts.csv").write_bytes((DATA / "hand_counts.csv").read_bytes())

            # Seed an all-zero cluster_crops.npy in fake_results to exercise empty-band guard
            empty_sheet = np.zeros((3 * 160, 8 * 160), dtype=float)
            np.save(fake_results / "cluster_crops.npy", empty_sheet)
            for fn in ("cell_clusters.csv", "cell_clusters_postQC.csv", "cell_outlines.npz"):
                (fake_results / fn).write_bytes((DATA / "shape" / fn).read_bytes())

            out_png = tmp / "fig3.png"
            with (
                mock.patch("phaeo_pleo.labels.DATA", fake_data),
                mock.patch.object(self.fig3_mod, "DATA", fake_data),
                mock.patch.object(self.fig3_mod, "RESULTS", fake_results),
                mock.patch.object(self.fig3_mod, "OUT_PNG", out_png),
                mock.patch.object(self.fig3_mod, "setup_style"),
                mock.patch.object(sys, "argv", ["plot_fig3_shape_clusters.py", "--from-results"]),
            ):
                self.fig3_mod.main()
            self.assertTrue(out_png.is_file())

            # Test PHAEO_MASKS guard: without --rebuild-gallery, writes to results/ and
            # preserves sentinel data/shape/cluster_crops.npy; with --rebuild-gallery, updates data/
            sentinel = np.full((3 * 160, 8 * 160), 42.0)
            np.save(fake_shape / "cluster_crops.npy", sentinel)
            rebuilt_mock = np.ones((3 * 160, 8 * 160), dtype=float)
            rebuilt_mock[:10, :10] = 1.0
            (fake_results / "cluster_crops.npy").unlink()

            with (
                mock.patch("phaeo_pleo.labels.DATA", fake_data),
                mock.patch.object(self.fig3_mod, "DATA", fake_data),
                mock.patch.object(self.fig3_mod, "RESULTS", fake_results),
                mock.patch.object(self.fig3_mod, "OUT_PNG", out_png),
                mock.patch.object(self.fig3_mod, "setup_style"),
                mock.patch.object(self.fig3_mod, "example_sheet", return_value=rebuilt_mock),
                mock.patch.dict(os.environ, {"PHAEO_MASKS": str(fake_masks)}),
                mock.patch.object(sys, "argv", ["plot_fig3_shape_clusters.py"]),
            ):
                self.fig3_mod.main()
            self.assertTrue((fake_results / "cluster_crops.npy").is_file())
            np.testing.assert_array_equal(
                np.load(fake_shape / "cluster_crops.npy", allow_pickle=False),
                sentinel,
            )

            with (
                mock.patch("phaeo_pleo.labels.DATA", fake_data),
                mock.patch.object(self.fig3_mod, "DATA", fake_data),
                mock.patch.object(self.fig3_mod, "RESULTS", fake_results),
                mock.patch.object(self.fig3_mod, "OUT_PNG", out_png),
                mock.patch.object(self.fig3_mod, "setup_style"),
                mock.patch.object(self.fig3_mod, "example_sheet", return_value=rebuilt_mock),
                mock.patch.dict(os.environ, {"PHAEO_MASKS": str(fake_masks)}),
                mock.patch.object(
                    sys, "argv", ["plot_fig3_shape_clusters.py", "--rebuild-gallery"]
                ),
            ):
                self.fig3_mod.main()
            np.testing.assert_array_equal(
                np.load(fake_shape / "cluster_crops.npy", allow_pickle=False),
                rebuilt_mock,
            )

    def test_resolve_raw_path_handles_plus_and_bia_subdirs(self) -> None:
        self.assertEqual(
            bia_safe_name("105518_F2+Peptone_YeastExtract_SW_001"),
            "105518_F2_plus_Peptone_YeastExtract_SW_001",
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir)
            sub = root / "brightfield_morphology_time_series"
            sub.mkdir()
            target = sub / "105518_F2_plus_Peptone_YeastExtract_SW_001.nd2"
            target.write_bytes(b"nd2")
            resolved = resolve_raw_path(
                "105518_F2+Peptone_YeastExtract_SW_001.nd2",
                raw_dir=root,
            )
            self.assertEqual(resolved, target)

    def test_plot_supp1_renders_with_synthetic_tiffs_and_checks_missing_results(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            raw_dir = tmp / "raw"
            raw_dir.mkdir()
            img = np.full((128, 128), 200, dtype=np.uint16)
            for _short, _med, plates in self.supp1_mod.LAYOUT:
                for tiff_name, _plate in plates:
                    tifffile.imwrite(raw_dir / tiff_name, img)

            spot_csv = DATA / "spot_assay_cy5_quantification.csv"
            out_png = tmp / "supp1_spot_rois.png"
            with (
                mock.patch.object(self.supp1_mod, "OUT_PNG", out_png),
                mock.patch.object(self.supp1_mod, "setup_style"),
            ):
                self.supp1_mod.plot(raw_dir, spot_csv=spot_csv)
            for ext in (".png", ".svg", ".pdf"):
                self.assertTrue(out_png.with_suffix(ext).is_file())

            with (
                mock.patch.object(self.supp1_mod, "RESULTS_SPOT_CSV", tmp / "missing.csv"),
                mock.patch.object(
                    sys,
                    "argv",
                    ["plot_supp1_spot_rois.py", str(raw_dir), "--from-results"],
                ),
                self.assertRaises(FileNotFoundError),
            ):
                self.supp1_mod.main()


class DownloadRawDataTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.mod = _load_script("01_download_raw_data.py")

    def test_download_http_atomic_and_verifies_content_length(self) -> None:
        class FakeResponse(io.BytesIO):
            def __init__(self, payload: bytes, content_length: str | None) -> None:
                super().__init__(payload)
                self.headers = (
                    {"Content-Length": content_length} if content_length is not None else {}
                )

            def __enter__(self):
                return self

            def __exit__(self, *args):
                self.close()

        with tempfile.TemporaryDirectory() as tmpdir:
            dest = Path(tmpdir) / "105518_F2+Peptone_YeastExtract_SW_001.tif"
            with mock.patch.object(
                self.mod.urllib.request,
                "urlopen",
                return_value=FakeResponse(b"abc", "10"),
            ):
                with self.assertRaises(OSError):
                    self.mod.download_http("https://example.org/file.tif", dest)
            self.assertFalse(dest.exists())
            self.assertFalse(dest.with_name(f"{dest.name}.part").exists())

            with mock.patch.object(
                self.mod.urllib.request,
                "urlopen",
                return_value=FakeResponse(b"hello!", "6"),
            ):
                self.mod.download_http("https://example.org/file.tif", dest)
            self.assertEqual(dest.read_bytes(), b"hello!")
            alt = dest.with_name("105518_F2_plus_Peptone_YeastExtract_SW_001.tif")
            self.assertTrue(alt.is_symlink() or alt.exists())

    def test_download_masks_from_bia_urls_and_cli_flag(self) -> None:
        seen_urls: list[str] = []

        def fake_download(url: str, dest: Path) -> None:
            seen_urls.append(url)
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(b"tif")

        with tempfile.TemporaryDirectory() as tmpdir:
            masks_dir = Path(tmpdir) / "masks"
            with mock.patch.object(self.mod, "download_http", side_effect=fake_download):
                paths = self.mod.download_masks_from_bia("S-BIAD4366", masks_dir=masks_dir)
            self.assertEqual(len(paths), 9)
            self.assertTrue(
                all(
                    u.startswith(
                        "https://www.ebi.ac.uk/biostudies/files/S-BIAD4366/"
                        "brightfield_morphology_time_series/processed/"
                    )
                    and u.endswith(".tif")
                    for u in seen_urls
                )
            )
            self.assertTrue(
                any("105518_F2_plus_Peptone_YeastExtract_SW_001.tif" in u for u in seen_urls)
            )

        with (
            mock.patch.object(self.mod, "download_from_bia") as mock_bia,
            mock.patch.object(
                sys, "argv", ["01_download_raw_data.py", "--source", "bia", "--masks"]
            ),
        ):
            self.mod.main()
        mock_bia.assert_called_once_with("S-BIAD4366", include_masks=True)

    def test_s3_source_requires_env_vars(self) -> None:
        with (
            mock.patch.object(self.mod.config, "S3_SESSION", None),
            mock.patch.object(self.mod.config, "S3_ORIGINAL_RESULTS", None),
            mock.patch.dict(os.environ, {}, clear=True),
            mock.patch.object(sys, "argv", ["01_download_raw_data.py", "--source", "s3"]),
            self.assertRaises(RuntimeError),
        ):
            self.mod.main()


if __name__ == "__main__":
    unittest.main()
