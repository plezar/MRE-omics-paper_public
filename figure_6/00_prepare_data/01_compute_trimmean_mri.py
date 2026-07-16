#!/usr/bin/env python3
"""
Build teacher-model MRI features from whole-volume 3x3x3 trimmed-mean maps.

Workflow:
1. Discover eligible 3D MRI sequences from the Figure_1 MRI manifest.
2. For each patient/sequence, apply the Figure_1 trimmed-mean filter and
   standardization in memory.
3. For each `dil_rroiN` mask, read the filtered MRI values at ROI voxels.
   If a ROI spans multiple voxels, average those filtered voxel values.
4. Write long and wide CSV tables for downstream teacher-model training,
   including both raw and z-scored trimmed-mean variants.

Example:
  python Figure_6/00_prepare_data/01_compute_trimmean_mri.py
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
from scipy.ndimage import maximum_filter, minimum_filter, uniform_filter


MR_DATA_DIR = Path("data/raw/mri")
MANIFEST_PATH = None
DIL_SIZE = 3
ROI_FILE_RE = re.compile(r"dil_rroi(\d+)\.nii(?:\.gz)?$")
DEFAULT_EXCLUDE_SUBSTRINGS = (
    "roi",
    "seg",
    "mask",
    "profile",
    "posteriors",
    "quantification",
    "net",
    "healthy",
    "zscore",
)
SEGMENTATION_SEQ = "Segmentation"
SEQUENCE_PATHS = {
    "ADC_wmnorm_mean": Path("ADC.nii.gz"),
    "MTT_wmnorm_mean": Path("MTT.nii.gz"),
    "CBF_wmnorm_mean": Path("CBF.nii.gz"),
    "CBV_wmnorm_mean": Path("CBV.nii.gz"),
    "FA_wmnorm_mean": Path("FA.nii.gz"),
    "Flair_wmnorm_mean": Path("Flair.nii.gz"),
    "K2_wmnorm_mean": Path("K2.nii.gz"),
    "T1_wmnorm_mean": Path("T1.nii.gz"),
    "T1c_wmnorm_mean": Path("T1c.nii.gz"),
    "T2_wmnorm_mean": Path("T2.nii.gz"),
    "MRE_Gabs_wmnorm_mean": Path("MRE/Gabs.nii"),
    "MRE_Gd_wmnorm_mean": Path("MRE/Gd.nii"),
    "MRE_Gl_wmnorm_mean": Path("MRE/Gl.nii"),
    "MRE_Y_wmnorm_mean": Path("MRE/Y.nii"),
    "VAI_vessel_size_image_wmnorm_mean": Path("VAI/VAI_vessel_size_image.nii.gz"),
    "VAI_peak_shift_image_wmnorm_mean": Path("VAI/VAI_peak_shift_image.nii.gz"),
    SEGMENTATION_SEQ: Path("Segmentation.nii.gz"),
}
UNNORMALIZED_SEQUENCES = {
    "ADC_wmnorm_mean", "FA_wmnorm_mean", "MTT_wmnorm_mean",
    "VAI_vessel_size_image_wmnorm_mean", "VAI_peak_shift_image_wmnorm_mean",
}


def parse_args() -> argparse.Namespace:
    results_dir = Path("data/intermediate/figure_6")
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--mr-data-dir",
        type=Path,
        default=MR_DATA_DIR,
        help=f"MRI data root (default: {MR_DATA_DIR})",
    )
    parser.add_argument(
        "--manifest-path",
        type=Path,
        default=MANIFEST_PATH,
        help="Optional MRI manifest parquet; by default, discover public MRI inputs",
    )
    parser.add_argument(
        "--out-long",
        type=Path,
        default=results_dir / "teacher_model_trimmean_long.csv",
        help="Long-format teacher table output",
    )
    parser.add_argument(
        "--out-wide",
        type=Path,
        default=results_dir / "teacher_model_trimmean_wide.csv",
        help="Wide teacher table output",
    )
    parser.add_argument(
        "--out-volume-log",
        type=Path,
        default=results_dir / "teacher_model_trimmean_volume_log.csv",
        help="CSV logging saved or reused filtered volumes",
    )
    parser.add_argument(
        "--patients",
        nargs="*",
        default=None,
        help="Optional patient subset",
    )
    parser.add_argument(
        "--include-seq",
        nargs="*",
        default=None,
        help="Optional exact sequence subset",
    )
    parser.add_argument(
        "--exclude-seq",
        nargs="*",
        default=(),
        help="Optional exact sequence names to exclude",
    )
    return parser.parse_args()


def read_manifest(path: Path) -> pd.DataFrame:
    manifest = pd.read_parquet(path)
    manifest["patient"] = manifest["patient"].astype("string")
    manifest["seq"] = manifest["seq"].astype("string")
    manifest["path"] = manifest["path"].astype("string")
    return manifest


def build_public_manifest(mr_data_dir: Path) -> pd.DataFrame:
    rows = []
    for patient_dir in sorted(path for path in mr_data_dir.iterdir() if path.is_dir()):
        for seq, relative_path in SEQUENCE_PATHS.items():
            path = patient_dir / relative_path
            rows.append({"patient": patient_dir.name, "seq": seq, "path": path, "exists": path.exists()})
    return pd.DataFrame(rows)


def is_metric_sequence(seq: str) -> bool:
    seq_lower = seq.lower()
    if any(token in seq_lower for token in DEFAULT_EXCLUDE_SUBSTRINGS):
        return False
    if seq_lower.endswith("_processed"):
        return False
    if "trimmean3d" in seq_lower:
        return False
    return True


def discover_metric_sequences(
    manifest: pd.DataFrame,
    include_seq: list[str] | None,
    exclude_seq: list[str] | tuple[str, ...],
) -> list[str]:
    existing = manifest.loc[manifest["exists"], "seq"].dropna().tolist()
    unique_existing = sorted(set(str(seq) for seq in existing))
    if include_seq:
        wanted = sorted(set(include_seq))
    else:
        wanted = [seq for seq in unique_existing if is_metric_sequence(seq)]
    exclude_set = set(exclude_seq)
    return [seq for seq in wanted if seq not in exclude_set]


def discover_roi_ids(mni_root: Path) -> list[int]:
    rois_dir = mni_root / "rois"
    if not rois_dir.is_dir():
        return []

    roi_ids: set[int] = set()
    for path in rois_dir.iterdir():
        match = ROI_FILE_RE.fullmatch(path.name)
        if match:
            roi_ids.add(int(match.group(1)))
    return sorted(roi_ids)


def first_existing(paths: list[Path]) -> Path | None:
    for path in paths:
        if path.exists():
            return path
    return None


def load_bool_mask(path: Path) -> np.ndarray:
    img = nib.load(str(path))
    data = img.get_fdata(dtype=np.float32)
    if data.ndim != 3:
        raise ValueError(f"Expected 3D ROI mask, got shape={data.shape} for {path}")
    return data > 0


def load_dil_roi_mask(mni_root: Path, roi_id: int) -> tuple[np.ndarray, Path]:
    rois_dir = mni_root / "rois"
    candidates = [
        rois_dir / f"dil_rroi{roi_id}.nii.gz",
        rois_dir / f"dil_rroi{roi_id}.nii",
    ]
    roi_path = first_existing(candidates)
    if roi_path is None:
        raise FileNotFoundError(f"Missing dil_rroi for patient root: {mni_root}, roi={roi_id}")
    return load_bool_mask(roi_path), roi_path


def load_segmentation_mask(segmentation_path: Path) -> np.ndarray:
    img = nib.load(str(segmentation_path))
    data = img.get_fdata(dtype=np.float32)
    if data.ndim != 3:
        raise ValueError(
            f"Expected 3D segmentation volume, got shape={data.shape} for {segmentation_path}"
        )
    return np.isfinite(data) & (data != 0)


def trimmed_mean_filter_3d(volume: np.ndarray) -> np.ndarray:
    # Same trimmed-mean filter used in Figure_1/02_preprocess_volumes/02_normalize_nawm.py.
    volume = np.asarray(volume, dtype=np.float32)
    local_mean = uniform_filter(volume, size=DIL_SIZE, mode="nearest")
    local_total = local_mean * (DIL_SIZE ** 3)
    local_min = minimum_filter(volume, size=DIL_SIZE, mode="nearest")
    local_max = maximum_filter(volume, size=DIL_SIZE, mode="nearest")
    return (local_total - local_min - local_max) / float((DIL_SIZE ** 3) - 2)


def standardize_volume(
    volume: np.ndarray,
    reference_mask: np.ndarray | None = None,
) -> tuple[np.ndarray, float, float, int]:
    volume = np.asarray(volume, dtype=np.float32)
    finite_mask = np.isfinite(volume)
    nonzero_mask = volume != 0
    stats_mask = finite_mask & nonzero_mask
    if reference_mask is not None:
        reference_mask = np.asarray(reference_mask, dtype=bool)
        if reference_mask.shape != volume.shape:
            raise ValueError(
                f"Reference mask shape mismatch: volume_shape={volume.shape}, "
                f"mask_shape={reference_mask.shape}"
            )
        stats_mask &= reference_mask

    # Estimate z-score parameters from finite, non-zero voxels only.
    n_valid = int(np.count_nonzero(stats_mask))
    if n_valid == 0:
        return np.zeros(volume.shape, dtype=np.float32), np.nan, np.nan, 0

    stats_values = volume[stats_mask]
    mean_val = float(np.mean(stats_values))
    std_val = float(np.std(stats_values))

    standardized = np.zeros(volume.shape, dtype=np.float32)
    if std_val == 0:
        standardized[stats_mask] = 0.0
    else:
        standardized[stats_mask] = (stats_values - mean_val) / std_val

    return standardized, mean_val, std_val, n_valid


def compute_trimmean_volumes(
    metric_path: Path,
    seq: str,
    segmentation_mask: np.ndarray,
    normalization_mask: np.ndarray,
) -> dict[str, object]:
    metric = nib.load(str(metric_path)).get_fdata(dtype=np.float32)
    if metric.ndim != 3:
        return {
            "raw_status": "skipped_non_3d",
            "zscore_status": "skipped_non_3d",
            "shape": metric.shape,
            "zscore_mean": np.nan,
            "zscore_std": np.nan,
            "zscore_voxels": 0,
        }
    if seq not in UNNORMALIZED_SEQUENCES:
        values = metric[normalization_mask & np.isfinite(metric) & (metric != 0)]
        if values.size == 0:
            raise ValueError(f"No finite, non-zero normalization-mask voxels for {metric_path}")
        metric = metric / np.mean(values)
    raw_volume = trimmed_mean_filter_3d(metric)
    zscore_volume, zscore_mean, zscore_std, zscore_voxels = standardize_volume(
        raw_volume,
        reference_mask=segmentation_mask,
    )

    return {
        "raw_status": "computed",
        "zscore_status": "computed",
        "shape": metric.shape,
        "zscore_mean": zscore_mean,
        "zscore_std": zscore_std,
        "zscore_voxels": zscore_voxels,
        "raw_volume": raw_volume,
        "zscore_volume": zscore_volume,
    }


def append_teacher_row(
    rows: list[dict[str, object]],
    patient: str,
    roi_id: int,
    seq: str,
    seq_output: str,
    volume: np.ndarray,
    roi_mask: np.ndarray,
    roi_path: Path,
    metric_path: Path,
    trimmean_metric_path: str,
) -> None:
    value, n_valid = roi_average(volume[roi_mask])
    rows.append(
        {
            "PatientCode": patient,
            "ROIs": roi_id,
            "SampleCode": f"{patient}-{roi_id}",
            "seq": seq,
            "seq_output": seq_output,
            "teacher_value": value,
            "roi_voxels": int(np.count_nonzero(roi_mask)),
            "valid_voxels": n_valid,
            "roi_path": str(roi_path),
            "metric_path": str(metric_path),
            "trimmean_metric_path": trimmean_metric_path,
        }
    )


def roi_average(values: np.ndarray) -> tuple[float, int]:
    values = np.asarray(values, dtype=np.float32)
    values = values[np.isfinite(values)]
    if values.size == 0:
        return np.nan, 0
    return float(np.mean(values)), int(values.size)


def build_tables(
    manifest: pd.DataFrame,
    mr_data_dir: Path,
    sequences: list[str],
    patients: list[str] | None,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    manifest_existing = manifest.loc[manifest["exists"]].copy()
    patient_groups = dict(tuple(manifest_existing.groupby("patient", sort=True)))
    wanted_patients = sorted(patients) if patients else sorted(patient_groups.keys())

    teacher_rows: list[dict[str, object]] = []
    volume_rows: list[dict[str, object]] = []

    for patient in wanted_patients:
        patient_manifest = patient_groups.get(patient)
        if patient_manifest is None:
            print(f"[skip] patient missing from manifest: {patient}")
            continue

        mni_root = mr_data_dir / patient
        roi_ids = discover_roi_ids(mni_root)
        if not roi_ids:
            print(f"[skip] no dil_rroi masks found for {patient}")
            continue

        roi_cache: dict[int, tuple[np.ndarray, Path]] = {}
        for roi_id in roi_ids:
            roi_cache[roi_id] = load_dil_roi_mask(mni_root, roi_id)

        seq_to_path = {
            str(seq): Path(path)
            for seq, path in zip(patient_manifest["seq"], patient_manifest["path"])
        }

        segmentation_path = seq_to_path.get(SEGMENTATION_SEQ)
        if segmentation_path is None:
            print(f"[skip] missing segmentation for {patient}")
            continue

        segmentation_mask = load_segmentation_mask(segmentation_path)
        if not np.any(segmentation_mask):
            print(f"[skip] empty segmentation mask for {patient}: {segmentation_path}")
            continue
        norm_mask_path = mni_root / "norm_mask.nii.gz"
        if not norm_mask_path.exists():
            print(f"[skip] missing normalization mask for {patient}")
            continue
        normalization_mask = load_bool_mask(norm_mask_path)

        present_sequences = [seq for seq in sequences if seq in seq_to_path]
        print(f"[{patient}] rois={len(roi_ids)} seqs={len(present_sequences)}")

        for seq in present_sequences:
            metric_path = seq_to_path[seq]
            volume_info = compute_trimmean_volumes(
                metric_path,
                seq=seq,
                segmentation_mask=segmentation_mask,
                normalization_mask=normalization_mask,
            )

            volume_rows.append(
                {
                    "PatientCode": patient,
                    "seq": seq,
                    "metric_path": str(metric_path),
                    "trimmean_metric_path": "in_memory",
                    "trimmean_zscore_metric_path": "in_memory",
                    "raw_status": volume_info["raw_status"],
                    "zscore_status": volume_info["zscore_status"],
                    "shape": None if volume_info["shape"] is None else str(volume_info["shape"]),
                    "zscore_mean": volume_info["zscore_mean"],
                    "zscore_std": volume_info["zscore_std"],
                    "zscore_voxels": volume_info["zscore_voxels"],
                }
            )

            if volume_info["raw_status"] == "skipped_non_3d":
                print(f"[skip] non-3D sequence for {patient}: {seq} -> shape={volume_info['shape']}")
                continue

            filtered_raw = volume_info["raw_volume"]
            filtered_zscore = volume_info["zscore_volume"]
            for roi_id in roi_ids:
                roi_mask, roi_path = roi_cache[roi_id]
                if roi_mask.shape != filtered_raw.shape:
                    print(
                        "[skip] shape mismatch",
                        f"patient={patient}",
                        f"roi={roi_id}",
                        f"seq={seq}",
                        f"roi_shape={roi_mask.shape}",
                        f"metric_shape={filtered_raw.shape}",
                    )
                    continue

                append_teacher_row(
                    rows=teacher_rows,
                    patient=patient,
                    roi_id=roi_id,
                    seq=seq,
                    seq_output=f"{seq}_trimmean3d",
                    volume=filtered_raw,
                    roi_mask=roi_mask,
                    roi_path=roi_path,
                    metric_path=metric_path,
                    trimmean_metric_path="in_memory",
                )
                append_teacher_row(
                    rows=teacher_rows,
                    patient=patient,
                    roi_id=roi_id,
                    seq=seq,
                    seq_output=f"{seq}_trimmean3d_zscore",
                    volume=filtered_zscore,
                    roi_mask=roi_mask,
                    roi_path=roi_path,
                    metric_path=metric_path,
                    trimmean_metric_path="in_memory",
                )

    if not teacher_rows:
        raise RuntimeError("No teacher-model rows were generated.")

    long_df = pd.DataFrame(teacher_rows).sort_values(["PatientCode", "ROIs", "seq"]).reset_index(drop=True)
    wide_df = (
        long_df.pivot_table(
            index=["PatientCode", "ROIs", "SampleCode"],
            columns="seq_output",
            values="teacher_value",
            aggfunc="first",
        )
        .reset_index()
        .sort_values(["PatientCode", "ROIs"])
        .reset_index(drop=True)
    )
    wide_df.columns.name = None

    volume_log_df = pd.DataFrame(volume_rows).sort_values(["PatientCode", "seq"]).reset_index(drop=True)
    return long_df, wide_df, volume_log_df


def main() -> None:
    args = parse_args()
    manifest = read_manifest(args.manifest_path) if args.manifest_path else build_public_manifest(args.mr_data_dir)
    sequences = discover_metric_sequences(
        manifest=manifest,
        include_seq=args.include_seq,
        exclude_seq=args.exclude_seq,
    )
    if not sequences:
        raise RuntimeError("No metric sequences selected.")

    print(f"Using {len(sequences)} source metric sequences")
    long_df, wide_df, volume_log_df = build_tables(
        manifest=manifest,
        mr_data_dir=args.mr_data_dir,
        sequences=sequences,
        patients=args.patients,
    )

    for out_path in (args.out_long, args.out_wide, args.out_volume_log):
        out_path.parent.mkdir(parents=True, exist_ok=True)

    long_df.to_csv(args.out_long, index=False)
    wide_df.to_csv(args.out_wide, index=False)
    volume_log_df.to_csv(args.out_volume_log, index=False)

    print(f"Wrote long teacher table: {args.out_long} ({len(long_df)} rows)")
    print(f"Wrote wide teacher table: {args.out_wide} ({len(wide_df)} rows, {wide_df.shape[1]} columns)")
    print(f"Wrote volume log: {args.out_volume_log} ({len(volume_log_df)} rows)")


if __name__ == "__main__":
    main()
