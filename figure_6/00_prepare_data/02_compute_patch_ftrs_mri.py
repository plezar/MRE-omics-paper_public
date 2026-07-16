#!/usr/bin/env python3
"""
Build ROI-level first-order MRI patch features from 5x5x5 patches on `_wmnorm_mean` volumes.

For each patient/sequence:
1. Find existing 3D MRI volumes whose manifest `seq` ends with `_wmnorm_mean`.
2. For each `dil_rroiN` mask, compute the ROI centroid in voxel space.
3. Extract one centroid-centered 5x5x5 patch, clipped to volume bounds.
4. Compute standard first-order statistics on finite patch voxels.
5. Write long and wide CSV tables for downstream joins.

Example:
  python Figure_6/00_prepare_data/02_compute_patch_ftrs_mri.py
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
from scipy import stats


MR_DATA_DIR = Path("data/raw/mri")
MANIFEST_PATH = None
ROI_FILE_RE = re.compile(r"dil_rroi(\d+)\.nii(?:\.gz)?$")
STAT_NAMES = (
    "mean",
    "sd",
    "median",
    "min",
    "max",
    "range",
    "iqr",
    "skewness",
    "kurtosis",
    "entropy",
    "energy",
)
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
        default=results_dir / "teacher_model_patch_ftrs_long.csv",
        help="Long-format patch feature output",
    )
    parser.add_argument(
        "--out-wide",
        type=Path,
        default=results_dir / "teacher_model_patch_ftrs_wide.csv",
        help="Wide-format patch feature output",
    )
    parser.add_argument(
        "--patients",
        nargs="*",
        default=None,
        help="Optional patient subset",
    )
    parser.add_argument(
        "--patch-size",
        type=int,
        default=5,
        help="Cubical patch edge length in voxels (default: 5)",
    )
    parser.add_argument(
        "--seq-suffix",
        default="_wmnorm_mean",
        help="Only include manifest sequences ending with this suffix",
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


def discover_sequences(manifest: pd.DataFrame, seq_suffix: str) -> list[str]:
    existing = manifest.loc[manifest["exists"], "seq"].dropna().tolist()
    return sorted(set(str(seq) for seq in existing if str(seq).endswith(seq_suffix)))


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
        rois_dir / f"dil_rroi{roi_id}.nii",
        rois_dir / f"dil_rroi{roi_id}.nii.gz",
    ]
    roi_path = first_existing(candidates)
    if roi_path is None:
        raise FileNotFoundError(f"Missing dil_rroi for patient root: {mni_root}, roi={roi_id}")
    return load_bool_mask(roi_path), roi_path


def clip_patch_starts(
    centroid: np.ndarray,
    shape: tuple[int, int, int],
    patch_size: int,
) -> tuple[np.ndarray, np.ndarray]:
    half = (patch_size - 1) // 2
    center = np.round(centroid).astype(int)
    starts = center - half
    clipped = np.zeros(3, dtype=int)

    for dim in range(3):
        if shape[dim] < patch_size:
            clipped[dim] = 0
            continue
        start = int(starts[dim])
        if start < 0:
            start = 0
        if start + patch_size > shape[dim]:
            start = shape[dim] - patch_size
        clipped[dim] = start

    return clipped, center


def extract_patch(
    volume: np.ndarray,
    roi_mask: np.ndarray,
    patch_size: int,
) -> tuple[np.ndarray | None, np.ndarray | None, np.ndarray | None, str | None]:
    if volume.ndim != 3:
        return None, None, None, "non_3d_volume"

    if any(volume.shape[dim] < patch_size for dim in range(3)):
        return None, None, None, "volume_smaller_than_patch"

    coords = np.argwhere(roi_mask)
    if coords.size == 0:
        return None, None, None, "empty_roi_mask"

    centroid = coords.mean(axis=0)
    starts, _ = clip_patch_starts(centroid, volume.shape, patch_size)
    patch = volume[
        starts[0] : starts[0] + patch_size,
        starts[1] : starts[1] + patch_size,
        starts[2] : starts[2] + patch_size,
    ].copy()
    return patch, centroid, starts, None


def first_order_stats(patch: np.ndarray, n_bins: int = 32) -> dict[str, float]:
    values = np.asarray(patch, dtype=np.float64).ravel()
    values = values[np.isfinite(values)]
    if values.size == 0:
        return {name: np.nan for name in STAT_NAMES}

    mean_val = float(np.mean(values))
    sd_val = float(np.std(values, ddof=0))
    min_val = float(np.min(values))
    max_val = float(np.max(values))

    if values.size < 3 or np.all(values == values[0]):
        skewness = 0.0
        kurtosis = 0.0
    else:
        skewness = float(stats.skew(values, bias=False))
        kurtosis = float(stats.kurtosis(values, fisher=True, bias=False))

    if max_val == min_val:
        entropy = 0.0
        energy = 1.0
    else:
        breaks = np.linspace(min_val, max_val, n_bins + 1)
        hist, _ = np.histogram(values, bins=breaks)
        probs = hist.astype(np.float64) / hist.sum()
        probs_nonzero = probs[probs > 0]
        entropy = float(-np.sum(probs_nonzero * np.log(probs_nonzero)))
        energy = float(np.sum(probs**2))

    return {
        "mean": mean_val,
        "sd": sd_val,
        "median": float(np.median(values)),
        "min": min_val,
        "max": max_val,
        "range": float(max_val - min_val),
        "iqr": float(np.subtract(*np.percentile(values, [75, 25]))),
        "skewness": skewness,
        "kurtosis": kurtosis,
        "entropy": entropy,
        "energy": energy,
    }


def build_patch_column_name(seq: str, stat: str, patch_size: int) -> str:
    return f"{seq}_patch{patch_size}_{stat}"


def build_tables(
    manifest: pd.DataFrame,
    mr_data_dir: Path,
    sequences: list[str],
    patients: list[str] | None,
    patch_size: int,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    manifest_existing = manifest.loc[manifest["exists"]].copy()
    patient_groups = dict(tuple(manifest_existing.groupby("patient", sort=True)))
    wanted_patients = sorted(patients) if patients else sorted(patient_groups.keys())

    rows: list[dict[str, object]] = []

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
        normalization_mask = load_bool_mask(mni_root / "norm_mask.nii.gz")

        seq_to_path = {
            str(seq): Path(path)
            for seq, path in zip(patient_manifest["seq"], patient_manifest["path"])
        }
        present_sequences = [seq for seq in sequences if seq in seq_to_path]
        print(f"[{patient}] rois={len(roi_ids)} seqs={len(present_sequences)}")

        for seq in present_sequences:
            metric_path = seq_to_path[seq]
            img = nib.load(str(metric_path))
            volume = img.get_fdata(dtype=np.float32)
            if volume.ndim != 3:
                print(f"[skip] non-3D sequence for {patient}: {seq} -> shape={volume.shape}")
                continue
            if seq not in UNNORMALIZED_SEQUENCES:
                values = volume[normalization_mask & np.isfinite(volume) & (volume != 0)]
                if values.size == 0:
                    raise ValueError(f"No finite, non-zero normalization-mask voxels for {metric_path}")
                volume = volume / np.mean(values)

            for roi_id in roi_ids:
                roi_mask, roi_path = roi_cache[roi_id]
                if roi_mask.shape != volume.shape:
                    print(
                        "[skip] shape mismatch",
                        f"patient={patient}",
                        f"roi={roi_id}",
                        f"seq={seq}",
                        f"roi_shape={roi_mask.shape}",
                        f"metric_shape={volume.shape}",
                    )
                    continue

                patch, centroid, patch_start, error = extract_patch(volume, roi_mask, patch_size)
                if error is not None:
                    stats_dict = {name: np.nan for name in STAT_NAMES}
                    patch_voxels = 0
                else:
                    assert patch is not None
                    stats_dict = first_order_stats(patch)
                    patch_voxels = int(np.count_nonzero(np.isfinite(patch)))

                for stat_name in STAT_NAMES:
                    rows.append(
                        {
                            "PatientCode": patient,
                            "ROIs": roi_id,
                            "SampleCode": f"{patient}-{roi_id}",
                            "seq": seq,
                            "patch_stat": stat_name,
                            "feature": build_patch_column_name(seq, stat_name, patch_size),
                            "patch_value": stats_dict[stat_name],
                            "patch_voxels": patch_voxels,
                            "centroid_i": np.nan if centroid is None else float(centroid[0]),
                            "centroid_j": np.nan if centroid is None else float(centroid[1]),
                            "centroid_k": np.nan if centroid is None else float(centroid[2]),
                            "patch_start_i": np.nan if patch_start is None else int(patch_start[0]),
                            "patch_start_j": np.nan if patch_start is None else int(patch_start[1]),
                            "patch_start_k": np.nan if patch_start is None else int(patch_start[2]),
                            "roi_path": str(roi_path),
                            "metric_path": str(metric_path),
                        }
                    )

    if not rows:
        raise RuntimeError("No patch-feature rows were generated.")

    long_df = pd.DataFrame(rows).sort_values(
        ["PatientCode", "ROIs", "seq", "patch_stat"]
    ).reset_index(drop=True)

    wide_df = (
        long_df.pivot_table(
            index=["PatientCode", "ROIs", "SampleCode"],
            columns="feature",
            values="patch_value",
            aggfunc="first",
        )
        .reset_index()
        .sort_values(["PatientCode", "ROIs"])
        .reset_index(drop=True)
    )
    wide_df.columns.name = None

    return long_df, wide_df


def main() -> None:
    args = parse_args()
    manifest = read_manifest(args.manifest_path) if args.manifest_path else build_public_manifest(args.mr_data_dir)
    sequences = discover_sequences(manifest, args.seq_suffix)
    if not sequences:
        raise RuntimeError(f"No manifest sequences end with {args.seq_suffix!r}.")

    print(f"Using {len(sequences)} source metric sequences")
    long_df, wide_df = build_tables(
        manifest=manifest,
        mr_data_dir=args.mr_data_dir,
        sequences=sequences,
        patients=args.patients,
        patch_size=args.patch_size,
    )

    for out_path in (args.out_long, args.out_wide):
        out_path.parent.mkdir(parents=True, exist_ok=True)

    long_df.to_csv(args.out_long, index=False)
    wide_df.to_csv(args.out_wide, index=False)

    print(f"Wrote long patch features: {args.out_long} ({len(long_df)} rows)")
    print(f"Wrote wide patch features: {args.out_wide} ({len(wide_df)} rows, {wide_df.shape[1]} columns)")


if __name__ == "__main__":
    main()
