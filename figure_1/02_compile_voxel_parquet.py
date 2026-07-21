from pathlib import Path
import sys

import nibabel as nib
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

REPO_ROOT = Path.cwd()
if not (REPO_ROOT / "src").exists():
    REPO_ROOT = REPO_ROOT.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.mri import classify_mre_abnormality, normalize_by_mask

MRI_DATA_DIR = REPO_ROOT / "data/raw/mri"
OUTPUT_PATH = REPO_ROOT / "data/intermediate/figure_1/normalized_voxels_tumor.parquet"

SEQUENCES = [
    ("Gabs", Path("MRE/Gabs.nii"), "MRE_Gabs_wmnorm_mean"),
    ("HTS", Path("HTS.nii.gz"), "HTS"),
    ("Y", Path("MRE/Y.nii"), "MRE_Y_wmnorm_mean"),
    ("Gl", Path("MRE/Gl.nii"), "MRE_Gl_wmnorm_mean"),
    ("Gd", Path("MRE/Gd.nii"), "MRE_Gd_wmnorm_mean"),
    ("ADC", Path("ADC.nii.gz"), "ADC"),
    ("FA", Path("FA.nii.gz"), "FA"),
    ("CBV", Path("CBV.nii.gz"), "CBV_wmnorm_mean"),
    ("CBF", Path("CBF.nii.gz"), "CBF_wmnorm_mean"),
    ("MTT", Path("MTT.nii.gz"), "MTT"),
    ("K2", Path("K2.nii.gz"), "K2_wmnorm_mean"),
    (
        "VAI_vessel_size_image",
        Path("VAI/VAI_vessel_size_image.nii.gz"),
        "VAI_vessel_size_image",
    ),
    (
        "VAI_peak_shift_image",
        Path("VAI/VAI_peak_shift_image.nii.gz"),
        "VAI_peak_shift_image",
    ),
]

UNNORMALIZED = {
    "FA",
    "ADC",
    "MTT",
    "VAI_vessel_size_image",
    "VAI_peak_shift_image",
    "HTS",
}

REGION_NAME_MAP = {
    1: "necrosis",
    2: "edema",
    3: "CET",
}

OUTPUT_SCHEMA = pa.schema(
    [
        ("patient", pa.string()),
        ("seq", pa.string()),
        ("i", pa.int32()),
        ("j", pa.int32()),
        ("k", pa.int32()),
        ("value", pa.float32()),
        ("region_id", pa.int16()),
        ("region", pa.string()),
        ("net", pa.int8()),
        ("mre_profile", pa.int8()),
    ]
)


def check_geometry(img, reference_img, label):
    shape_ok = img.shape == reference_img.shape
    affine_ok = np.allclose(img.affine, reference_img.affine, rtol=1e-5, atol=1e-5)
    if not shape_ok or not affine_ok:
        raise ValueError(f"{label} geometry mismatch (shape_ok={shape_ok}, affine_ok={affine_ok})")


def load_volume(path):
    img = nib.load(str(path))
    return img, img.get_fdata(dtype=np.float32)


OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
if OUTPUT_PATH.exists():
    OUTPUT_PATH.unlink()

patients = sorted(path for path in MRI_DATA_DIR.iterdir() if path.is_dir())
writer = None
processed_pairs = 0
total_rows = 0

try:
    for patient_dir in patients:
        patient = patient_dir.name
        seg_path = patient_dir / "Segmentation.nii.gz"
        norm_mask_path = patient_dir / "norm_mask.nii.gz"

        if not seg_path.exists():
            raise FileNotFoundError(f"Segmentation not found: {seg_path}")
        if not norm_mask_path.exists():
            raise FileNotFoundError(f"Normalization mask not found: {norm_mask_path}")

        seg_img, seg_raw = load_volume(seg_path)
        norm_img, norm_raw = load_volume(norm_mask_path)
        check_geometry(norm_img, seg_img, f"{patient} norm_mask")

        seg = np.rint(seg_raw).astype(np.int16, copy=False)
        norm_mask = norm_raw > 0

        net = None
        net_path = patient_dir / "nCET_Segmentation.nii.gz"
        if net_path.exists():
            net_img, net_raw = load_volume(net_path)
            check_geometry(net_img, seg_img, f"{patient} nCET_Segmentation")
            net = np.rint(net_raw).astype(np.int16, copy=False)

        gabs_img, gabs = load_volume(patient_dir / "MRE/Gabs.nii")
        y_img, y = load_volume(patient_dir / "MRE/Y.nii")
        check_geometry(gabs_img, seg_img, f"{patient} Gabs")
        check_geometry(y_img, seg_img, f"{patient} Y")
        gabs = normalize_by_mask(gabs, norm_mask, method="mean")
        y = normalize_by_mask(y, norm_mask, method="mean")
        mre_profile = classify_mre_abnormality(gabs, y).astype(np.int16, copy=False)

        normalized_cache = {
            "Gabs": gabs,
            "Y": y,
        }

        for seq_name, relative_path, output_seq in SEQUENCES:
            metric_path = patient_dir / relative_path
            if not metric_path.exists():
                raise FileNotFoundError(f"{patient} {seq_name} not found: {metric_path}")

            metric_img, metric = load_volume(metric_path)
            check_geometry(metric_img, seg_img, f"{patient} {seq_name}")
            if seq_name in normalized_cache:
                metric = normalized_cache[seq_name]
            elif seq_name not in UNNORMALIZED:
                metric = normalize_by_mask(metric, norm_mask, method="mean")

            tumor_mask = seg > 0
            if not np.any(tumor_mask):
                raise RuntimeError(f"{patient} has no tumor voxels in Segmentation.nii.gz")

            i, j, k = np.where(tumor_mask)
            values = metric[tumor_mask].astype(np.float32, copy=False)
            region_ids = seg[tumor_mask].astype(np.int16, copy=False)
            region_names = np.array(
                [REGION_NAME_MAP.get(int(x), f"label_{int(x)}") for x in region_ids],
                dtype=object,
            )
            n = values.shape[0]
            if net is None:
                net_values = pa.nulls(n, type=pa.int8())
            else:
                net_values = net[tumor_mask].astype(np.int8, copy=False)

            table = pa.Table.from_pydict(
                {
                    "patient": np.full(n, patient, dtype=object),
                    "seq": np.full(n, output_seq, dtype=object),
                    "i": i.astype(np.int32, copy=False),
                    "j": j.astype(np.int32, copy=False),
                    "k": k.astype(np.int32, copy=False),
                    "value": values,
                    "region_id": region_ids,
                    "region": region_names,
                    "net": net_values,
                    "mre_profile": mre_profile[tumor_mask].astype(np.int8, copy=False),
                },
                schema=OUTPUT_SCHEMA,
            )

            if writer is None:
                writer = pq.ParquetWriter(
                    str(OUTPUT_PATH),
                    schema=OUTPUT_SCHEMA,
                    compression="zstd",
                )
            writer.write_table(table)
            processed_pairs += 1
            total_rows += table.num_rows
            print(f"[{patient} | {output_seq}] wrote {table.num_rows:,} rows")
finally:
    if writer is not None:
        writer.close()

print("\nSummary")
print(f"  processed pairs: {processed_pairs}")
print(f"  total rows written: {total_rows:,}")
print(f"  output: {OUTPUT_PATH}")
