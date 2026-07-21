from pathlib import Path
import sys

import yaml
import nibabel as nib
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm, to_rgba
from matplotlib.patches import Patch

REPO_ROOT = Path.cwd()
if not (REPO_ROOT / "src").exists():
    REPO_ROOT = REPO_ROOT.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.mri import classify_mre_abnormality, normalize_by_mask

MRI_DATA_DIR = REPO_ROOT / "data/raw/mri"
AXIS = 2


def load_label_config(path):
    with open(path) as handle:
        raw = yaml.safe_load(handle)
    return {
        group: {
            int(label_id): (spec["name"], spec["color"])
            for label_id, spec in labels.items()
        }
        for group, labels in raw.items()
    }


LABELS = load_label_config(REPO_ROOT / "src/labels.yaml")
PROFILE_LABELS = LABELS["profile"]
SEGMENTATION_LABELS = LABELS["segmentation"]
HTS_LABELS = LABELS["hts"]
HEALTHY_MASK_LABELS = LABELS["healthy_mask"]


def patient_mri_dir(patient_id):
    return MRI_DATA_DIR / str(patient_id)


def require_path(path, label):
    if not path.exists():
        raise FileNotFoundError(f"{label} not found: {path}")
    return path


def extract_slice(volume, slice_idx):
    if slice_idx < 0 or slice_idx >= volume.shape[AXIS]:
        raise IndexError(
            f"slice_idx={slice_idx} out of range for axis {AXIS} with size {volume.shape[AXIS]}"
        )
    return np.rot90(np.take(volume, indices=slice_idx, axis=AXIS))


def load_mre_abnormality(patient_id):
    patient_dir = patient_mri_dir(patient_id)
    gabs_path = require_path(patient_dir / "MRE/Gabs.nii", "Gabs")
    y_path = require_path(patient_dir / "MRE/Y.nii", "Y")
    norm_path = require_path(patient_dir / "norm_mask.nii.gz", "Normalization mask")

    gabs_img = nib.load(str(gabs_path))
    y_img = nib.load(str(y_path))
    norm_img = nib.load(str(norm_path))
    gabs_vol = gabs_img.get_fdata(dtype=np.float32)
    y_vol = y_img.get_fdata(dtype=np.float32)
    norm_vol = norm_img.get_fdata(dtype=np.float32)
    norm_mask = norm_vol > 0

    if gabs_vol.shape != y_vol.shape:
        raise ValueError(f"Shape mismatch MRE inputs: {gabs_vol.shape} vs {y_vol.shape}")
    if gabs_vol.shape != norm_mask.shape:
        raise ValueError(
            f"Shape mismatch MRE vs normalization mask: {gabs_vol.shape} vs {norm_mask.shape}"
        )
    if not np.allclose(gabs_img.affine, y_img.affine):
        raise ValueError("Affine mismatch between MRE abnormality inputs")
    if not np.allclose(gabs_img.affine, norm_img.affine):
        raise ValueError("Affine mismatch between MRE input and normalization mask")

    gabs_vol = normalize_by_mask(gabs_vol, norm_mask, method="mean")
    y_vol = normalize_by_mask(y_vol, norm_mask, method="mean")
    return classify_mre_abnormality(gabs_vol, y_vol).astype(np.int32)


def make_label_cmap(colors):
    max_id = max(colors) if colors else 0
    rgba = [(0.0, 0.0, 0.0, 0.0) for _ in range(max_id + 1)]
    for label_id, (_, color) in colors.items():
        rgba[label_id] = to_rgba(color, alpha=1.0)
    cmap = ListedColormap(rgba, name="label_map")
    norm = BoundaryNorm(np.arange(-0.5, max_id + 1.5, 1.0), cmap.N)
    return cmap, norm


def add_legend(ax, colors, present_ids):
    handles = [
        Patch(facecolor=color, edgecolor="none", label=f"{label_id}: {name}")
        for label_id, (name, color) in sorted(colors.items())
        if label_id in present_ids
    ]
    if handles:
        ax.legend(
            handles=handles,
            bbox_to_anchor=(1.02, 1.0),
            loc="upper left",
            borderaxespad=0.0,
            fontsize=9,
        )


def plot_label_over_healthy_mask(patient_id, seq, slice_idx):
    patient_dir = patient_mri_dir(patient_id)
    healthy_path = require_path(patient_dir / "healthy_mask.nii.gz", "Healthy mask")
    seg_path = require_path(patient_dir / "Segmentation.nii.gz", "Segmentation")
    healthy_vol = np.rint(nib.load(str(healthy_path)).get_fdata(dtype=np.float32)).astype(np.int32)
    seg_vol = np.rint(nib.load(str(seg_path)).get_fdata(dtype=np.float32)).astype(np.int32)

    if seq == "MRE_abnormality":
        label_vol = load_mre_abnormality(patient_id)
        label_defs = PROFILE_LABELS
    elif seq == "Segmentation":
        label_vol = seg_vol
        label_defs = SEGMENTATION_LABELS
    elif seq == "HTS":
        hts_path = require_path(patient_dir / "HTS.nii.gz", "HTS")
        label_vol = np.rint(nib.load(str(hts_path)).get_fdata(dtype=np.float32)).astype(np.int32)
        label_defs = HTS_LABELS
    else:
        raise ValueError(f"Unsupported label volume: {seq}")

    if healthy_vol.shape != label_vol.shape:
        raise ValueError(f"Shape mismatch healthy mask vs label: {healthy_vol.shape} vs {label_vol.shape}")
    if healthy_vol.shape != seg_vol.shape:
        raise ValueError(f"Shape mismatch healthy mask vs segmentation: {healthy_vol.shape} vs {seg_vol.shape}")

    healthy_slice = extract_slice(healthy_vol, slice_idx)
    seg_slice = extract_slice(seg_vol, slice_idx)
    label_slice = extract_slice(label_vol, slice_idx)

    healthy_slice = np.where(np.isin(healthy_slice, (0, 3)), 0, healthy_slice).astype(np.int32)
    label_slice = np.where(label_slice > 0, label_slice, 0).astype(np.int32)
    if seq in ("MRE_abnormality", "HTS"):
        label_slice = np.where(np.isin(seg_slice, (1, 2, 3)), label_slice, 0).astype(np.int32)

    healthy_ids = [int(v) for v in np.unique(healthy_slice) if int(v) > 0]
    healthy_colors = {k: HEALTHY_MASK_LABELS[k] for k in HEALTHY_MASK_LABELS if k in healthy_ids}
    healthy_cmap, healthy_norm = make_label_cmap(healthy_colors)

    present_ids = [int(v) for v in np.unique(label_slice) if int(v) > 0]
    colors = {k: label_defs[k] for k in label_defs if k in present_ids}
    cmap, norm = make_label_cmap(colors)
    label_overlay = np.ma.masked_where(label_slice <= 0, label_slice)

    fig, ax = plt.subplots(figsize=(8, 8))
    ax.imshow(healthy_slice, cmap=healthy_cmap, norm=healthy_norm, interpolation="nearest", origin="lower")
    ax.imshow(label_overlay, cmap=cmap, norm=norm, interpolation="nearest", origin="lower")
    add_legend(ax, colors, present_ids)

    ax.set_title(f"{patient_id} | healthy mask + {seq} | axis={AXIS}, slice={slice_idx}", fontsize=11)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_facecolor("white")
    fig.patch.set_facecolor("white")
    fig.tight_layout()
    return fig


patient_slices = {"A": 104, "B": 65, "C": 96, "F": 67, "K": 85, "D": 145, "E": 67, "J": 73, "M": 107}

save_dir = REPO_ROOT / "outputs/figures/figure_1"
save_dir.mkdir(parents=True, exist_ok=True)

for patient_id, slice_idx in patient_slices.items():
    fig = plot_label_over_healthy_mask(patient_id, "MRE_abnormality", slice_idx)
    fig.savefig(
        save_dir / f"{patient_id}_slice{slice_idx}_healthy_plus_MRE_abnormality.pdf",
        bbox_inches="tight",
    )
    plt.close(fig)

    fig = plot_label_over_healthy_mask(patient_id, "Segmentation", slice_idx)
    fig.savefig(
        save_dir / f"{patient_id}_slice{slice_idx}_healthy_plus_Segmentation.pdf",
        bbox_inches="tight",
    )
    plt.close(fig)

    fig = plot_label_over_healthy_mask(patient_id, "HTS", slice_idx)
    fig.savefig(
        save_dir / f"{patient_id}_slice{slice_idx}_healthy_plus_HTS.pdf",
        bbox_inches="tight",
    )
    plt.close(fig)

    print(f"Saved healthy-mask overlays for {patient_id} (slice {slice_idx})")
