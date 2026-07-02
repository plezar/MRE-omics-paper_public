import numpy as np


LOG2 = float(np.log(2.0))


def normalize_by_mask(vol, mask, method="mean"):
    mask_vals = vol[mask > 0]
    mask_vals = mask_vals[(mask_vals != 0) & np.isfinite(mask_vals)]

    if mask_vals.size == 0:
        raise ValueError("Normalization mask has no non-zero finite voxels")

    if method == "mean":
        norm_val = float(np.mean(mask_vals))
    elif method == "median":
        norm_val = float(np.median(mask_vals))
    else:
        raise ValueError("method must be 'mean' or 'median'")

    if norm_val == 0:
        raise ValueError("Normalization value is zero")

    return vol / norm_val


def classify_mre_abnormality(x_vol, y_vol):
    valid = np.isfinite(x_vol) & np.isfinite(y_vol) & (x_vol > 0) & (y_vol > 0)
    labels = np.zeros(x_vol.shape, dtype=np.uint8)

    xc = np.zeros(x_vol.shape, dtype=np.float32)
    yc = np.zeros(y_vol.shape, dtype=np.float32)
    xc[valid] = np.log1p(x_vol[valid]) - LOG2
    yc[valid] = np.log1p(y_vol[valid]) - LOG2

    labels[valid & (xc < 0) & (yc < 0)] = 1
    labels[valid & (xc < 0) & (yc > 0)] = 2
    labels[valid & (xc > 0) & (yc < 0)] = 3
    labels[valid & (xc > 0) & (yc > 0)] = 4

    return labels
