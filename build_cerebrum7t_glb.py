#!/usr/bin/env python3
"""
build_cerebrum7t_glb.py — build an ultra-high-field (0.63 mm isotropic) 7T MRI
intracranial neuroanatomy + expert manual ROI GLB specimen from CEREBRUM-7T
segmentation volumes (OpenNeuro ds003642, CC0).

Produces strictly intracranial surfaces (zero scalp, skull, or facial mesh),
co-registered in physical millimetre viewer coordinates centered on the brain
bounding box (1:1 mm scale compatible with the atlas caliper and 2D section).

Requirements (run inside an environment with neuroimaging + mesh deps):
    pip install nibabel numpy scipy scikit-image trimesh fast-simplification

Example:
    python build_cerebrum7t_glb.py \
        --seg ds003642/derivatives/sub-025/sub-025_ses-003_CEREBRUM7T.nii.gz \
        --rois ds003642/derivatives/sub-025 \
        --out cerebrum7t_glasgow.glb
"""
import argparse
import re
import sys
from pathlib import Path


def hex_to_rgba(hex_str: str) -> list[int]:
    h = hex_str.lstrip("#")
    if len(h) == 3:
        h = "".join(c * 2 for c in h)
    return [int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16), 255]


def clean_components(mask, min_voxels: int, ndimage, np):
    """Remove isolated small speckles (< min_voxels) from a binary 3D mask."""
    if min_voxels <= 1 or not mask.any():
        return mask
    labeled, num = ndimage.label(mask)
    if num == 0:
        return mask
    counts = np.bincount(labeled.ravel())
    keep = counts >= min_voxels
    keep[0] = False
    return keep[labeled]


def ras_to_viewer(verts_ras, center_ras, np):
    """Transform RAS (mm) centered at brain bbox midpoint into viewer space (det=+1)."""
    out = np.empty_like(verts_ras, dtype=np.float32)
    out[:, 0] = verts_ras[:, 0] - center_ras[0]
    out[:, 1] = verts_ras[:, 2] - center_ras[2]
    out[:, 2] = -(verts_ras[:, 1] - center_ras[1])
    return out


def extract_mesh(
    mask,
    affine,
    center_ras,
    smooth_iters: int,
    target_faces: int,
    normal_offset_mm: float,
    np,
    measure,
    trimesh,
):
    """Extract a smoothed, decimated 3D surface mesh from a binary 3D mask."""
    # Pad by 1 voxel with zeros so masks touching volume borders form closed boundaries
    padded = np.pad(mask.astype(np.float32), pad_width=1, mode="constant", constant_values=0.0)
    verts_ijk_pad, faces, _, _ = measure.marching_cubes(padded, level=0.5)
    verts_ijk = verts_ijk_pad - 1.0
    ones = np.ones((verts_ijk.shape[0], 1), dtype=np.float64)
    verts_ras = (affine @ np.hstack([verts_ijk, ones]).T).T[:, :3]
    if np.linalg.det(affine[:3, :3]) < 0:
        faces = faces[:, [0, 2, 1]]

    mesh = trimesh.Trimesh(vertices=verts_ras, faces=faces, process=True)
    if smooth_iters > 0 and len(mesh.faces) > 0:
        trimesh.smoothing.filter_taubin(mesh, iterations=smooth_iters)
    if target_faces and len(mesh.faces) > target_faces:
        try:
            mesh = mesh.simplify_quadric_decimation(face_count=target_faces)
        except Exception:
            pass

    if normal_offset_mm != 0.0 and len(mesh.vertices) > 0:
        mesh.vertices = mesh.vertices + mesh.vertex_normals * normal_offset_mm

    mesh.vertices = ras_to_viewer(mesh.vertices, center_ras, np)
    return mesh


def add_named_mesh(scene, mesh, name: str, color_hex: str, np):
    mesh.visual.vertex_colors = np.tile(hex_to_rgba(color_hex), (len(mesh.vertices), 1))
    mesh.metadata["name"] = name
    scene.add_geometry(mesh, node_name=name, geom_name=name)
    print(f"  + {name:<58s} {len(mesh.vertices):6,d} verts  {len(mesh.faces):6,d} faces")


def find_roi_file(rois_dir: Path, code: str, prefix_hint: str) -> Path | None:
    if prefix_hint:
        cand = rois_dir / f"{prefix_hint}_{code}_manual.nii.gz"
        if cand.exists():
            return cand
    matches = sorted(rois_dir.glob(f"*_{code}_manual.nii*"))
    return matches[0] if matches else None


def main():
    ap = argparse.ArgumentParser(description="Build 0.63 mm CEREBRUM-7T GLB specimen.")
    ap.add_argument("--seg", required=True, help="Path to *_CEREBRUM7T.nii.gz")
    ap.add_argument("--rois", default=None, help="Optional directory containing *_<ROI>_manual.nii.gz")
    ap.add_argument("--out", default="cerebrum7t_glasgow.glb", help="Output .glb path")
    ap.add_argument("--smooth", type=int, default=12, help="Taubin smoothing iterations (default: 12)")
    ap.add_argument("--max-faces-cortex", type=int, default=22000, help="Target max faces per cortical/WM hemisphere")
    ap.add_argument("--max-faces-sub", type=int, default=12000, help="Target max faces for deep/hindbrain/ROI structures")
    args = ap.parse_args()

    try:
        import nibabel as nib
        import numpy as np
        from scipy import ndimage
        from skimage import measure
        import trimesh
    except ImportError as exc:
        sys.exit(
            f"Missing dependency ({exc}). Install with:\n"
            "  pip install nibabel numpy scipy scikit-image trimesh fast-simplification"
        )

    seg_path = Path(args.seg)
    if not seg_path.exists():
        sys.exit(f"Segmentation file not found: {seg_path}")

    img = nib.as_closest_canonical(nib.load(seg_path))
    data = np.rint(img.get_fdata(dtype=np.float32)).astype(np.int16)
    affine = img.affine

    nz = np.argwhere(data > 0)
    if len(nz) == 0:
        sys.exit("Segmentation mask is empty.")
    ones = np.ones((len(nz), 1), dtype=np.float64)
    ras_pts = (affine @ np.hstack([nz, ones]).T).T[:, :3]
    center_ras = 0.5 * (ras_pts.min(axis=0) + ras_pts.max(axis=0))
    print(f"Loaded {seg_path.name}: shape={data.shape}, center_RAS={center_ras.round(2).tolist()}")

    # Precompute voxel-center RAS X coordinate for clean midline left/right separation
    ii, jj, kk = np.meshgrid(
        np.arange(data.shape[0], dtype=np.float32),
        np.arange(data.shape[1], dtype=np.float32),
        np.arange(data.shape[2], dtype=np.float32),
        indexing="ij",
    )
    ras_x = affine[0, 0] * ii + affine[0, 1] * jj + affine[0, 2] * kk + affine[0, 3]
    left_half = ras_x < center_ras[0]
    right_half = ~left_half

    scene = trimesh.Scene()

    # 6 CEREBRUM-7T tissue classes (classes 1..6; never class 0 background)
    hemispheric_specs = [
        (1, "Left cerebral grey matter cortex (CEREBRUM-7T 7T)", "#cfa89a", left_half, args.max_faces_cortex),
        (1, "Right cerebral grey matter cortex (CEREBRUM-7T 7T)", "#cfa89a", right_half, args.max_faces_cortex),
        (3, "Left cerebral white matter arborisation (CEREBRUM-7T 7T)", "#ede2d5", left_half, args.max_faces_cortex),
        (3, "Right cerebral white matter arborisation (CEREBRUM-7T 7T)", "#ede2d5", right_half, args.max_faces_cortex),
        (2, "Left basal ganglia — striatum and pallidum (CEREBRUM-7T 7T)", "#e08a54", left_half, args.max_faces_sub),
        (2, "Right basal ganglia — striatum and pallidum (CEREBRUM-7T 7T)", "#e08a54", right_half, args.max_faces_sub),
    ]
    for cls_id, name, col, side_mask, max_f in hemispheric_specs:
        mask = clean_components((data == cls_id) & side_mask, 40, ndimage, np)
        if mask.sum() < 40:
            continue
        mesh = extract_mesh(mask, affine, center_ras, args.smooth, max_f, 0.0, np, measure, trimesh)
        add_named_mesh(scene, mesh, name, col, np)

    midline_specs = [
        (4, "Lateral, third and fourth ventricles (CEREBRUM-7T 7T)", "#4fa8b8", args.max_faces_sub),
        (5, "Cerebellum (CEREBRUM-7T 7T)", "#c49583", args.max_faces_sub),
        (6, "Brainstem (CEREBRUM-7T 7T)", "#dcc6b4", args.max_faces_sub),
    ]
    for cls_id, name, col, max_f in midline_specs:
        mask = clean_components(data == cls_id, 40, ndimage, np)
        if mask.sum() < 40:
            continue
        mesh = extract_mesh(mask, affine, center_ras, args.smooth, max_f, 0.0, np, measure, trimesh)
        add_named_mesh(scene, mesh, name, col, np)

    # Expert manual 7T ROI slabs (OpenNeuro ds003642 derivatives)
    if args.rois:
        rois_dir = Path(args.rois)
        prefix_hint = re.sub(r"_CEREBRUM7T\.nii(\.gz)?$", "", seg_path.name)
        roi_specs = [
            ("MCX", [1], "Primary motor cortex — MCX (7T manual ROI)", "#ef5350", 0.16),
            ("EVC", [1], "Early visual cortex — EVC (7T manual ROI)", "#42a5f5", 0.16),
            ("HVC", [1], "High-level visual cortex — HVC (7T manual ROI)", "#ab47bc", 0.16),
            ("EAC", [1], "Early auditory cortex — EAC (7T manual ROI)", "#26c6da", 0.16),
            ("HIP", [1, 2], "Hippocampus — HIP (7T manual ROI)", "#ffca28", 0.14),
        ]
        for code, target_classes, name, col, off_mm in roi_specs:
            rf = find_roi_file(rois_dir, code, prefix_hint)
            if not rf:
                print(f"  ! ROI file not found for {code} in {rois_dir} — skipped")
                continue
            r_img = nib.as_closest_canonical(nib.load(rf))
            r_data = np.rint(r_img.get_fdata(dtype=np.float32)).astype(np.int16)
            mask = clean_components(np.isin(r_data, target_classes), 15, ndimage, np)
            if mask.sum() < 15:
                continue
            mesh = extract_mesh(
                mask,
                r_img.affine,
                center_ras,
                max(4, args.smooth // 2),
                min(9000, args.max_faces_sub),
                off_mm,
                np,
                measure,
                trimesh,
            )
            add_named_mesh(scene, mesh, name, col, np)

    out_path = Path(args.out)
    out_path.write_bytes(scene.export(file_type="glb"))
    print(f"\nWrote {out_path} ({out_path.stat().st_size / (1024 * 1024):.2f} MB)")


if __name__ == "__main__":
    main()
