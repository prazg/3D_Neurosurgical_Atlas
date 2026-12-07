#!/usr/bin/env python3
"""
build_focus_glb.py — Convert the FOCUS 100 um Human Subcortex Atlas
(Friedrich & Horn 2026) into co-registered MNI overlay GLB layers, a standalone
1:1 mm subcortical & DBS stereotactic GLB specimen, and a skull-stripped 7T
subcortical tri-planar MRI WebP mosaic for 3D_Neurosurgical_Atlas.

Generates:
  1. focus_nuclei_mni.glb   (162 subcortical nuclei/laminae in MNI overlay FRAME)
  2. focus_tracts_mni.glb   (154 curated subcortical micro-tracts in MNI overlay FRAME)
  3. focus_subcortex.glb    (316 combined structures in 1:1 MNI152 mm coordinates)
  4. img/mri/focus7t_subcortex.webp  (deep intracranial subcortical/brainstem 7T Tri-MRI)

Requirements (standard scientific Python; no trimesh needed):
  numpy, scipy, nibabel, scikit-image, h5py, Pillow
"""
import argparse
import json
import math
import struct
import sys
import time
from pathlib import Path

import h5py
import nibabel as nib
import numpy as np
import scipy.io
import scipy.ndimage
from PIL import Image
from skimage import measure

FRAME_REF = (0.0, 5.0, 17.5)
FRAME_SCALE = 0.0494

# Mapping of all FOCUS .nii.gz stems -> clear anatomical name (without side/tag)
NII_NAMES = {
    # Basal ganglia & medullary laminae
    "ST": "Striatum — caudate and putamen with cell bridges",
    "Nac": "Nucleus accumbens",
    "GPe": "Globus pallidus externus — GPe",
    "GPi": "Globus pallidus internus — GPi",
    "VP": "Ventral pallidum",
    "lml": "Lateral medullary lamina of globus pallidus",
    "mml": "Medial medullary lamina of globus pallidus",
    "icml": "Incomplete medullary lamina of GPi",
    "supml": "Supplementary medullary lamina of GPe",
    # Basal forebrain & temporal/olfactory
    "Si": "Substantia innominata",
    "BM": "Basal nucleus of Meynert",
    "HIP": "Hippocampus",
    "OT": "Olfactory tubercle",
    # Thalamus (27 subnuclei)
    "AD": "Anterodorsal thalamic nucleus — AD",
    "AM": "Anteromedial thalamic nucleus — AM",
    "AV": "Anteroventral thalamic nucleus — AV",
    "Ld": "Lateral dorsal thalamic nucleus — LD",
    "VPM": "Ventral posteromedial thalamic nucleus — VPM",
    "VPL": "Ventral posterolateral thalamic nucleus — VPL",
    "VPI": "Ventral posteroinferior thalamic nucleus — VPI",
    "VLP": "Ventral lateral posterior thalamic nucleus — VLp / Vim",
    "VLa": "Ventral lateral anterior thalamic nucleus — VLa",
    "Va": "Ventral anterior thalamic nucleus — VA",
    "VM": "Ventral medial thalamic nucleus — VM",
    "mdmc": "Mediodorsal thalamic nucleus magnocellular — MDmc",
    "mdpc": "Mediodorsal thalamic nucleus parvocellular — MDpc",
    "CM": "Centromedian thalamic nucleus — CM",
    "Pf": "Parafascicular thalamic nucleus — Pf",
    "Spf": "Subparafascicular thalamic nucleus — sPf",
    "CL": "Central lateral thalamic nucleus — CL",
    "CeM": "Central medial thalamic nucleus — CeM",
    "MGN": "Medial geniculate nucleus — MGN",
    "LGN": "Lateral geniculate nucleus — LGN",
    "Po": "Posterior thalamic nucleus — Po",
    "Li": "Limitans thalamic nucleus — Li",
    "Lp": "Lateral posterior thalamic nucleus — LP",
    "PuMPuL": "Medial and lateral pulvinar — PuM/PuL",
    "PuI": "Inferior pulvinar — PuI",
    "PuA": "Anterior pulvinar — PuA",
    "Rt": "Thalamic reticular nucleus — Rt",
    # Subthalamus, Forel fields, hypothalamus & epithalamus
    "STN": "Subthalamic nucleus — STN",
    "ZI": "Zona incerta — ZI",
    "h": "Field of Forel H — prerubral field",
    "h1": "Field of Forel H1 — thalamic fasciculus",
    "h2": "Field of Forel H2 — lenticular fasciculus",
    "al": "Ansa lenticularis",
    "fct": "Fasciculus thalamicus",
    "palhy": "Pallidohypothalamic tract",
    "MB": "Mammillary body",
    "NTL": "Lateral tuberal hypothalamic nucleus",
    "Hb": "Habenula",
    "Hbl": "Lateral habenular nucleus",
    "Hbm": "Medial habenular nucleus",
    "Hbc": "Habenular commissure",
    "Pin": "Pineal gland",
    # Midbrain, nigrosomes, brainstem & commissures
    "PAG": "Periaqueductal grey — PAG",
    "RN": "Red nucleus",
    "RNc": "Capsule of red nucleus",
    "Rimlf": "Rostral interstitial nucleus of MLF — riMLF",
    "SN": "Substantia nigra",
    "N1": "Nigrosome 1",
    "N2": "Nigrosome 2",
    "N3": "Nigrosome 3",
    "N4": "Nigrosome 4",
    "Pbn": "Parabrachial pigmented nucleus of VTA",
    "PNn": "Paranigral nucleus of VTA",
    "CLin": "Caudal linear nucleus of VTA",
    "IPn": "Interpeduncular nucleus",
    "IIIN": "Oculomotor nucleus — CN III nucleus",
    "EW": "Edinger-Westphal preganglionic nucleus",
    "IVN": "Trochlear nucleus — CN IV nucleus",
    "SC": "Superior colliculus",
    "IC": "Inferior colliculus",
    "CNIII": "Oculomotor nerve fascicles — CN III",
    "fr": "Fasciculus retroflexus of Meynert",
    "prf": "Principal mammillary fasciculus",
    "mmt": "Mammillothalamic tract of Vicq d'Azyr",
    "mlf": "Medial longitudinal fasciculus — MLF",
    "ml": "Medial lemniscus",
    "ac": "Anterior commissure",
    "fx": "Fornix body and columns",
    "onxt": "Optic nerve, chiasm and optic tract",
    "pcSCc": "Posterior commissure and superior collicular commissure",
    # Deep cerebellar nuclei
    "DN": "Dentate nucleus",
    "FN": "Fastigial nucleus",
    "InPn": "Interposed cerebellar nucleus",
}

# Mapping of all 77 FOCUS .mat tract stems (after stripping _left / _right)
MAT_NAMES = {
    "BA04_ic": "Primary motor M1 corticospinal internal capsule tract",
    "BA04_stn": "Primary motor M1 hyperdirect cortico-STN tract",
    "BA06_ic": "Premotor and SMA internal capsule tract",
    "BA06_stn": "Premotor and SMA hyperdirect cortico-STN tract",
    "BA08_ic": "Frontal eye field BA08 internal capsule tract",
    "BA08_stn": "Frontal eye field BA08 hyperdirect cortico-STN tract",
    "BA0910_ic": "Anterior prefrontal BA09/10 internal capsule tract",
    "BA0910_stn": "Anterior prefrontal BA09/10 hyperdirect cortico-STN tract",
    "BA11L_ic": "Lateral orbitofrontal BA11L internal capsule tract",
    "BA11m_ic": "Medial orbitofrontal BA11m internal capsule tract",
    "BA11_stn": "Orbitofrontal BA11 limbic hyperdirect cortico-STN tract",
    "BA123_ic": "Primary somatosensory S1 internal capsule tract",
    "BA123_vpl": "S1 thalamocortical VPL sensory radiation tract",
    "BA123_vpm": "S1 trigeminothalamic VPM sensory radiation tract",
    "BA2432_ic": "Anterior cingulate BA24/32 internal capsule tract",
    "BA2432_stn": "Anterior cingulate BA24/32 limbic hyperdirect cortico-STN tract",
    "BA45_ic": "Pars triangularis BA45 internal capsule tract",
    "BA46_ic": "Dorsolateral prefrontal BA46 internal capsule tract",
    "BA46_stn": "Dorsolateral prefrontal BA46 associative hyperdirect cortico-STN tract",
    "BA47_ic": "Pars orbitalis BA47 internal capsule tract",
    "CNIII": "Oculomotor nerve tractography fibres — CN III",
    "Mtt": "Mammillothalamic pathway fibres",
    "al_to_cmpf": "Ansa lenticularis to CM-Pf thalamic tract",
    "al_to_va": "Ansa lenticularis to VA motor thalamic tract",
    "as": "Acoustic radiation / auditory subcortical tract",
    "cd_to_gpi_cau": "Caudate to caudal GPi striatopallidal tract",
    "cd_to_gpi_ros": "Caudate to rostral GPi striatopallidal tract",
    "cd_to_sn_cau": "Caudate to caudal substantia nigra striatonigral tract",
    "cd_to_sn_ros": "Caudate to rostral substantia nigra striatonigral tract",
    "cm_to_put": "Centromedian thalamostriatal to putamen tract",
    "cm_to_stn": "Centromedian to subthalamic nucleus tract",
    "dDRTT_VL_cau": "Dentato-rubro-thalamic tract to caudal VLp / Vim",
    "dDRTT_VL_ros": "Dentato-rubro-thalamic tract to rostral VLa",
    "dDRTT_ven": "Ventral dentato-rubro-thalamic tract",
    "fl_to_cmpf": "Lenticular fasciculus to CM-Pf thalamic tract",
    "fl_to_va": "Lenticular fasciculus to VA motor thalamic tract",
    "frf_to_Hb": "Fasciculus retroflexus habenular segment",
    "frf_to_cm": "Fasciculus retroflexus centromedian segment",
    "fx_postcomm": "Postcommissural fornix to mammillary body tract",
    "fx_precomm": "Precommissural fornix to septal and NAcc tract",
    "gpe_stn_cau": "Caudal GPe-to-STN indirect-pathway pallidosubthalamic tract",
    "gpe_stn_ros": "Rostral GPe-to-STN indirect-pathway pallidosubthalamic tract",
    "gpi_md": "GPi-to-mediodorsal thalamus pallidothalamic tract",
    "gpi_stn_cau": "Caudal GPi-STN subthalamopallidal tract",
    "gpi_stn_ros": "Rostral GPi-STN subthalamopallidal tract",
    "gpi_to_ppn": "Pallidotegmental GPi-to-PPN tract",
    "medl": "Medial lemniscus thalamopetal tract",
    "mfb_vta_to_nac": "Medial forebrain bundle VTA-to-NAcc reward tract",
    "palhy": "Pallidohypothalamic pathway fibres",
    "pf_to_cau_bodytail": "Parafascicular to caudate body and tail tract",
    "pf_to_cau_ic": "Parafascicular to caudate via internal capsule tract",
    "pf_to_pall": "Parafascicular to globus pallidus tract",
    "pf_to_put_ic": "Parafascicular to putamen via internal capsule tract",
    "pf_to_stn": "Parafascicular to subthalamic nucleus tract",
    "pf_to_venStr": "Parafascicular to ventral striatum tract",
    "pf_to_vta": "Parafascicular to ventral tegmental area tract",
    "put_to_gpi_cau": "Putamen to caudal GPi motor striatopallidal tract",
    "put_to_gpi_ros": "Putamen to rostral GPi striatopallidal tract",
    "put_to_sn_cau": "Putamen to caudal substantia nigra striatonigral tract",
    "put_to_sn_ros": "Putamen to rostral substantia nigra striatonigral tract",
    "rst": "Rubrospinal tract",
    "scc": "Superior cerebellar peduncle decussating tract",
    "sm": "Stria medullaris thalami tract",
    "snr_to_VAmc": "Substantia nigra pars reticulata to VAmc nigrothalamic tract",
    "snr_to_mdmc": "Substantia nigra pars reticulata to MDmc nigrothalamic tract",
    "snr_to_mdpc": "Substantia nigra pars reticulata to MDpc nigrothalamic tract",
    "st_cmAmyg_to_NAc": "Stria terminalis centromedial amygdala to NAcc tract",
    "st_cmAmyg_to_bnst": "Stria terminalis centromedial amygdala to BNST tract",
    "st_cmAmyg_to_hypothal": "Stria terminalis centromedial amygdala to hypothalamus tract",
    "stn_to_ppn": "Subthalamic nucleus to pedunculopontine nucleus tract",
    "stn_to_sn": "Subthalamic nucleus to substantia nigra tract",
    "tril": "Trigeminothalamic / trigeminal lemniscus tract",
    "vafp_blAmyg_to_hypothal": "Ventral amygdalofugal pathway to hypothalamus tract",
    "vafp_blAmyg_to_mdmc": "Ventral amygdalofugal pathway to MDmc thalamus tract",
    "vafp_blAmyg_to_septal": "Ventral amygdalofugal pathway to septal region tract",
    "venStr_to_snvta_overAC": "Ventral striatum to SN/VTA supra-commissural tract",
    "venStr_to_snvta_underAC": "Ventral striatum to SN/VTA sub-commissural tract",
}


def decode_h5_str(f, ref) -> str:
    arr = f[ref][()]
    if arr.dtype == np.uint16:
        return "".join(chr(c) for c in arr.flatten() if c != 0)
    return str(arr)


def load_focus_colormap(atlas_index_path: Path) -> dict[str, tuple[int, int, int]]:
    cmap_dict: dict[str, tuple[int, int, int]] = {}
    with h5py.File(atlas_index_path, "r") as f:
        atl = f["atlases"]
        names = [decode_h5_str(f, r) for r in atl["names"][()].flatten()]
        cmap = atl["colormap"][()]  # shape (3, N) float64 in [0, 1]
        for idx, raw_nm in enumerate(names):
            rgb = np.clip(np.rint(cmap[:, idx] * 255.0), 0, 255).astype(np.uint8)
            rgb_t = (int(rgb[0]), int(rgb[1]), int(rgb[2]))
            cmap_dict[raw_nm] = rgb_t
            stem = raw_nm.replace(".nii.gz", "").replace(".mat", "")
            for sfx in ("_left", "_right"):
                if stem.endswith(sfx):
                    stem = stem[: -len(sfx)]
            cmap_dict.setdefault(stem, rgb_t)
    return cmap_dict


def ras_to_viewer_mni(pts_ras: np.ndarray) -> np.ndarray:
    out = np.empty_like(pts_ras, dtype=np.float32)
    out[:, 0] = (pts_ras[:, 0] - FRAME_REF[0]) * FRAME_SCALE
    out[:, 1] = (pts_ras[:, 2] - FRAME_REF[1]) * FRAME_SCALE
    out[:, 2] = (-pts_ras[:, 1] - FRAME_REF[2]) * FRAME_SCALE
    return out


def ras_to_viewer_mm(pts_ras: np.ndarray) -> np.ndarray:
    """1:1 MNI152 millimeter viewer space: X=+R, Y=+S, Z=+P."""
    out = np.empty_like(pts_ras, dtype=np.float32)
    out[:, 0] = pts_ras[:, 0]
    out[:, 1] = pts_ras[:, 2]
    out[:, 2] = -pts_ras[:, 1]
    return out


def taubin_smooth(verts: np.ndarray, faces: np.ndarray, iters: int = 5) -> np.ndarray:
    """Vectorized Taubin smoothing (lambda=0.48, mu=-0.51) without trimesh."""
    v = verts.astype(np.float64, copy=True)
    n = len(v)
    if n == 0 or len(faces) == 0:
        return v.astype(np.float32)
    e0 = np.vstack([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    e = np.vstack([e0, e0[:, ::-1]])
    # Deduplicate directed edges for uniform Laplacian
    src = e[:, 0]
    dst = e[:, 1]
    deg = np.bincount(src, minlength=n).astype(np.float64)
    deg[deg == 0] = 1.0
    for _ in range(iters):
        for w in (0.48, -0.51):
            acc = np.zeros_like(v)
            np.add.at(acc, src, v[dst])
            avg = acc / deg[:, None]
            v = v + w * (avg - v)
    return v.astype(np.float32)


def decimate_vertex_cluster(verts: np.ndarray, faces: np.ndarray, target_faces: int) -> tuple[np.ndarray, np.ndarray]:
    """Fast vectorized 3D grid vertex-clustering decimation preserving topology cleanly."""
    cur_f = len(faces)
    if cur_f <= target_faces:
        return verts, faces
    vmin = verts.min(axis=0)
    vmax = verts.max(axis=0)
    span = np.maximum(vmax - vmin, 1e-4)
    # Estimate grid resolution from desired vertex reduction ratio
    ratio = math.sqrt(target_faces / max(cur_f, 1))
    cur_v = len(verts)
    target_v = max(60, int(cur_v * ratio * 1.12))
    # Binary search cell size to hit ~target_v
    lo, hi = float(span.min()) / 400.0, float(span.max()) / 3.0
    best_inv = None
    for _ in range(12):
        mid = 0.5 * (lo + hi)
        q = np.floor((verts - vmin) / mid).astype(np.int64)
        uniq = np.unique(q, axis=0)
        if len(uniq) > target_v:
            lo = mid
        else:
            hi = mid
        best_inv = mid
    q = np.floor((verts - vmin) / best_inv).astype(np.int64)
    # Pack quantized coords into 1D key for fast unique mapping
    dims = q.max(axis=0) + 1
    keys = q[:, 0] * (dims[1] * dims[2]) + q[:, 1] * dims[2] + q[:, 2]
    _, first_idx, inv = np.unique(keys, return_index=True, return_inverse=True)
    # Average positions per cluster
    new_n = len(first_idx)
    new_v = np.zeros((new_n, 3), dtype=np.float64)
    counts = np.bincount(inv, minlength=new_n).astype(np.float64)
    np.add.at(new_v, inv, verts)
    new_v = (new_v / counts[:, None]).astype(np.float32)
    nf = inv[faces]
    valid = (nf[:, 0] != nf[:, 1]) & (nf[:, 1] != nf[:, 2]) & (nf[:, 2] != nf[:, 0])
    nf = nf[valid]
    if len(nf) < 12:
        return verts, faces
    return new_v, nf.astype(np.uint32)


def extract_nii_mesh(nii_path: Path, max_faces: int = 5500) -> tuple[np.ndarray, np.ndarray]:
    img = nib.load(nii_path)
    if nib.aff2axcodes(img.affine) != ("R", "A", "S"):
        img = nib.as_closest_canonical(img)
    total_vox = int(np.prod(img.shape))
    if total_vox > 80_000_000:
        # Huge full-template volume (e.g. ml.nii.gz 1971x2331x1891): find tight bbox via 8x coarse scan
        coarse = np.asarray(img.dataobj[::8, ::8, ::8]) > 0.5
        nz = np.argwhere(coarse)
        if len(nz) == 0:
            return np.zeros((0, 3), dtype=np.float32), np.zeros((0, 3), dtype=np.uint32)
        lo = np.maximum(nz.min(axis=0) * 8 - 16, 0)
        hi = np.minimum((nz.max(axis=0) + 1) * 8 + 16, img.shape)
        sub_stride = 2
        sub_mask = (np.asarray(img.dataobj[lo[0] : hi[0] : sub_stride, lo[1] : hi[1] : sub_stride, lo[2] : hi[2] : sub_stride]) > 0.5).astype(np.float32)
    else:
        raw_mask = np.asarray(img.dataobj) > 0.5
        nz = np.argwhere(raw_mask)
        if len(nz) < 4:
            return np.zeros((0, 3), dtype=np.float32), np.zeros((0, 3), dtype=np.uint32)
        lo = np.maximum(nz.min(axis=0) - 3, 0)
        hi = np.minimum(nz.max(axis=0) + 4, raw_mask.shape)
        sub_stride = 1
        sub_mask = raw_mask[lo[0] : hi[0], lo[1] : hi[1], lo[2] : hi[2]].astype(np.float32)
    if sub_mask.sum() < 4:
        return np.zeros((0, 3), dtype=np.float32), np.zeros((0, 3), dtype=np.uint32)
    sub = np.pad(sub_mask, 2, mode="constant")
    max_dim = max(sub.shape)
    step = 1 if max_dim <= 96 else (2 if max_dim <= 240 else (3 if max_dim <= 440 else 4))
    smooth = scipy.ndimage.gaussian_filter(sub, sigma=0.9)
    level = min(0.45, float(smooth.max()) * 0.5)
    verts_ijk, faces, _, _ = measure.marching_cubes(smooth, level=level, step_size=step)
    verts_ijk = (verts_ijk - 2.0) * sub_stride + lo[None, :]
    ones = np.ones((len(verts_ijk), 1), dtype=np.float64)
    verts_ras = (img.affine @ np.hstack([verts_ijk, ones]).T).T[:, :3].astype(np.float32)
    if np.linalg.det(img.affine[:3, :3]) < 0:
        faces = faces[:, [0, 2, 1]]
    faces = faces.astype(np.uint32)
    verts_ras = taubin_smooth(verts_ras, faces, iters=4)
    if len(faces) > max_faces:
        verts_ras, faces = decimate_vertex_cluster(verts_ras, faces, max_faces)
    return verts_ras, faces


def load_mat_fibers(mat_path: Path) -> list[np.ndarray]:
    """Load Lead-DBS / DSI-Studio .mat fiber file (both MATLAB v5 and v7.3 HDF5)."""
    try:
        m = scipy.io.loadmat(mat_path, squeeze_me=True)
        fib = np.asarray(m["fibers"], dtype=np.float32)
        if fib.ndim == 2 and fib.shape[0] == 4 and fib.shape[1] != 4:
            fib = fib.T
    except Exception:
        with h5py.File(mat_path, "r") as f:
            fib = np.asarray(f["fibers"][()], dtype=np.float32)
            if fib.ndim == 2 and fib.shape[0] == 4 and fib.shape[1] != 4:
                fib = fib.T
    if len(fib) == 0:
        return []
    ids = np.rint(fib[:, 3]).astype(np.int64)
    # Split where fiber ID changes
    breaks = np.nonzero(np.diff(ids) != 0)[0] + 1
    splits = np.split(fib[:, :3], breaks)
    return [s for s in splits if len(s) >= 4]


def select_diverse_streamlines(lines: list[np.ndarray], k: int) -> list[np.ndarray]:
    """Farthest-point sampling using (start, mid, end) signature for full bundle envelope."""
    if len(lines) <= k:
        return lines
    sigs = np.array([np.concatenate([ln[0], ln[len(ln) // 2], ln[-1]]) for ln in lines], dtype=np.float32)
    center = sigs.mean(axis=0)
    d_center = np.linalg.norm(sigs - center, axis=1)
    chosen = [int(np.argmin(d_center))]
    min_d = np.linalg.norm(sigs - sigs[chosen[0]], axis=1)
    for _ in range(1, k):
        nxt = int(np.argmax(min_d))
        chosen.append(nxt)
        d_new = np.linalg.norm(sigs - sigs[nxt], axis=1)
        min_d = np.minimum(min_d, d_new)
    return [lines[i] for i in chosen]


def resample_polyline(pts: np.ndarray, n_pts: int = 16) -> np.ndarray:
    diffs = np.diff(pts, axis=0)
    seglen = np.linalg.norm(diffs, axis=1)
    cum = np.concatenate([[0.0], np.cumsum(seglen)])
    total = cum[-1]
    if total < 1e-4:
        return np.repeat(pts[:1], n_pts, axis=0)
    s_new = np.linspace(0.0, total, n_pts)
    out = np.empty((n_pts, 3), dtype=np.float32)
    for ax in range(3):
        out[:, ax] = np.interp(s_new, cum, pts[:, ax])
    return out


def sweep_tubes_ras(
    lines: list[np.ndarray], k_fibers: int, n_pts: int = 16, n_sides: int = 5, radius_mm: float = 0.24
) -> tuple[np.ndarray, np.ndarray]:
    """Sweep selected streamlines into a single clean tubular triangle mesh in RAS mm."""
    picked = select_diverse_streamlines(lines, k_fibers)
    angles = np.linspace(0, 2 * np.pi, n_sides, endpoint=False, dtype=np.float64)
    cos_a = np.cos(angles)
    sin_a = np.sin(angles)

    all_v = []
    all_f = []
    v_off = 0

    for raw_ln in picked:
        pts = resample_polyline(raw_ln, n_pts).astype(np.float64)
        tangents = np.zeros_like(pts)
        tangents[1:-1] = pts[2:] - pts[:-2]
        tangents[0] = pts[1] - pts[0]
        tangents[-1] = pts[-1] - pts[-2]
        norms = np.linalg.norm(tangents, axis=1, keepdims=True)
        norms[norms < 1e-6] = 1.0
        tangents /= norms

        # Initial normal via cross with least-aligned axis
        t0 = tangents[0]
        ref = np.array([1.0, 0.0, 0.0]) if abs(t0[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
        nvec = np.cross(t0, ref)
        nvec /= max(np.linalg.norm(nvec), 1e-8)

        ring_verts = np.empty((n_pts, n_sides, 3), dtype=np.float32)
        for i in range(n_pts):
            ti = tangents[i]
            if i > 0:
                # Parallel transport previous normal onto plane perpendicular to ti
                nvec = nvec - np.dot(nvec, ti) * ti
                nl = np.linalg.norm(nvec)
                if nl < 1e-6:
                    ref = np.array([1.0, 0.0, 0.0]) if abs(ti[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
                    nvec = np.cross(ti, ref)
                    nl = np.linalg.norm(nvec)
                nvec /= max(nl, 1e-8)
            bvec = np.cross(ti, nvec)
            # Taper endpoints slightly so bundles look organic
            rad = radius_mm * (0.65 if (i == 0 or i == n_pts - 1) else 1.0)
            ring = pts[i][None, :] + rad * (cos_a[:, None] * nvec[None, :] + sin_a[:, None] * bvec[None, :])
            ring_verts[i] = ring.astype(np.float32)

        flat_v = ring_verts.reshape(-1, 3)
        faces = []
        for i in range(n_pts - 1):
            r0 = v_off + i * n_sides
            r1 = v_off + (i + 1) * n_sides
            for s in range(n_sides):
                sn = (s + 1) % n_sides
                faces.append((r0 + s, r1 + s, r1 + sn))
                faces.append((r0 + s, r1 + sn, r0 + sn))
        all_v.append(flat_v)
        all_f.append(np.array(faces, dtype=np.uint32))
        v_off += len(flat_v)

    if not all_v:
        return np.zeros((0, 3), dtype=np.float32), np.zeros((0, 3), dtype=np.uint32)
    return np.vstack(all_v), np.vstack(all_f)


def write_glb(items: list[tuple[str, np.ndarray, np.ndarray, tuple[int, int, int]]], out_path: Path):
    """Serialize named colored meshes directly into a valid glTF 2.0 binary (.glb)."""
    bin_chunks = bytearray()
    buffer_views = []
    accessors = []
    meshes = []
    nodes = []

    def append_bytes(data: bytes, target: int) -> int:
        # 4-byte alignment
        pad = (-len(bin_chunks)) % 4
        if pad:
            bin_chunks.extend(b"\x00" * pad)
        offset = len(bin_chunks)
        bin_chunks.extend(data)
        bv_idx = len(buffer_views)
        buffer_views.append(
            {
                "buffer": 0,
                "byteOffset": offset,
                "byteLength": len(data),
                "target": target,
            }
        )
        return bv_idx

    for name, verts, faces, rgb in items:
        if len(verts) == 0 or len(faces) == 0:
            continue
        v32 = np.ascontiguousarray(verts, dtype=np.float32)
        n_v = len(v32)
        vmin = v32.min(axis=0).tolist()
        vmax = v32.max(axis=0).tolist()

        # POSITION (target 34962 ARRAY_BUFFER)
        bv_pos = append_bytes(v32.tobytes(), 34962)
        acc_pos = len(accessors)
        accessors.append(
            {
                "bufferView": bv_pos,
                "componentType": 5126,  # FLOAT
                "count": n_v,
                "type": "VEC3",
                "min": [float(x) for x in vmin],
                "max": [float(x) for x in vmax],
            }
        )

        # COLOR_0 VEC4 UNSIGNED_BYTE normalized (registerMesh reads COLOR_0)
        cols = np.empty((n_v, 4), dtype=np.uint8)
        cols[:, 0] = rgb[0]
        cols[:, 1] = rgb[1]
        cols[:, 2] = rgb[2]
        cols[:, 3] = 255
        bv_col = append_bytes(cols.tobytes(), 34962)
        acc_col = len(accessors)
        accessors.append(
            {
                "bufferView": bv_col,
                "componentType": 5121,  # UNSIGNED_BYTE
                "normalized": True,
                "count": n_v,
                "type": "VEC4",
            }
        )

        # INDICES (target 34963 ELEMENT_ARRAY_BUFFER)
        f_flat = faces.reshape(-1)
        if n_v < 65535:
            idx_arr = np.ascontiguousarray(f_flat, dtype=np.uint16)
            comp_type = 5123  # UNSIGNED_SHORT
        else:
            idx_arr = np.ascontiguousarray(f_flat, dtype=np.uint32)
            comp_type = 5125  # UNSIGNED_INT
        bv_idx = append_bytes(idx_arr.tobytes(), 34963)
        acc_idx = len(accessors)
        accessors.append(
            {
                "bufferView": bv_idx,
                "componentType": comp_type,
                "count": int(len(idx_arr)),
                "type": "SCALAR",
            }
        )

        mesh_idx = len(meshes)
        meshes.append(
            {
                "name": name,
                "extras": {"name": name},
                "primitives": [
                    {
                        "attributes": {"POSITION": acc_pos, "COLOR_0": acc_col},
                        "indices": acc_idx,
                        "mode": 4,
                    }
                ],
            }
        )
        nodes.append({"name": name, "mesh": mesh_idx, "extras": {"name": name}})

    # Pad binary buffer to 4 bytes
    pad = (-len(bin_chunks)) % 4
    if pad:
        bin_chunks.extend(b"\x00" * pad)

    gltf_json = {
        "asset": {"version": "2.0", "generator": "build_focus_glb.py (3D_Neurosurgical_Atlas)"},
        "scene": 0,
        "scenes": [{"nodes": list(range(len(nodes)))}],
        "nodes": nodes,
        "meshes": meshes,
        "buffers": [{"byteLength": len(bin_chunks)}],
        "bufferViews": buffer_views,
        "accessors": accessors,
    }
    json_bytes = json.dumps(gltf_json, separators=(",", ":")).encode("utf-8")
    jpad = (-len(json_bytes)) % 4
    if jpad:
        json_bytes += b" " * jpad

    total_len = 12 + 8 + len(json_bytes) + 8 + len(bin_chunks)
    header = struct.pack("<III", 0x46546C67, 2, total_len)
    j_hdr = struct.pack("<II", len(json_bytes), 0x4E4F534A)
    b_hdr = struct.pack("<II", len(bin_chunks), 0x004E4942)

    out_path.write_bytes(header + j_hdr + json_bytes + b_hdr + bin_chunks)


def build_focus_7t_mri_mosaic(template_path: Path, out_webp: Path, n_slices: int = 48, tile_px: int = 192, cols: int = 12) -> dict:
    """
    Create a strictly deep intracranial subcortical/brainstem 7T Tri-MRI WebP mosaic
    from the 100 um refined Edlow/Friedrich template using lazy strided slicing
    (avoiding loading the full 34.7 GB decompressed volume).
    """
    im = nib.load(template_path)
    aff = im.affine
    # Deep intracranial subcortical + brainstem ROI:
    # i in [540..1420] step 2 -> RAS X in [-44, +44] mm
    # j in [640..1620] step 2 -> RAS Y in [-70, +28] mm
    # k in [260..1020] step 2 -> RAS Z in [-46, +30] mm
    i0, i1, si = 540, 1421, 2
    j0, j1, sj = 640, 1621, 2
    k0, k1, sk = 260, 1021, 2

    sub_f = np.asarray(im.dataobj[i0:i1:si, j0:j1:sj, k0:k1:sk], dtype=np.float32)
    nz = sub_f[sub_f > 1.0]
    lo, hi = np.percentile(nz, [1.0, 99.5])
    scaled = np.clip((sub_f - lo) / max(hi - lo, 1e-5), 0.0, 1.0)
    norm = np.rint((scaled ** 0.90) * 255.0).astype(np.uint8)
    sx, sy, sz = norm.shape

    def sample_indices(length: int) -> np.ndarray:
        a = max(0, int(round(length * 0.03)))
        b = min(length - 1, int(round(length * 0.97)))
        return np.linspace(a, b, n_slices)

    ax_idx = sample_indices(sz)
    cor_idx = sample_indices(sy)
    sag_idx = sample_indices(sx)

    rows = math.ceil(n_slices * 3 / cols)
    mosaic = Image.new("L", (cols * tile_px, rows * tile_px), 0)

    def paste_tile(arr2d: np.ndarray, slot: int):
        tile = Image.fromarray(arr2d, mode="L").resize((tile_px, tile_px), Image.Resampling.BILINEAR)
        r, c = divmod(slot, cols)
        mosaic.paste(tile, (c * tile_px, r * tile_px))

    for idx_i, kf in enumerate(ax_idx):
        k = int(round(kf))
        paste_tile(norm[:, :, k][::-1, ::-1].T, idx_i)

    for idx_i, jf in enumerate(cor_idx):
        j = int(round(jf))
        paste_tile(norm[:, j, :][::-1, ::-1].T, n_slices + idx_i)

    for idx_i, if_ in enumerate(sag_idx):
        i = int(round(if_))
        paste_tile(norm[i, :, :][::-1, ::-1].T, 2 * n_slices + idx_i)

    out_webp.parent.mkdir(parents=True, exist_ok=True)
    mosaic.save(out_webp, format="WEBP", quality=85, method=6)

    def sub_to_ras(ix: float, jy: float, kz: float) -> list[float]:
        pt = np.array([i0 + ix * si, j0 + jy * sj, k0 + kz * sk, 1.0], dtype=np.float64)
        return [round(float(v), 2) for v in (aff @ pt)[:3]]

    ras_min = sub_to_ras(0, 0, 0)
    ras_max = sub_to_ras(sx - 1, sy - 1, sz - 1)
    center_ras = [round(0.5 * (ras_min[d] + ras_max[d]), 2) for d in range(3)]
    return {
        "file": f"img/mri/{out_webp.name}",
        "tile": tile_px,
        "cols": cols,
        "rows": rows,
        "nSlices": n_slices,
        "rasMin": ras_min,
        "rasMax": ras_max,
        "centerRas": center_ras,
        "sliceRangeRas": {
            "sag": [sub_to_ras(sag_idx[0], 0, 0)[0], sub_to_ras(sag_idx[-1], 0, 0)[0]],
            "cor": [sub_to_ras(0, cor_idx[0], 0)[1], sub_to_ras(0, cor_idx[-1], 0)[1]],
            "ax": [sub_to_ras(0, 0, ax_idx[0])[2], sub_to_ras(0, 0, ax_idx[-1])[2]],
        },
        "sizeBytes": out_webp.stat().st_size,
    }


def main():
    ap = argparse.ArgumentParser(description="Build FOCUS 7T subcortical GLBs & Tri-MRI mosaic.")
    ap.add_argument("--focus", default=r"C:\Users\pg22\Downloads\FOCUS", help="Path to FOCUS download folder")
    ap.add_argument("--out-dir", default=".", help="Repository root output directory")
    ap.add_argument("--skip-mri", action="store_true", help="Skip rebuilding focus7t_subcortex.webp")
    args = ap.parse_args()

    t0 = time.time()
    focus_root = Path(args.focus)
    atlas_dir = focus_root / "FOCUS_atlas" / "FOCUS Atlas (Friedrich 2026)"
    out_dir = Path(args.out_dir)

    if not atlas_dir.exists():
        sys.exit(f"FOCUS atlas directory not found: {atlas_dir}")

    cmap = load_focus_colormap(atlas_dir / "atlas_index.mat")

    nuclei_ras: list[tuple[str, np.ndarray, np.ndarray, tuple[int, int, int]]] = []
    tracts_mni_ras: list[tuple[str, np.ndarray, np.ndarray, tuple[int, int, int]]] = []
    tracts_sub_ras: list[tuple[str, np.ndarray, np.ndarray, tuple[int, int, int]]] = []

    print("1) Extracting 100 um FOCUS subcortical NIfTI segmentations...")
    nii_specs = [("lh", "L"), ("rh", "R"), ("midline", "")]
    for sub, side_lbl in nii_specs:
        for fp in sorted((atlas_dir / sub).glob("*.nii.gz")):
            stem = fp.name[:-7]
            if sub == "midline" and stem == "Th":
                continue  # skip solid thalamus block so 27 thalamic subnuclei remain clickable
            base = NII_NAMES.get(stem)
            if not base:
                sys.exit(f"Unmapped FOCUS NIfTI stem: {sub}/{fp.name}")
            full_name = f"{base} {side_lbl} (FOCUS 7T)".strip() if side_lbl else f"{base} (FOCUS 7T)"
            rgb = cmap.get(fp.name) or cmap.get(stem) or (225, 175, 130)
            # Keep total triangles compact across 162 nuclei
            cap = 4500 if stem in ("ST", "HIP", "DN", "GPe", "GPi", "PuMPuL") else 2800
            v_ras, f_ras = extract_nii_mesh(fp, max_faces=cap)
            if len(v_ras):
                nuclei_ras.append((full_name, v_ras, f_ras, rgb))
    print(f"   Extracted {len(nuclei_ras)} subcortical segmented structures.")

    print("2) Sweeping 154 curated FOCUS micro-pathways...")
    for sub, side_lbl in [("lh", "L"), ("rh", "R")]:
        for fp in sorted((atlas_dir / sub).glob("*.mat")):
            stem = fp.stem
            for sfx in ("_left", "_right"):
                if stem.endswith(sfx):
                    stem = stem[: -len(sfx)]
            base = MAT_NAMES.get(stem)
            if not base:
                sys.exit(f"Unmapped FOCUS MAT stem: {sub}/{fp.name}")
            full_name = f"{base} {side_lbl} (FOCUS 7T)"
            rgb = cmap.get(fp.name) or cmap.get(f"{stem}.mat") or cmap.get(stem) or (110, 195, 240)
            lines = load_mat_fibers(fp)
            if not lines:
                continue
            v_ov, f_ov = sweep_tubes_ras(lines, k_fibers=11, n_pts=16, n_sides=5, radius_mm=0.25)
            v_st, f_st = sweep_tubes_ras(lines, k_fibers=8, n_pts=14, n_sides=5, radius_mm=0.26)
            if len(v_ov):
                tracts_mni_ras.append((full_name, v_ov, f_ov, rgb))
            if len(v_st):
                tracts_sub_ras.append((full_name, v_st, f_st, rgb))
    print(f"   Swept {len(tracts_mni_ras)} pathway bundles.")

    print("3) Writing GLB bundles...")
    nuc_overlay = [(nm, ras_to_viewer_mni(v), f, rgb) for nm, v, f, rgb in nuclei_ras]
    write_glb(nuc_overlay, out_dir / "focus_nuclei_mni.glb")

    tr_overlay = [(nm, ras_to_viewer_mni(v), f, rgb) for nm, v, f, rgb in tracts_mni_ras]
    write_glb(tr_overlay, out_dir / "focus_tracts_mni.glb")

    standalone = [
        (nm, ras_to_viewer_mm(v), f, rgb) for nm, v, f, rgb in (nuclei_ras + tracts_sub_ras)
    ]
    write_glb(standalone, out_dir / "focus_subcortex.glb")

    for fn in ("focus_nuclei_mni.glb", "focus_tracts_mni.glb", "focus_subcortex.glb"):
        p = out_dir / fn
        print(f"   Wrote {fn:<22} {p.stat().st_size / (1024 * 1024):.2f} MB")

    if not args.skip_mri:
        tpl = focus_root / "FOCUS_template_100um" / "Refined 7T MNI template" / "7T_100um_Edlow_2019_Friedrich_2026_refine.nii.gz"
        out_webp = out_dir / "img" / "mri" / "focus7t_subcortex.webp"
        print("4) Building 7T subcortical Tri-MRI WebP mosaic (lazy ROI slice)...")
        mri_meta = build_focus_7t_mri_mosaic(tpl, out_webp)
        print(f"   Wrote {out_webp} ({mri_meta['sizeBytes'] / 1024:.1f} KB)")
        sim_path = out_dir / "sim_data.json"
        if sim_path.exists():
            sim = json.loads(sim_path.read_text(encoding="utf-8"))
            sim.setdefault("mri", {})["focus7t"] = mri_meta
            sim_path.write_text(json.dumps(sim, indent=1), encoding="utf-8")
            print("   Updated sim_data.json -> mri.focus7t")

    print(f"Done in {time.time() - t0:.1f} s.")


if __name__ == "__main__":
    main()
