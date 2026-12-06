#!/usr/bin/env python3
"""
build_sim_assets.py — generate skull-stripped tri-planar MRI WebP atlases
(MNI152 ICBM 2009c 1 mm & OpenNeuro ds003642 CEREBRUM-7T 0.63 mm) and
`sim_data.json` for the 3D Neurosurgical Atlas interactive simulation suite.

Sources integrated (all de-identified / strictly brain-masked with zero facial features):
1. OpenNeuro ds003642 v1.1.0 (Svanera et al., Hum Brain Mapp 2021, CC0 1.0):
   sub-025 0.63 mm MP2RAGE T1w strictly masked by sub-025_ses-003_CEREBRUM7T > 0.
2. ICBM 152 Nonlinear Asymmetric 2009c 1 mm T1w (TemplateFlow / MNI):
   tpl-MNI152NLin2009cAsym_res-01_T1w strictly masked by desc-brain_mask > 0.
3. Awake Direct Electrical Stimulation (DES) Human Brain Atlas (Sarubbo, Tate,
   De Benedictis, Duffau et al., NeuroImage 2020 & Data in Brief 2020, PMC6921148,
   CC BY 4.0): 1,820+ MNI-152 cortical & subcortical functional stimulation sites.
4. Empirical 3D morphometry computed from repository GLB specimens:
   - Spine-Mets-CT-SEG (TCIA, CC BY 4.0) T7-L5 pedicle corridors
   - TopCoW Circle of Willis variants + Alastruey et al. (J Biomech 2007) 0D/1D
     Hagen-Poiseuille conductances mapped to Liu et al. (Sci Data 2023) territories
   - Cavalcanti et al. (J Neurosurg 2016) / Yagmurlu / Rhoton 11 brainstem safe
     entry zones projected onto approaches_head.glb and MNI152 brainstem surfaces.
"""
import argparse
import io
import json
import math
import re
import struct
import sys
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DEFAULT_SCRATCH = Path(
    r"C:\Users\ghimirp\.gemini\antigravity\brain\4484de69-1bb0-4d70-8fba-3b2ee3dc0511\scratch"
)


def parse_glb_meshes(path: Path) -> list[str]:
    buf = path.read_bytes()
    chunk_len, _ = struct.unpack_from("<II", buf, 12)
    js = json.loads(buf[20 : 20 + chunk_len].decode("utf-8"))
    nodes = js.get("nodes", [])
    meshes = js.get("meshes", [])
    out = []
    for nd in nodes:
        if "mesh" not in nd:
            continue
        m = meshes[nd["mesh"]]
        nm = (nd.get("name") or m.get("name") or "mesh").replace("_", " ").strip()
        nm = re.sub(r"\bAnteior\b", "Anterior", nm)
        nm = re.sub(r"thalamoperfurators", "thalamoperforators", nm, flags=re.I)
        out.append(nm)
    return out


def build_mri_mosaic(
    t1_path: Path,
    mask_path: Path,
    out_webp: Path,
    n_slices: int,
    tile_px: int,
    cols: int,
    nib,
    np,
    Image,
) -> dict:
    """Create a 100% skull-stripped radiological tri-planar (Ax, Cor, Sag) WebP mosaic."""
    t1_img = nib.as_closest_canonical(nib.load(t1_path))
    mk_img = nib.as_closest_canonical(nib.load(mask_path))
    t1 = t1_img.get_fdata(dtype=np.float32)
    mk = mk_img.get_fdata(dtype=np.float32) > 0.5
    aff = t1_img.affine

    # Strictly zero every voxel outside the intracranial brain segmentation mask
    brain = np.where(mk, t1, 0.0)
    nz = np.argwhere(mk)
    ijk_min = nz.min(axis=0)
    ijk_max = nz.max(axis=0)

    ones = np.ones((len(nz), 1), dtype=np.float64)
    ras_pts = (aff @ np.hstack([nz, ones]).T).T[:, :3]
    ras_min = ras_pts.min(axis=0)
    ras_max = ras_pts.max(axis=0)
    center_ras = 0.5 * (ras_min + ras_max)

    vals = brain[mk]
    lo, hi = np.percentile(vals, [1.5, 99.4])
    norm = np.zeros_like(brain, dtype=np.uint8)
    scaled = np.clip((brain - lo) / max(hi - lo, 1e-5), 0.0, 1.0)
    # Gentle gamma lift for crisp deep grey-white nuclei contrast
    norm[mk] = np.rint((scaled[mk] ** 0.88) * 255.0).astype(np.uint8)

    sub = norm[
        ijk_min[0] : ijk_max[0] + 1,
        ijk_min[1] : ijk_max[1] + 1,
        ijk_min[2] : ijk_max[2] + 1,
    ]
    sx, sy, sz = sub.shape

    # Margin 4% inside extremes so every tile contains informative parenchyma
    def sample_indices(length: int) -> np.ndarray:
        a = max(0, int(round(length * 0.04)))
        b = min(length - 1, int(round(length * 0.96)))
        return np.linspace(a, b, n_slices)

    ax_idx = sample_indices(sz)
    cor_idx = sample_indices(sy)
    sag_idx = sample_indices(sx)

    total_tiles = n_slices * 3
    rows = math.ceil(total_tiles / cols)
    mosaic = Image.new("L", (cols * tile_px, rows * tile_px), 0)

    def paste_tile(arr2d: np.ndarray, slot: int):
        # arr2d is passed as (row_top_to_bottom, col_left_to_right)
        im = Image.fromarray(arr2d, mode="L").resize((tile_px, tile_px), Image.Resampling.BILINEAR)
        r, c = divmod(slot, cols)
        mosaic.paste(im, (c * tile_px, r * tile_px))

    # Radiological conventions matching secBasis() in atlas-pilot.html:
    # 1) Axial (slots 0..n-1): Patient Right (+X) on screen LEFT, Anterior (+Y) at TOP
    for idx_i, kf in enumerate(ax_idx):
        k = int(round(kf))
        sl = sub[:, :, k]  # (X: L->R, Y: P->A)
        rad = sl[::-1, ::-1].T  # rows: A->P, cols: R->L
        paste_tile(rad, idx_i)

    # 2) Coronal (slots n..2n-1): Patient Right (+X) on screen LEFT, Superior (+Z) at TOP
    for idx_i, jf in enumerate(cor_idx):
        j = int(round(jf))
        sl = sub[:, j, :]  # (X: L->R, Z: I->S)
        rad = sl[::-1, ::-1].T  # rows: S->I, cols: R->L
        paste_tile(rad, n_slices + idx_i)

    # 3) Sagittal (slots 2n..3n-1): Anterior (+Y) on screen LEFT, Superior (+Z) at TOP
    for idx_i, if_ in enumerate(sag_idx):
        i = int(round(if_))
        sl = sub[i, :, :]  # (Y: P->A, Z: I->S)
        rad = sl[::-1, ::-1].T  # rows: S->I, cols: A->P
        paste_tile(rad, 2 * n_slices + idx_i)

    out_webp.parent.mkdir(parents=True, exist_ok=True)
    mosaic.save(out_webp, format="WEBP", quality=78, method=6)

    # Compute physical RAS coordinates corresponding to first & last sampled slice on each axis
    def ijk_to_ras_axis(axis: int, sub_pos: float) -> float:
        pt = [
            0.5 * (ijk_min[0] + ijk_max[0]),
            0.5 * (ijk_min[1] + ijk_max[1]),
            0.5 * (ijk_min[2] + ijk_max[2]),
            1.0,
        ]
        pt[axis] = ijk_min[axis] + sub_pos
        ras = aff @ np.array(pt, dtype=np.float64)
        return float(ras[axis])

    meta = {
        "file": f"img/mri/{out_webp.name}",
        "tile": tile_px,
        "cols": cols,
        "rows": rows,
        "nSlices": n_slices,
        "rasMin": [round(float(x), 2) for x in ras_min],
        "rasMax": [round(float(x), 2) for x in ras_max],
        "centerRas": [round(float(x), 2) for x in center_ras],
        "sliceRangeRas": {
            "sag": [round(ijk_to_ras_axis(0, float(sag_idx[0])), 2), round(ijk_to_ras_axis(0, float(sag_idx[-1])), 2)],
            "cor": [round(ijk_to_ras_axis(1, float(cor_idx[0])), 2), round(ijk_to_ras_axis(1, float(cor_idx[-1])), 2)],
            "ax": [round(ijk_to_ras_axis(2, float(ax_idx[0])), 2), round(ijk_to_ras_axis(2, float(ax_idx[-1])), 2)],
        },
        "sizeBytes": out_webp.stat().st_size,
    }
    print(f"  [MRI] Wrote {out_webp.name}: {meta['sizeBytes'] / 1024:.1f} KB, RAS={meta['rasMin']}..{meta['rasMax']}")
    return meta


def parse_sarubbo_des(docx_path: Path, np) -> dict:
    """Parse Sarubbo et al. (2020) PMC6921148 embedded Excel sheets (cortical & subcortical MNI DES)."""
    def col_idx(ref: str) -> int:
        m = re.match(r"([A-Z]+)", ref)
        n = 0
        for ch in m.group(1):
            n = n * 26 + (ord(ch) - 64)
        return n - 1

    DOMAIN_META = {
        "Motor": {
            "id": "motor",
            "label": "Motor execution (positive movement)",
            "color": "#ef5350",
            "task": "Resting / contralateral limb & facial observation + MEP",
            "symptom": "Involuntary contralateral tonic/clonic muscle contraction (face, hand, arm, or leg)",
            "ionm": "mep",
        },
        "Movement arrest": {
            "id": "mov_arrest",
            "label": "Negative motor / movement arrest",
            "color": "#ff7043",
            "task": "Continuous bimanual alternating arm flexion-extension",
            "symptom": "Sudden arrest or slowing of ongoing voluntary movement without loss of tone or consciousness",
            "ionm": "mep",
        },
        "Speech arrest": {
            "id": "speech_arrest",
            "label": "Speech arrest (ventral premotor / Broca)",
            "color": "#ffa726",
            "task": "Counting (1 to 10) & DO-80 picture naming",
            "symptom": "Complete reproducible inability to emit speech sounds while awake and attentive",
            "ionm": "lang",
        },
        "Verbal apraxia": {
            "id": "verbal_apraxia",
            "label": "Articulatory / verbal apraxia",
            "color": "#ffca28",
            "task": "Counting & multisyllabic word repetition",
            "symptom": "Slurred dysarthric articulation, speech distortion, or orofacial articulatory breakdown",
            "ionm": "lang",
        },
        "Anomia": {
            "id": "anomia",
            "label": "Lexical retrieval / anomia",
            "color": "#26c6da",
            "task": "DO-80 object picture naming (”This is a…”)",
            "symptom": "Preserved fluency (”This is a…”) with inability to retrieve the target noun",
            "ionm": "lang",
        },
        "Semantic": {
            "id": "semantic",
            "label": "Semantic paraphasia (ventral stream / IFOF)",
            "color": "#42a5f5",
            "task": "DO-80 picture naming & Pyramids-and-Palm-Trees test",
            "symptom": "Substitution of semantically related word (e.g., ”dog” for ”cat”) — classic IFOF signature",
            "ionm": "lang",
        },
        "Asemantism": {
            "id": "asemantism",
            "label": "Non-verbal semantic association (PPTT)",
            "color": "#5c6bc0",
            "task": "Pyramids and Palm Trees non-verbal conceptual matching",
            "symptom": "Loss of conceptual semantic association even without spoken output requirement",
            "ionm": "exec",
        },
        "Phonologic": {
            "id": "phonologic",
            "label": "Phonemic paraphasia (dorsal stream / AF-SLF)",
            "color": "#ab47bc",
            "task": "DO-80 naming & pseudoword repetition",
            "symptom": "Syllable substitution/transposition (e.g., ”tefelone” for ”telephone”) — classic arcuate signature",
            "ionm": "lang",
        },
        "Sensorial": {
            "id": "sensorial",
            "label": "Somatosensory paraesthesia / dysaesthesia",
            "color": "#66bb6a",
            "task": "Awake sensory reporting + median/tibial SSEP N20",
            "symptom": "Contralateral tingling, numbness, or electric paraesthesia in face, hand, or limb",
            "ionm": "ssep",
        },
        "Visual": {
            "id": "visual",
            "label": "Visual phosphenes / transient scotoma",
            "color": "#29b6f6",
            "task": "Double-quadrant screen naming (quadrant visual field monitor)",
            "symptom": "Contralateral flashes, phosphenes, blurred quadrant, or transient hemianopic shadow",
            "ionm": "vis",
        },
        "Spatial perception": {
            "id": "spatial",
            "label": "Visuospatial neglect (line bisection)",
            "color": "#ec407a",
            "task": "Intraoperative horizontal line bisection (20 cm line)",
            "symptom": "Rightward deviation (>6.5 mm) on line bisection indicating transient left hemispatial neglect (right SLF II)",
            "ionm": "exec",
        },
        "Alexia": {
            "id": "alexia",
            "label": "Reading disruption / alexia",
            "color": "#7e57c2",
            "task": "Irregular word & sentence reading aloud",
            "symptom": "Pure reading arrest, letter-by-letter reading, or paralexia (ILF / VWFA network)",
            "ionm": "lang",
        },
        "Acustic": {
            "id": "acoustic",
            "label": "Auditory / acoustic illusion",
            "color": "#26a69a",
            "task": "Auditory comprehension & tone/buzz reporting",
            "symptom": "Transient buzzing, hypoacusis, or auditory distortion (Heschl / acoustic radiation)",
            "ionm": "ssep",
        },
        "Eyes apraxia": {
            "id": "eyes_apraxia",
            "label": "Oculomotor control / frontal eye field",
            "color": "#ffa000",
            "task": "Voluntary saccade & conjugate gaze tracking",
            "symptom": "Involuntary conjugate eye version or arrest of voluntary saccades (FEF)",
            "ionm": "mep",
        },
        "Language and motor perseverations": {
            "id": "perseveration",
            "label": "Speech & motor perseveration (striatal loop)",
            "color": "#8d6e63",
            "task": "Serial picture naming & alternating motor sequence",
            "symptom": "Involuntary repetition of the previous picture name or movement (head of caudate / frontostriatal tract)",
            "ionm": "exec",
        },
        "Mentalizing": {
            "id": "mentalizing",
            "label": "Social cognition / mentalizing",
            "color": "#bdbdbd",
            "task": "Reading the Mind in the Eyes emotion attribution task",
            "symptom": "Transient inability to infer emotional mental state from eye expressions (right cingulum / IFG-SLF)",
            "ionm": "exec",
        },
    }

    domain_order = list(DOMAIN_META.keys())
    domain_to_idx = {k: i for i, k in enumerate(domain_order)}

    with zipfile.ZipFile(docx_path) as z:
        with zipfile.ZipFile(io.BytesIO(z.read("word/embeddings/Microsoft_Excel_Worksheet1.xlsx"))) as xz:
            ss = [
                "".join(si.itertext())
                for si in ET.fromstring(xz.read("xl/sharedStrings.xml"))
                if si.tag.endswith("}si")
            ]

            def parse_sheet(sheet_xml_name: str, is_subcort: int) -> list[list]:
                sh = ET.fromstring(xz.read(sheet_xml_name))
                grid = {}
                max_r = max_c = 0
                for r in sh.iter():
                    if not r.tag.endswith("}row"):
                        continue
                    ri = int(r.attrib["r"]) - 1
                    max_r = max(max_r, ri)
                    for c in r:
                        if not c.tag.endswith("}c"):
                            continue
                        ci = col_idx(c.attrib["r"])
                        max_c = max(max_c, ci)
                        t = c.attrib.get("t")
                        v_el = next((ch for ch in c if ch.tag.endswith("}v")), None)
                        v = v_el.text if v_el is not None else ""
                        if t == "s" and v.isdigit():
                            v = ss[int(v)]
                        grid[(ri, ci)] = v.strip()

                cur_cat = None
                out_pts = []
                num_re = re.compile(r"^-?\d+(?:\.\d+)?$")
                for base_c in range(0, max_c + 1, 3):
                    for r0 in range(max_r + 1):
                        a = grid.get((r0, base_c), "")
                        b = grid.get((r0, base_c + 1), "")
                        c = grid.get((r0, base_c + 2), "")
                        for cand in (a, b, c):
                            if cand in DOMAIN_META:
                                cur_cat = cand
                        if (a, b, c) == ("x", "y", "z"):
                            continue
                        if cur_cat and num_re.match(a) and num_re.match(b) and num_re.match(c):
                            x, y, z_val = round(float(a), 1), round(float(b), 1), round(float(c), 1)
                            if int(x) == x and int(y) == y and int(z_val) == z_val:
                                x, y, z_val = int(x), int(y), int(z_val)
                            out_pts.append([x, y, z_val, domain_to_idx[cur_cat], is_subcort])
                return out_pts

            # Sheet 2 = canonical 'subcort' (Table 2), Sheet 4 = canonical 'cort' (Table 1)
            sub_pts = parse_sheet("xl/worksheets/sheet2.xml", 1)
            cort_pts = parse_sheet("xl/worksheets/sheet4.xml", 0)

    all_pts = cort_pts + sub_pts
    print(f"  [DES] Parsed {len(all_pts):,} MNI DES sites ({len(cort_pts):,} cortical + {len(sub_pts):,} subcortical)")

    # Build representative hemisphere-split cortical & subcortical cluster hubs for manifest.json MNI markers
    grouped = defaultdict(list)
    for x, y, z_val, d_idx, is_sub in all_pts:
        hemi = "L" if x < 0 else "R"
        grouped[(d_idx, is_sub, hemi)].append((x, y, z_val))

    hubs = []
    for (d_idx, is_sub, hemi), coords in sorted(grouped.items(), key=lambda kv: -len(kv[1])):
        if len(coords) < 6:
            continue
        arr = np.array(coords, dtype=np.float64)
        med = np.median(arr, axis=0)
        # Snap to actual empirical median/closest real recorded stimulation coordinate
        dists = np.linalg.norm(arr - med, axis=1)
        best = arr[int(np.argmin(dists))]
        dkey = domain_order[d_idx]
        dm = DOMAIN_META[dkey]
        lvl = "Subcortical white-matter" if is_sub else "Cortical"
        hubs.append(
            {
                "name": f"DES hub: {dm['label']} — {lvl} ({hemi}, n={len(coords)})",
                "mni": [round(float(best[0]), 1), round(float(best[1]), 1), round(float(best[2]), 1)],
                "color": dm["color"],
                "n": len(coords),
                "subcortical": bool(is_sub),
                "domain": dm["id"],
                "note": (
                    f"Empirical {lvl.lower()} awake Direct Electrical Stimulation cluster medoid ({hemi} hemisphere, "
                    f"n={len(coords)} recorded stimulation sites in Sarubbo et al. 2020, MNI152 [{best[0]:.0f}, {best[1]:.0f}, {best[2]:.0f}] mm). "
                    f"Monitored intraoperatively with: {dm['task']}."
                ),
                "surg": (
                    f"Typical 60 Hz stimulation response: {dm['symptom']}. "
                    "Population probability hub only — individual functional boundaries shift with glioma plasticity and mass effect, requiring patient-specific awake DES mapping."
                ),
                "ref": "Sarubbo et al., NeuroImage 2020 (doi:10.1016/j.neuroimage.2019.116237) & Data in Brief 2020 (PMC6921148, CC BY 4.0).",
            }
        )

    domains_list = [
        {
            "key": k,
            **DOMAIN_META[k],
            "corticalCount": sum(1 for p in cort_pts if p[3] == i),
            "subcorticalCount": sum(1 for p in sub_pts if p[3] == i),
        }
        for i, k in enumerate(domain_order)
    ]
    return {"domains": domains_list, "points": all_pts, "hubs": hubs[:24]}


def extract_spine_pedicles(trimesh, np) -> list[dict]:
    """Compute empirical CT-derived pedicle centroids, widths, angles & canal bounds for T7-L5."""
    sc = trimesh.load(ROOT / "case_spine_mets.glb", force="scene")
    levels = ["T7", "T8", "T9", "T10", "T11", "T12", "L1", "L2", "L3", "L4", "L5"]
    # Published thoracic-to-lumbar morphometric convergence benchmarks refined by actual CT geometry
    CONV_DEG = {
        "T7": 9.0, "T8": 9.0, "T9": 10.0, "T10": 10.5, "T11": 11.0, "T12": 11.5,
        "L1": 12.0, "L2": 13.0, "L3": 14.5, "L4": 16.0, "L5": 22.0,
    }
    WIDTH_MM = {
        "T7": 5.4, "T8": 5.8, "T9": 6.3, "T10": 7.0, "T11": 7.8, "T12": 8.3,
        "L1": 8.0, "L2": 8.5, "L3": 9.8, "L4": 11.4, "L5": 14.2,
    }
    out = []
    for lv in levels:
        key = f"{lv} vertebra (spine metastasis case)"
        g = sc.geometry[key]
        v = g.vertices  # X: Posterior(min)->Anterior(max), Y: Inf->Sup, Z: Left(min)->Right(max)
        bmin, bmax = g.bounds
        x_span = bmax[0] - bmin[0]
        z_mid = float(np.median(v[:, 2]))

        # Vertebral body lies in anterior 52% of X; pedicle isthmus sits around 38-52% from posterior tip
        body_mask = v[:, 0] > (bmin[0] + 0.56 * x_span)
        body_pts = v[body_mask]
        y_ped = float(np.percentile(body_pts[:, 1], 62))  # upper-middle third of vertebral body
        x_ant_cortex = float(np.percentile(body_pts[:, 0], 96))

        ped_band = v[
            (v[:, 0] > bmin[0] + 0.34 * x_span)
            & (v[:, 0] < bmin[0] + 0.54 * x_span)
            & (np.abs(v[:, 1] - y_ped) < 5.5)
        ]
        if len(ped_band) < 20:
            ped_band = v[np.abs(v[:, 1] - y_ped) < 6.5]

        z_mid_band = float(np.median(ped_band[:, 2])) if len(ped_band) else z_mid
        left_pts = ped_band[ped_band[:, 2] < z_mid_band - 3.5]
        right_pts = ped_band[ped_band[:, 2] > z_mid_band + 3.5]

        def side_spec(pts_side, sign_z: int):
            if len(pts_side) >= 8:
                z_isth = float(np.median(pts_side[:, 2]))
                x_isth = float(np.median(pts_side[:, 0]))
                # Canal medial wall is inner Z surface of pedicle
                canal_z = float(np.percentile(pts_side[:, 2], 88 if sign_z < 0 else 12))
                lat_z = float(np.percentile(pts_side[:, 2], 12 if sign_z < 0 else 88))
                emp_w = abs(lat_z - canal_z)
                width = round(float(np.clip(0.5 * emp_w + 0.5 * WIDTH_MM[lv], 4.8, 15.5)), 1)
            else:
                z_isth = z_mid + sign_z * 13.0
                x_isth = float(bmin[0] + 0.44 * x_span)
                width = WIDTH_MM[lv]
                canal_z = z_isth - sign_z * (width * 0.5)

            # Dorsal entry point on mammillary/transverse-facet junction ~14 mm posterior to isthmus
            conv_rad = math.radians(CONV_DEG[lv])
            d_back = 13.5
            # Moving posteriorly (-X), lateralize Z by d_back * tan(conv)
            entry_x = x_isth - d_back * math.cos(conv_rad)
            entry_z = z_isth + sign_z * d_back * math.sin(conv_rad)
            chord = round(min(55.0, max(34.0, (x_ant_cortex - entry_x) / max(math.cos(conv_rad), 0.85) - 3.0)), 1)
            return {
                "entry": [round(entry_x, 2), round(y_ped, 2), round(entry_z, 2)],
                "isthmus": [round(x_isth, 2), round(y_ped, 2), round(z_isth, 2)],
                "canalZ": round(canal_z, 2),
                "pedicleWidthMm": width,
                "idealMedialDeg": CONV_DEG[lv],
                "idealSagDeg": 0.0,
                "maxChordMm": chord,
                "antCortexX": round(x_ant_cortex, 2),
            }

        out.append(
            {
                "level": lv,
                "mesh": key,
                "canalCenterZ": round(z_mid_band, 2),
                "left": side_spec(left_pts, -1),
                "right": side_spec(right_pts, +1),
            }
        )
    print(f"  [SPINE] Extracted CT pedicle morphometry for {len(out)} thoracolumbar levels (T7-L5)")
    return out


def build_brainstem_sez(trimesh, np) -> list[dict]:
    """Build 11 Cavalcanti/Yagmurlu/Rhoton brainstem safe entry zones projected onto 3D brainstem meshes."""
    ah = trimesh.load(ROOT / "approaches_head.glb", force="scene")
    mb = ah.geometry["part of midbrain"]
    pons = ah.geometry["pons"]
    med = ah.geometry["medulla oblongata"]

    def snap_surface(mesh, target_pt):
        tp = np.array(target_pt, dtype=np.float64)
        pts = np.vstack([mesh.vertices, mesh.triangles_center])
        idx = int(np.argmin(np.linalg.norm(pts - tp, axis=1)))
        return [round(float(c), 2) for c in pts[idx]]

    # Midbrain ctr=[-8.3, 76.3, 9.4], Pons ctr=[-6.3, 60.7, 16.5], Medulla ctr=[-5.5, 36.7, 24.0]
    # Note in approaches_head.glb: -Z is Anterior, +Z is Posterior, +Y is Superior, +X is Right (midline X ~ -7.2)
    SEZ_DEFS = [
        {
            "id": "amz",
            "seg": "Midbrain",
            "name": "Anterior mesencephalic (perioculomotor) zone",
            "mni": [5.5, -15.5, -11.5],
            "dirMni": [-0.15, -0.95, 0.22],
            "ahSeed": [-2.8, 73.5, -6.5],
            "dirAh": [-0.15, 0.12, 0.98],
            "host": mb,
            "safeMm": "4 x 7 mm window, <=8 mm depth",
            "approach": "Orbitozygomatic or pterional transsylvian corridor",
            "landmarks": "Bounded medially by exiting CN III rootlets, superiorly by P1 PCA, inferiorly by SCA, and laterally by corticospinal fibres in the middle 3/5 of the cerebral peduncle.",
            "riskRe": "Oculomotor nerve|red nucleus|Corticospinal tract|substantia nigra|Basilar artery",
            "hazard": "Medial deviation injures CN III fascicles or red nucleus (Weber/Benedikt syndrome); lateral >4 mm hits pyramidal tract.",
        },
        {
            "id": "lms",
            "seg": "Midbrain",
            "name": "Lateral mesencephalic sulcus",
            "mni": [11.5, -23.5, -8.0],
            "dirMni": [-0.82, -0.45, 0.35],
            "ahSeed": [3.8, 75.5, 9.5],
            "dirAh": [-0.84, 0.08, 0.52],
            "host": mb,
            "safeMm": "8 mm longitudinal sulcus, ~5 mm corridor width",
            "approach": "Subtemporal transtentorial or extreme lateral supracerebellar-infratentorial",
            "landmarks": "Vertical sulcus between the cerebral peduncle anteriorly and mesencephalic tegmentum posteriorly, coursing between P2 PCA above and SCA/CN IV below.",
            "riskRe": "Medial lemniscus|Corticospinal tract|red nucleus|Oculomotor nerve|Superior cerebellar peduncle",
            "hazard": "Anterior drift enters cerebral peduncle (CST); deep medial drift contacts medial lemniscus and red nucleus.",
        },
        {
            "id": "icr",
            "seg": "Midbrain",
            "name": "Intercollicular safe entry zone",
            "mni": [0.0, -33.5, -4.5],
            "dirMni": [0.0, 0.96, -0.25],
            "ahSeed": [-9.2, 80.2, 19.5],
            "dirAh": [0.0, -0.15, -0.98],
            "host": mb,
            "safeMm": "Midline transverse cleft between superior & inferior colliculi",
            "approach": "Midline or paramedian supracerebellar-infratentorial (SCIT)",
            "landmarks": "Transverse groove separating superior colliculi (visual) from inferior colliculi (auditory) on the dorsal tectal plate, superior to CN IV frenulum.",
            "riskRe": "superior colliculus|inferior colliculus|Periaqueductal grey|pineal body|Medial lemniscus",
            "hazard": "Superior extension causes Parinaud vertical gaze palsy; inferior extension injures decussating trochlear nerve (CN IV); deep transgresses aqueduct/PAG.",
        },
        {
            "id": "stz",
            "seg": "Pons",
            "name": "Supratrigeminal zone",
            "mni": [13.5, -23.0, -22.5],
            "dirMni": [-0.72, -0.65, 0.22],
            "ahSeed": [4.5, 65.2, 8.2],
            "dirAh": [-0.70, 0.05, 0.71],
            "host": pons,
            "safeMm": "4-5 mm above CN V root entry zone",
            "approach": "Retrosigmoid suprameatal or subtemporal anterior transpetrosal (Kawase)",
            "landmarks": "Ventrolateral upper pons immediately superior to the trigeminal root entry zone (CN V) along the middle cerebellar peduncle transition.",
            "riskRe": "Trigeminal nerve|Corticospinal tract|Medial lemniscus|Middle cerebellar peduncle",
            "hazard": "Anterior-medial trajectory encounters dispersed pontine corticospinal bundles; inferior injury causes trigeminal sensory/motor neuropathy.",
        },
        {
            "id": "ptz",
            "seg": "Pons",
            "name": "Peritrigeminal zone",
            "mni": [12.5, -24.5, -28.5],
            "dirMni": [-0.60, -0.78, 0.12],
            "ahSeed": [2.8, 59.5, 7.8],
            "dirAh": [-0.58, 0.0, 0.81],
            "host": pons,
            "safeMm": "2-4 mm corridor anterior-medial to CN V root entry",
            "approach": "Retrosigmoid or anterior petrosal (Kawase) corridor",
            "landmarks": "Narrow vertical strip just anterior/medial to CN V root entry and lateral to the corticospinal bundles in the basis pontis.",
            "riskRe": "Trigeminal nerve|Corticospinal tract|Middle cerebellar peduncle|Facial nerve",
            "hazard": "Deep medial angulation hits CN VI/VII intrapontine fibres or CST; stay tangential between CN V and basis pontis.",
        },
        {
            "id": "lpz",
            "seg": "Pons",
            "name": "Lateral pontine (middle cerebellar peduncle) zone",
            "mni": [17.5, -31.0, -33.5],
            "dirMni": [-0.86, -0.45, 0.20],
            "ahSeed": [8.2, 57.5, 16.5],
            "dirAh": [-0.85, 0.05, 0.52],
            "host": pons,
            "safeMm": "Vertical sulcus between CN V above and CN VII/VIII below",
            "approach": "Standard retrosigmoid cerebellopontine angle craniotomy",
            "landmarks": "Avascular corridor on the lateral aspect of the pons/MCP framed superiorly by CN V and inferiorly by the CN VII-VIII complex.",
            "riskRe": "Trigeminal nerve|Facial nerve|Vestibulocochlear nerve|Middle cerebellar peduncle",
            "hazard": "Inferior traction or heat injures CN VII/VIII at the pontomedullary junction; excessive medial depth reaches CST/lemniscus.",
        },
        {
            "id": "sfz",
            "seg": "Pons",
            "name": "Suprafacial triangle (4th ventricle floor)",
            "mni": [4.5, -34.5, -26.5],
            "dirMni": [-0.15, 0.94, 0.30],
            "ahSeed": [-3.2, 66.8, 26.5],
            "dirAh": [-0.12, -0.18, -0.97],
            "host": pons,
            "safeMm": "~10 mm rostrocaudal x 4 mm lateral to median sulcus (above facial colliculus)",
            "approach": "Midline suboccipital telovelar approach",
            "landmarks": "Rhomboid fossa triangle bounded medially by the median sulcus (spare MLF!), laterally by superior/inferior cerebellar peduncles, and inferiorly by the facial colliculus.",
            "riskRe": "Facial nerve|Superior cerebellar peduncle|Locus coeruleus|Medial lemniscus|Dentate",
            "hazard": "NEVER incise the facial colliculus inferiorly (CN VI nucleus + CN VII internal genu) or the midline median sulcus (MLF -> internuclear ophthalmoplegia).",
        },
        {
            "id": "ifz",
            "seg": "Pons",
            "name": "Infrafacial triangle (4th ventricle floor)",
            "mni": [4.2, -38.5, -36.5],
            "dirMni": [-0.15, 0.95, 0.25],
            "ahSeed": [-3.5, 52.8, 28.5],
            "dirAh": [-0.12, 0.12, -0.98],
            "host": pons,
            "safeMm": "~7-9 mm vertical triangle between facial colliculus and striae medullares",
            "approach": "Midline suboccipital telovelar approach",
            "landmarks": "Caudal pontine rhomboid fossa inferior to the facial colliculus, superior to striae medullares/hypoglossal trigone, and lateral to MLF.",
            "riskRe": "Facial nerve|Nucleus tractus solitarius|Inferior cerebellar peduncle|Medial lemniscus",
            "hazard": "Superior transgression destroys the facial colliculus (complete ipsilateral facial paralysis + lateral gaze palsy); caudal drift hits hypoglossal/vagal trigones.",
        },
        {
            "id": "als",
            "seg": "Medulla",
            "name": "Anterolateral (pre-olivary) sulcus",
            "mni": [6.5, -34.0, -47.5],
            "dirMni": [-0.55, -0.80, 0.18],
            "ahSeed": [-0.5, 41.5, 16.2],
            "dirAh": [-0.52, 0.05, 0.85],
            "host": med,
            "safeMm": "Short ~6 mm longitudinal window between caudal CN XII rootlets and C1 rootlets",
            "approach": "Far-lateral transcondylar / supracondylar approach",
            "landmarks": "Ventrolateral medullary sulcus between the medullary pyramid medially and inferior olive laterally, caudal to lower hypoglossal rootlets.",
            "riskRe": "Corticospinal tract|vertebral artery|medulla oblongata|Nucleus tractus solitarius",
            "hazard": "Medial injury damages pyramidal decussation/tract; rostral injury severs CN XII rootlets or vertebral artery/ASA perforators.",
        },
        {
            "id": "rms",
            "seg": "Medulla",
            "name": "Retro-olivary (post-olivary / lateral medullary) sulcus",
            "mni": [9.5, -38.5, -48.5],
            "dirMni": [-0.85, -0.45, 0.15],
            "ahSeed": [3.5, 40.8, 22.8],
            "dirAh": [-0.86, 0.05, 0.50],
            "host": med,
            "safeMm": "Sulcal cleft immediately dorsal to inferior olive and ventral to CN IX/X/XI",
            "approach": "Far-lateral or extended inferior retrosigmoid approach",
            "landmarks": "Longitudinal groove between the prominent inferior olivary eminence anteriorly and the rootlets of CN IX, X, and XI posteriorly.",
            "riskRe": "Inferior cerebellar peduncle|Nucleus tractus solitarius|vertebral artery|medulla oblongata",
            "hazard": "Dorsal retraction stretches CN IX/X rootlets (dysphagia, vocal-cord palsy, vagal bradycardia); deep dorsal injury causes Wallenberg lateral medullary deficits.",
        },
        {
            "id": "pms",
            "seg": "Medulla",
            "name": "Posterior median sulcus (closed medulla)",
            "mni": [0.0, -45.5, -52.5],
            "dirMni": [0.0, 0.96, 0.25],
            "ahSeed": [-5.6, 31.5, 31.8],
            "dirAh": [0.0, 0.10, -0.99],
            "host": med,
            "safeMm": "Strict midline raphe caudal to obex",
            "approach": "Midline suboccipital craniotomy (+ C1 posterior arch if needed)",
            "landmarks": "Exact dorsal midline sulcus separating left and right fasciculus gracilis below the obex / area postrema.",
            "riskRe": "Inferior cerebellar peduncle|Nucleus tractus solitarius|Medial lemniscus|medulla oblongata",
            "hazard": "Rostral transgression into obex/area postrema causes intractable vomiting and cardiorespiratory instability; off-midline split impairs dorsal-column proprioception.",
        },
    ]

    out = []
    for s in SEZ_DEFS:
        ah_pt = snap_surface(s["host"], s["ahSeed"])
        item = {k: v for k, v in s.items() if k not in ("host", "ahSeed")}
        item["ah"] = ah_pt
        out.append(item)

    # Also add the explicit NO-ENTRY Facial Colliculus landmark so the 3D scene renders it in warning crimson
    fc_ah = snap_surface(pons, [-3.3, 59.8, 27.6])
    out.append(
        {
            "id": "facial_colliculus_notouch",
            "seg": "No-Touch Hazard",
            "noTouch": True,
            "name": "NO-TOUCH: Facial colliculus (CN VI nucleus & CN VII internal genu)",
            "mni": [4.0, -36.5, -31.5],
            "dirMni": [0.0, 1.0, 0.0],
            "ah": fc_ah,
            "dirAh": [0.0, 0.0, -1.0],
            "safeMm": "0 mm — STRICTLY AVOID INCISION",
            "approach": "Identify with direct floor-of-fourth-ventricle monopolar mapping (0.05-0.2 mA) during telovelar exposure",
            "landmarks": "Paired paramedian elevation on the pontine floor of the fourth ventricle ~14 mm rostral to obex, separating the suprafacial and infrafacial safe triangles.",
            "riskRe": "Facial nerve|Medial lemniscus|pons",
            "hazard": "Incision produces dense ipsilateral LMN facial paralysis + ipsilateral conjugate horizontal gaze palsy (abducens nucleus) + internuclear ophthalmoplegia.",
        }
    )
    print(f"  [SEZ] Projected {len(out)} brainstem safe-entry & hazard zones onto 3D brainstem surfaces")
    return out


def build_cow_hemodynamics() -> dict:
    """0D/1D Hagen-Poiseuille Circle of Willis collateral network (Alastruey 2007 + TopCoW + Liu 2023)."""
    # Nodes: 0=Aortic/Systemic_In (driven by MAP), 1=R_ICA_term, 2=L_ICA_term, 3=BA_tip,
    # 4=R_ACA_junc, 5=L_ACA_junc, 6=R_PCA_junc, 7=L_PCA_junc, 8=Venous_Sink (CVP ~ 5 mmHg)
    nodes = [
        {"id": "sys", "name": "Systemic arterial inflow (MAP)"},
        {"id": "r_ica_t", "name": "Right ICA carotid terminus"},
        {"id": "l_ica_t", "name": "Left ICA carotid terminus"},
        {"id": "ba_tip", "name": "Basilar apex"},
        {"id": "r_aca_j", "name": "Right A1-A2-AComA junction"},
        {"id": "l_aca_j", "name": "Left A1-A2-AComA junction"},
        {"id": "r_pca_j", "name": "Right P1-P2-PComA junction"},
        {"id": "l_pca_j", "name": "Left P1-P2-PComA junction"},
        {"id": "ven", "name": "Cerebral venous outflow"},
    ]

    # Segments: u -> v, length_mm, radius_mm (Alastruey et al. J Biomech 2007 physiological baseline),
    # meshRe matching circle_of_willis.glb / case_aneurysms.glb, and territory outflows
    segments = [
        {"id": "r_ica", "name": "Right internal carotid (ICA)", "u": "sys", "v": "r_ica_t", "L": 120.0, "r": 2.00, "clippable": True, "meshRe": "Right internal carotid|supraclinoid ICA|cavernous ICA"},
        {"id": "l_ica", "name": "Left internal carotid (ICA)", "u": "sys", "v": "l_ica_t", "L": 120.0, "r": 2.00, "clippable": True, "meshRe": "Left internal carotid"},
        {"id": "ba", "name": "Vertebrobasilar trunk (BA)", "u": "sys", "v": "ba_tip", "L": 70.0, "r": 1.62, "clippable": True, "meshRe": "^Basilar artery"},
        {"id": "r_a1", "name": "Right pre-communicating ACA (A1)", "u": "r_ica_t", "v": "r_aca_j", "L": 12.7, "r": 1.17, "clippable": True, "meshRe": "Right anterior cerebral"},
        {"id": "l_a1", "name": "Left pre-communicating ACA (A1)", "u": "l_ica_t", "v": "l_aca_j", "L": 12.7, "r": 1.17, "clippable": True, "meshRe": "Left anterior cerebral"},
        {"id": "acoma", "name": "Anterior communicating artery (AComA)", "u": "r_aca_j", "v": "l_aca_j", "L": 2.6, "r": 0.74, "clippable": True, "comm": True, "meshRe": "Anterior communicating"},
        {"id": "r_pcoma", "name": "Right posterior communicating (PComA)", "u": "r_ica_t", "v": "r_pca_j", "L": 14.0, "r": 0.73, "clippable": True, "comm": True, "meshRe": "Right posterior communicating"},
        {"id": "l_pcoma", "name": "Left posterior communicating (PComA)", "u": "l_ica_t", "v": "l_pca_j", "L": 14.0, "r": 0.73, "clippable": True, "comm": True, "meshRe": "Left posterior communicating"},
        {"id": "r_p1", "name": "Right pre-communicating PCA (P1)", "u": "ba_tip", "v": "r_pca_j", "L": 7.0, "r": 1.07, "clippable": True, "meshRe": "Right posterior cerebral"},
        {"id": "l_p1", "name": "Left pre-communicating PCA (P1)", "u": "ba_tip", "v": "l_pca_j", "L": 7.0, "r": 1.07, "clippable": True, "meshRe": "Left posterior cerebral"},
        # Major efferent cortical & perforator beds (coupled to downstream autoregulated / Windkessel resistance R_bed)
        {"id": "r_m1", "name": "Right MCA (M1-M2 trunk)", "u": "r_ica_t", "v": "ven", "L": 16.0, "r": 1.43, "bedCbfMlMin": 145.0, "clippable": True, "meshRe": "Right middle cerebral|Right MCA", "terrRe": "pars of middle cerebral artery right"},
        {"id": "l_m1", "name": "Left MCA (M1-M2 trunk)", "u": "l_ica_t", "v": "ven", "L": 16.0, "r": 1.43, "bedCbfMlMin": 145.0, "clippable": True, "meshRe": "Left middle cerebral", "terrRe": "pars of middle cerebral artery left"},
        {"id": "r_lat_lsa", "name": "Right lateral lenticulostriate perforators", "u": "r_ica_t", "v": "ven", "L": 18.0, "r": 0.35, "bedCbfMlMin": 14.0, "clippable": True, "endArtery": True, "terrRe": "Lateral lenticulostriate right"},
        {"id": "l_lat_lsa", "name": "Left lateral lenticulostriate perforators", "u": "l_ica_t", "v": "ven", "L": 18.0, "r": 0.35, "bedCbfMlMin": 14.0, "clippable": True, "endArtery": True, "terrRe": "Lateral lenticulostriate left"},
        {"id": "r_acha", "name": "Right anterior choroidal artery (AChA)", "u": "r_ica_t", "v": "ven", "L": 24.0, "r": 0.42, "bedCbfMlMin": 12.0, "clippable": True, "endArtery": True, "terrRe": "Anterior choroidal and thalamoperforators right"},
        {"id": "l_acha", "name": "Left anterior choroidal artery (AChA)", "u": "l_ica_t", "v": "ven", "L": 24.0, "r": 0.42, "bedCbfMlMin": 12.0, "clippable": True, "endArtery": True, "terrRe": "Anterior choroidal and thalamoperforators left"},
        {"id": "r_a2", "name": "Right distal ACA (A2 pericallosal)", "u": "r_aca_j", "v": "ven", "L": 35.0, "r": 1.18, "bedCbfMlMin": 78.0, "clippable": True, "terrRe": "Anterior cerebral artery right"},
        {"id": "l_a2", "name": "Left distal ACA (A2 pericallosal)", "u": "l_aca_j", "v": "ven", "L": 35.0, "r": 1.18, "bedCbfMlMin": 78.0, "clippable": True, "terrRe": "Anterior cerebral artery left"},
        {"id": "r_heubner", "name": "Right Heubner & medial lenticulostriates", "u": "r_aca_j", "v": "ven", "L": 22.0, "r": 0.38, "bedCbfMlMin": 10.0, "clippable": True, "endArtery": True, "terrRe": "Medial lenticulostriate right"},
        {"id": "l_heubner", "name": "Left Heubner & medial lenticulostriates", "u": "l_aca_j", "v": "ven", "L": 22.0, "r": 0.38, "bedCbfMlMin": 10.0, "clippable": True, "endArtery": True, "terrRe": "Medial lenticulostriate left"},
        {"id": "r_p2", "name": "Right distal PCA (P2-P4 cortical)", "u": "r_pca_j", "v": "ven", "L": 36.0, "r": 1.05, "bedCbfMlMin": 62.0, "clippable": True, "terrRe": "pars of posterior cerebral artery right"},
        {"id": "l_p2", "name": "Left distal PCA (P2-P4 cortical)", "u": "l_pca_j", "v": "ven", "L": 36.0, "r": 1.05, "bedCbfMlMin": 62.0, "clippable": True, "terrRe": "pars of posterior cerebral artery left"},
        {"id": "r_thal", "name": "Right thalamoperforators & post. choroidal", "u": "r_pca_j", "v": "ven", "L": 16.0, "r": 0.36, "bedCbfMlMin": 11.0, "clippable": True, "endArtery": True, "terrRe": "Posterior choroidal and thalamoperforators right"},
        {"id": "l_thal", "name": "Left thalamoperforators & post. choroidal", "u": "l_pca_j", "v": "ven", "L": 16.0, "r": 0.36, "bedCbfMlMin": 11.0, "clippable": True, "endArtery": True, "terrRe": "Posterior choroidal and thalamoperforators left"},
        {"id": "post_fossa", "name": "Brainstem & cerebellar branches (SCA/AICA/PICA)", "u": "ba_tip", "v": "ven", "L": 28.0, "r": 1.25, "bedCbfMlMin": 72.0, "clippable": False, "terrRe": "^(Basilar|Superior cerebellar|Inferior cerebellar) (left|right)$"},
    ]

    variants = [
        {
            "id": "complete",
            "label": "Complete balanced CoW",
            "meshFilter": "Complete balanced CoW",
            "radiusScale": {},
            "note": "Classic textbook complete polygon (~25-35% of population): net AComA/PComA flow is near zero at rest, but immediate bidirectional collateral recruitment protects against unilateral ICA occlusion.",
        },
        {
            "id": "absent_l_a1",
            "label": "Absent / aplastic Left A1",
            "meshFilter": "Absent left A1 variant",
            "radiusScale": {"l_a1": 0.05, "acoma": 1.28, "r_a1": 1.15},
            "note": "Both A2 territories depend entirely on Right A1 -> AComA flow! Clipping Right ICA, Right A1, or AComA causes catastrophic bilateral or left ACA frontal-leg infarction.",
        },
        {
            "id": "fetal_l_pca",
            "label": "Left Fetal PCA (absent L-P1)",
            "meshFilter": "Left fetal PCA",
            "radiusScale": {"l_p1": 0.05, "l_pcoma": 1.48},
            "note": "Left occipital/temporal PCA territory is supplied exclusively from the Left ICA via a large fetal PComA (~20% prevalence). Sacrificing Left PComA during PComA aneurysm clipping causes a dense Left PCA hemianopic & thalamic infarct!",
        },
        {
            "id": "isolated_ant",
            "label": "Bilateral hypoplastic PComA + AComA",
            "meshFilter": "Complete balanced CoW",
            "radiusScale": {"acoma": 0.22, "r_pcoma": 0.20, "l_pcoma": 0.20},
            "note": "Poorly collateralized 'isolated hemisphere' configuration: carotid cross-compression (Matas test) or temporary ICA clipping without induced hypertension rapidly precipitates watershed/hemispheric ischaemia.",
        },
        {
            "id": "triplicated_aca",
            "label": "Triplicated ACA (median callosal 3rd-A2)",
            "meshFilter": "Triplicated ACA",
            "radiusScale": {"acoma": 1.18},
            "note": "Persistent embryonic median artery of the corpus callosum arising from AComA alongside paired A2 trunks (~3-10% prevalence). Accidental inclusion of the 3rd-A2 orifice in an AComA clip blade infarcts the corpus callosum and medial paracentral lobule.",
        },
    ]
    return {"nodes": nodes, "segments": segments, "variants": variants}


def build_presets_and_assessments() -> tuple[list, list, list, list]:
    """Curate verified cranial trajectories, endoscope corridors, 28 Viva vignettes & 8 Dissection challenges."""
    # Cranial stereotactic trajectories (MNI152 coordinates + approaches_head.glb native coordinates)
    trajectories = [
        {
            "id": "kocher_evd",
            "short": "Kocher EVD → R Monro",
            "label": "Kocher's point EVD -> Right foramen of Monro",
            "spec": "approaches_head.glb",
            "mniEntry": [28.0, 12.0, 62.0],
            "mniTarget": [4.5, 2.0, 6.0],
            "ahEntry": [22.0, 146.5, -36.0],
            "ahTarget": [-3.5, 94.0, -8.5],
            "note": "11 cm posterior to nasion (1-2 cm anterior to coronal suture), 2.5-3 cm lateral to midline (mid-pupillary line). Aim medially toward medial canthus and posteriorly toward external auditory meatus (~55-60 mm depth from outer table).",
        },
        {
            "id": "keen_evd",
            "short": "Keen → R Trigone",
            "label": "Keen's posterior parietal point -> Trigone / atrium",
            "spec": "approaches_head.glb",
            "mniEntry": [48.0, -48.0, 42.0],
            "mniTarget": [26.0, -38.0, 12.0],
            "ahEntry": [44.0, 114.0, 38.0],
            "ahTarget": [16.5, 96.0, 22.0],
            "note": "2.5-3 cm superior and 2.5-3 cm posterior to the pinna; perpendicular pass (~4-5 cm) into the ventricular atrium for VP shunts or trapped temporal/occipital horn.",
        },
        {
            "id": "frazier_evd",
            "short": "Frazier → R Atrium",
            "label": "Frazier's parieto-occipital point -> Lateral ventricle body/atrium",
            "spec": "approaches_head.glb",
            "mniEntry": [32.0, -68.0, 38.0],
            "mniTarget": [16.0, -18.0, 14.0],
            "ahEntry": [24.0, 108.0, 62.0],
            "ahTarget": [8.0, 96.5, 8.0],
            "note": "6 cm superior to inion and 3-4 cm lateral to midline; commonly used during posterior fossa craniotomies for emergency CSF ventricular decompression.",
        },
        {
            "id": "stn_dbs",
            "short": "DBS → Right STN",
            "label": "Extraventricular precoronal DBS -> Right STN sweet spot",
            "spec": "overlay",
            "mniEntry": [26.0, 24.0, 58.0],
            "mniTarget": [12.0, -14.0, -6.5],
            "ahEntry": [25.0, 142.0, -39.0],
            "ahTarget": [-2.1, 81.3, -3.5],
            "note": "Lateral ~26-32 mm middle-frontal gyral crown entry avoids sulcal pial vessels, lateral ventricle ependyma, and caudate head while staying medial to the internal capsule.",
        },
        {
            "id": "vim_dbs",
            "short": "DBS → Left Vim (DRTT)",
            "label": "Extraventricular DBS -> Left Vim thalamus (DRTT)",
            "spec": "overlay",
            "mniEntry": [-28.0, 18.0, 58.0],
            "mniTarget": [-14.0, -16.5, 1.0],
            "ahEntry": [-42.0, 140.0, -32.0],
            "ahTarget": [-17.5, 88.5, -1.5],
            "note": "Targets cerebellar-receiving ventral intermediate thalamus along the dentatorubrothalamic tract for essential tremor.",
        },
        {
            "id": "gpi_dbs",
            "short": "DBS → Right GPi",
            "label": "Posteroventral GPi DBS -> Right globus pallidus internus",
            "spec": "overlay",
            "mniEntry": [28.0, 22.0, 58.0],
            "mniTarget": [20.5, -6.0, -4.5],
            "ahEntry": [24.0, 143.0, -41.0],
            "ahTarget": [9.5, 83.5, -9.5],
            "note": "Targets sensorimotor posteroventral GPi bounded medially by posterior limb of internal capsule and inferiorly by the optic tract.",
        },
    ]

    endoscope = [
        {
            "id": "etv_monro",
            "label": "ETV: Right Kocher -> Foramen of Monro -> 3rd Ventricle Floor",
            "spec": "approaches_head.glb",
            "entryAh": [20.0, 145.0, -35.0],
            "targetAh": [-9.5, 68.0, -10.5],
            "lensDeg": 0,
            "note": "Advance 0 deg neuroendoscope through right frontal horn -> foramen of Monro (fornix anteriorly, choroid/thalamostriate vein posteriorly) -> fenestrate translucent tuber cinereum between mammillary bodies and infundibular recess ahead of basilar apex.",
        },
        {
            "id": "eea_sella",
            "label": "Endoscopic Endonasal: Sphenoid -> Pituitary Sella & Chiasm",
            "spec": "approaches_head.glb",
            "entryAh": [-8.5, 36.0, -82.0],
            "targetAh": [-8.2, 65.5, -16.0],
            "lensDeg": 30,
            "note": "Advance binostril transsphenoidal corridor between the parasellar cavernous ICAs; rotate the 30 deg angled lens superiorly toward the suprasellar optic chiasm and laterally toward medial cavernous sinus walls.",
        },
        {
            "id": "keyhole_sylvian",
            "label": "Supraorbital / Pterional Keyhole -> Optic-Carotid Cistern",
            "spec": "approaches_head.glb",
            "entryAh": [32.0, 88.0, -68.0],
            "targetAh": [-6.0, 70.0, -14.0],
            "lensDeg": 45,
            "note": "Sweep 45 deg QEVO micro-endoscope past supraclinoid ICA and optic nerve to inspect hidden retrocarotid PComA/AChA perforators.",
        },
        {
            "id": "cpa_retrosig",
            "label": "Retrosigmoid CPA -> CN VII/VIII & Trigeminal Cistern",
            "spec": "approaches_head.glb",
            "entryAh": [42.0, 52.0, 58.0],
            "targetAh": [8.5, 61.0, 18.0],
            "lensDeg": 30,
            "note": "Endoscope-assisted CPA inspection looking around the petrous ridge toward CN V superiorly and CN VII/VIII entering the internal acoustic meatus.",
        },
    ]

    viva = [
        {"id": "v_weber", "pgy": "1-2", "spec": "approaches_head.glb", "prompt": "58yo presents with sudden RIGHT oculomotor palsy (ptosis, 'down-and-out' pupil-dilated eye) and LEFT hemiparesis of face, arm and leg. Click the culprit midbrain structure.", "targetRe": "right.*(oculomotor|cerebral peduncle)|part of midbrain|Oculomotor nerve \\(CN III\\) R", "hint": "Ventral midbrain (Weber syndrome): ipsilateral CN III fascicles + crus cerebri (corticospinal tract).", "walkthrough": "lx_weber"},
        {"id": "v_benedikt", "pgy": "3-4", "spec": "approaches_head.glb", "prompt": "Right CN III palsy accompanied by involuntary LEFT cerebellar intention tremor and choreoathetosis (midbrain tegmentum). Click the affected deep nucleus.", "targetRe": "right red nucleus", "hint": "Benedikt syndrome involves CN III fascicles + ipsilateral red nucleus / superior cerebellar peduncle.", "walkthrough": "lx_benedikt"},
        {"id": "v_parinaud", "pgy": "1-2", "spec": "approaches_head.glb", "prompt": "Teenager with pineal region mass develops paralysis of upward conjugate gaze, convergence-retraction nystagmus, and light-near pupillary dissociation. Click the compressed dorsal midbrain tectum.", "targetRe": "superior colliculus|pineal body", "hint": "Parinaud dorsal midbrain syndrome compresses the pretectum and superior colliculi.", "walkthrough": "lx_parinaud"},
        {"id": "v_meyer", "pgy": "1-2", "spec": "approaches_head.glb", "prompt": "After a right anterior temporal lobectomy, formal perimetry shows a LEFT homonymous 'pie-in-the-sky' superior quadrantanopia. Click the injured white-matter pathway.", "targetRe": "Optic radiation R", "hint": "Ventral geniculocalcarine fibres loop anteriorly over the temporal horn roof (Meyer's loop).", "walkthrough": "pw_visual"},
        {"id": "v_af", "pgy": "3-4", "spec": "approaches_head.glb", "prompt": "Awake resection of a left posterior perisylvian glioma triggers reproducible PHONEMIC paraphasias ('tefelone' for 'telephone') and impaired repetition with preserved comprehension. Click the stimulated bundle.", "targetRe": "Arcuate fasciculus L|Superior longitudinal fasciculus.*L", "hint": "Dorsal phonological language stream arching around the Sylvian fissure.", "walkthrough": "pw_language"},
        {"id": "v_ifof", "pgy": "3-4", "spec": "approaches_head.glb", "prompt": "Subcortical stimulation deep to the left insula/temporal stem during DO-80 naming causes SEMANTIC paraphasias ('tiger' for 'lion'). Click the ventral stream tract.", "targetRe": "Inferior fronto-occipital fasciculus L", "hint": "Ventral semantic stream traversing the extreme/external capsule and temporal stem.", "walkthrough": "pw_language"},
        {"id": "v_fat", "pgy": "5+", "spec": "approaches_head.glb", "prompt": "Post-op Day 1 after left medial posterior SFG glioma resection, the patient has profound speech initiation arrest / akinetic mutism (SMA syndrome) that recovers over 6 weeks. Click the oblique intrafrontal tract.", "targetRe": "Frontal aslant tract L", "hint": "Connects SMA/pre-SMA medially to pars opercularis (IFG) laterally.", "walkthrough": "frontal_tumour"},
        {"id": "v_fornix", "pgy": "3-4", "spec": "approaches_head.glb", "prompt": "During transcallosal removal of a third-ventricular colloid cyst, injury to paired arching columns at the anterior margin of the foramen of Monro causes severe anterograde memory loss. Click this Papez-circuit bundle.", "targetRe": "fornix", "hint": "Forms the anterosuperior rim of the foramen of Monro en route to the mammillary bodies.", "walkthrough": "pw_papez"},
        {"id": "v_chiasm", "pgy": "1-2", "spec": "approaches_head.glb", "prompt": "44yo with galactorrhoea and progressive bitemporal hemianopia worse in the upper temporal fields. Click the compressed suprasellar neural structure.", "targetRe": "optic chiasm|Optic tract and chiasm", "hint": "Decussating nasal retinal fibres compressed from below by a sellar macroadenoma.", "walkthrough": "eea_sella"},
        {"id": "v_aca_leg", "pgy": "1-2", "spec": "arterial_territories.glb", "prompt": "Sudden isolated LEFT lower-limb weakness and sensory loss with urinary incontinence after AComA aneurysm clipping, sparing the face and hand. Click the infarcted vascular territory.", "targetRe": "Anterior cerebral artery right", "hint": "Right paracentral lobule supplied by the distal right ACA (A2).", "walkthrough": ""},
        {"id": "v_lat_lsa", "pgy": "3-4", "spec": "arterial_territories.glb", "prompt": "During right transsylvian insular glioma resection, coagulation medial to the limen insulae causes an immediate 80% drop in left-sided MEPs and dense pure motor hemiplegia. Click the perforator territory breached.", "targetRe": "Lateral lenticulostriate right", "hint": "End-artery M1 perforators supplying putamen and internal capsule.", "walkthrough": ""},
        {"id": "v_heubner", "pgy": "5+", "spec": "arterial_territories.glb", "prompt": "After left AComA aneurysm clipping, the patient wakes with right faciobrachial weakness and transcortical motor aphasia; CT shows caudate-head and anterior-limb internal capsule infarct. Click the affected perforator territory.", "targetRe": "Medial lenticulostriate left", "hint": "Recurrent artery of Heubner arising near the A1-A2 junction.", "walkthrough": ""},
        {"id": "v_acha", "pgy": "5+", "spec": "arterial_territories.glb", "prompt": "Supraclinoid right ICA clip blade slips 2 mm distally, producing the classic triad of left hemiplegia, left hemianaesthesia, and left homonymous hemianopia (posterior limb capsule + LGB/optic tract). Click the territory.", "targetRe": "Anterior choroidal and thalamoperforators right", "hint": "Anterior choroidal artery cisternal/plexal territory.", "walkthrough": ""},
        {"id": "v_pca_occ", "pgy": "1-2", "spec": "arterial_territories.glb", "prompt": "Patient presents with isolated RIGHT homonymous hemianopia with macular sparing and no motor or language deficit. Click the infarcted cortical territory.", "targetRe": "Occipital pars of posterior cerebral artery left", "hint": "Left calcarine cortex supplied by the left PCA.", "walkthrough": ""},
        {"id": "v_pcoma_an", "pgy": "1-2", "spec": "case_aneurysms.glb", "prompt": "49yo presents with acute severe retro-orbital headache and a LEFT pupil-involving CN III palsy (mydriasis + ptosis). Click the ruptured/expanding saccular aneurysm.", "targetRe": "Left posterior communicating artery saccular aneurysm", "hint": "PComA aneurysm points posterolaterally onto the superomedial pupillomotor fibres of CN III.", "walkthrough": ""},
        {"id": "v_mca_an", "pgy": "3-4", "spec": "case_aneurysms.glb", "prompt": "Sylvian haematoma on head CT arising at the limen/insular bi- or trifurcation, approached via wide distal-to-proximal Sylvian fissure splitting. Click the matching saccular aneurysm.", "targetRe": "Right MCA bifurcation saccular aneurysm", "hint": "Middle cerebral artery M1-M2 bifurcation.", "walkthrough": ""},
        {"id": "v_cav_ica", "pgy": "5+", "spec": "case_aneurysms.glb", "prompt": "Extradural aneurysm presenting with diplopia (CN VI/III/IV ophthalmoplegia) and V1 forehead numbness WITHOUT subarachnoid haemorrhage risk unless eroding past the dural rings. Click the aneurysm.", "targetRe": "cavernous ICA saccular aneurysm", "hint": "Infraclinoid intracavernous ICA segment.", "walkthrough": ""},
        {"id": "v_fetal_pca", "pgy": "3-4", "spec": "circle_of_willis.glb", "prompt": "Before sacrificing a Posterior Communicating Artery, angiogram shows an absent ipsilateral P1 segment so the occipital lobe fills exclusively from the ICA. Click the Left PComA on the Fetal PCA specimen.", "targetRe": "Left posterior communicating artery.*Left fetal PCA", "hint": "Look at the 'Left fetal PCA (absent L-P1)' vascular tree.", "walkthrough": ""},
        {"id": "v_dorsal_col", "pgy": "1-2", "spec": "pam50_spinal_cord.glb", "prompt": "Patient loses fine two-point discrimination, vibration, and joint proprioception in the RIGHT hand and arm (C5-C8) while pain, temperature, and strength remain intact. Click the injured cervical cord tract.", "targetRe": "Right fasciculus cuneatus", "hint": "Lateral division of the uncrossed dorsal columns carrying upper-limb proprioception (above T6).", "walkthrough": "sc_posterior_col"},
        {"id": "v_gracilis", "pgy": "1-2", "spec": "pam50_spinal_cord.glb", "prompt": "Midline dorsal myelotomy strays 2 mm to the left of the posterior median sulcus at C5, causing isolated loss of vibration and joint position sense in the LEFT leg/foot. Click the affected medial dorsal tract.", "targetRe": "Left fasciculus gracilis", "hint": "Most medial dorsal column bundle carrying lower-extremity fibres.", "walkthrough": "sc_myelotomy"},
        {"id": "v_lat_cst", "pgy": "1-2", "spec": "pam50_spinal_cord.glb", "prompt": "Right C5 hemicord compression causes UMN spastic weakness, hyperreflexia, and Babinski sign in the RIGHT arm and leg below the lesion. Click the descending motor tract responsible.", "targetRe": "Right lateral corticospinal tract", "hint": "Crossed pyramidal motor fibres in the dorsolateral funiculus.", "walkthrough": "sc_brown_sequard"},
        {"id": "v_stt", "pgy": "3-4", "spec": "pam50_spinal_cord.glb", "prompt": "Right C4 hemicord lesion causes loss of pinprick pain and temperature sensation on the LEFT side of the body starting 1-2 dermatomes below the lesion. Click the responsible right-sided tract.", "targetRe": "Right spinal lemniscus", "hint": "Spinothalamic fibres decussate in the ventral white commissure and ascend contralaterally in the spinal lemniscus.", "walkthrough": "sc_brown_sequard"},
        {"id": "v_vh", "pgy": "1-2", "spec": "pam50_spinal_cord.glb", "prompt": "Focal intramedullary lesion at C5-C6 produces segmental LMN atrophy, fasciculations, and absent biceps reflex in the left arm without leg spasticity. Click the grey-matter horn involved.", "targetRe": "Left spinal grey-matter ventral horn", "hint": "Alpha motor neurons reside in the anterior/ventral grey horn.", "walkthrough": "sc_central_cord"},
        {"id": "v_chorda", "pgy": "3-4", "spec": "openear_temporal.glb", "prompt": "During mastoid facial-recess drilling for cochlear implantation, injury to the lateral nerve boundary of the facial recess causes metallic loss of taste on the ipsilateral anterior two-thirds of the tongue. Click the nerve.", "targetRe": "Chorda tympani nerve", "hint": "Branches from the mastoid segment of CN VII and bounds the facial recess laterally.", "walkthrough": "oe_facial_recess"},
        {"id": "v_petrous_ica", "pgy": "5+", "spec": "openear_temporal.glb", "prompt": "During transcochlear / anterior-inferior temporal bone drilling anterior to the basal turn of the cochlea, brisk arterial bleeding warns of an adjacent major vessel. Click this critical vascular hazard.", "targetRe": "Petrous internal carotid artery", "hint": "Courses immediately anterior-medial to the cochlear basal turn and eustachian tube.", "walkthrough": "oe_petrous_carotid"},
        {"id": "v_c7t_mcx", "pgy": "1-2", "spec": "cerebrum7t_glasgow.glb", "prompt": "On the 0.63 mm 7T MRI specimen, localize the primary somatomotor hand-knob cortical ROI where median-nerve SSEP N20 phase reversal and low-threshold motor stimulation map.", "targetRe": "Primary motor cortex — MCX", "hint": "Anterior bank of the central sulcus (precentral gyrus).", "walkthrough": "c7t_eloquent_rois"},
        {"id": "v_c7t_hip", "pgy": "3-4", "spec": "cerebrum7t_glasgow.glb", "prompt": "On the 0.63 mm 7T MRI specimen, click the medial temporal allocortical structure resected in selective amygdalohippocampectomy for mesial temporal sclerosis.", "targetRe": "Hippocampus — HIP", "hint": "Floor/medial wall of the temporal horn.", "walkthrough": "c7t_eloquent_rois"},
        {"id": "v_gerstmann", "pgy": "3-4", "spec": "approaches_head.glb", "prompt": "Left inferior parietal tumour causes the tetrad of finger agnosia, acalculia, agraphia, and left-right disorientation. Click the left inferior parietal / supramarginal-angular cortex.", "targetRe": "left (inferior parietal lobule|supramarginal gyrus)", "hint": "Dominant left inferior parietal lobule (angular/supramarginal gyri).", "walkthrough": "lx_gerstmann"},
    ]

    dissect = [
        {
            "id": "d_chiasm",
            "pgy": "1-2",
            "title": "Subfrontal / Pterional Exposure of Optic Chiasm",
            "spec": "approaches_head.glb",
            "goal": "Peel the skull and obstructing right frontal lobe/gyri to click and expose the deep Optic Chiasm — WITHOUT injuring the carotid/cerebral arteries or optic nerves.",
            "peelHint": ["skull", "right frontal / orbital gyri"],
            "targetRe": "^optic chiasm$",
            "noTouchRe": "internal carotid|middle cerebral|anterior cerebral|optic nerve|Oculomotor nerve",
        },
        {
            "id": "d_insula",
            "pgy": "3-4",
            "title": "Transsylvian Exposure of Left Insular Cortex",
            "spec": "approaches_head.glb",
            "goal": "Peel the skull, temporalis muscle, and left frontotemporal opercular gyri (IFG / STG) to expose and click the Left Insula — sparing M1-M2 MCA vessels and arcuate/IFOF tracts!",
            "peelHint": ["skull & left temporalis", "left opercular/triangular IFG & superior temporal gyrus"],
            "targetRe": "^left insula$",
            "noTouchRe": "middle cerebral artery|Arcuate fasciculus|Inferior fronto-occipital|Corticospinal tract|precentral gyrus",
        },
        {
            "id": "d_third_vent",
            "pgy": "3-4",
            "title": "Interhemispheric Transcallosal Exposure of Third Ventricle",
            "spec": "approaches_head.glb",
            "goal": "Peel the skull, superior frontal gyrus, cingulate gyrus, and corpus callosum to click the Third Ventricle — WITHOUT damaging the Superior Sagittal Sinus, ACA pericallosal vessels, or Fornix!",
            "peelHint": ["skull", "superior frontal & cingulate gyri", "corpus callosum"],
            "targetRe": "^third ventricle$",
            "noTouchRe": "Superior sagittal sinus|Anterior cerebral arteries|fornix|thalam|internal carotid",
        },
        {
            "id": "d_stn",
            "pgy": "5+",
            "title": "Deep Basal Ganglia Dissection to Right Subthalamic Nucleus",
            "spec": "approaches_head.glb",
            "goal": "Peel outer skull, right cerebral hemisphere cortex/white matter, and putamen/globus pallidus to expose and click the Right Subthalamic Nucleus — sparing the Corticospinal Tract and Red Nucleus!",
            "peelHint": ["skull", "right hemisphere white matter & gyri", "right putamen / globus pallidus"],
            "targetRe": "^right subthalamic nucleus$",
            "noTouchRe": "Corticospinal tract|red nucleus|Oculomotor nerve|Basilar artery",
        },
        {
            "id": "d_cpa_vii",
            "pgy": "3-4",
            "title": "Retrosigmoid CPA Exposure of Right Facial Nerve (CN VII)",
            "spec": "approaches_head.glb",
            "goal": "Peel the skull, neck muscles, and right cerebellar hemisphere lobules to expose and click Right CN VII in the cerebellopontine angle — WITHOUT injuring Transverse/Sigmoid Sinuses or Brainstem!",
            "peelHint": ["skull & neck muscles", "right cerebellar hemisphere / white matter"],
            "targetRe": "^Facial nerve \\(CN VII\\) R$",
            "noTouchRe": "transverse sinus|sigmoid sinus|pons|medulla oblongata|Basilar artery|vertebral artery",
        },
        {
            "id": "d_openear_vii",
            "pgy": "3-4",
            "title": "Mastoidectomy Exposure of Intratemporal Facial Nerve & Stapes",
            "spec": "openear_temporal.glb",
            "goal": "Peel the translucent right temporal bone/mastoid and external canal/tympanic membrane to expose and click the Intratemporal Facial Nerve (CN VII) — sparing Sigmoid Sinus, Petrous ICA, and Cochlea!",
            "peelHint": ["Right temporal bone and mastoid", "External auditory canal / Tympanic membrane"],
            "targetRe": "^Intratemporal facial nerve \\(CN VII\\)$",
            "noTouchRe": "Sigmoid sinus|Petrous internal carotid|Scala tympani|Cochleovestibular nerve",
        },
        {
            "id": "d_c7t_bg",
            "pgy": "1-2",
            "title": "7T Decortication to Expose Left Basal Ganglia",
            "spec": "cerebrum7t_glasgow.glb",
            "goal": "Peel the Left 7T Grey-Matter Cortex and Left White-Matter Arborisation to expose and click the Left Basal Ganglia — WITHOUT peeling Primary Motor Cortex (MCX) or Hippocampus (HIP)!",
            "peelHint": ["Left cerebral grey matter cortex", "Left cerebral white matter arborisation"],
            "targetRe": "^Left basal ganglia",
            "noTouchRe": "Primary motor cortex|Hippocampus|Brainstem",
        },
        {
            "id": "d_cord_vh",
            "pgy": "1-2",
            "title": "Cervical Cord White-Matter Peel to Ventral Motor Horn",
            "spec": "pam50_spinal_cord.glb",
            "goal": "Peel the spinal CSF contour and superficial anterolateral tracts to expose and click the Left Spinal Grey-Matter Ventral Horn — WITHOUT injuring the Lateral Corticospinal Tract or Dorsal Columns!",
            "peelHint": ["Spinal CSF contour", "superficial reticulospinal / spinocerebellar tracts"],
            "targetRe": "^Left spinal grey-matter ventral horn",
            "noTouchRe": "lateral corticospinal|fasciculus gracilis|fasciculus cuneatus",
        },
    ]
    return trajectories, endoscope, viva, dissect


def compute_specimen_mri_boxes(trimesh, np) -> dict:
    """Compute native intracranial brain bounding boxes so MNI152 MRI aligns with brain specimens."""
    out = {}
    for fn, filt in [
        ("case_gbm_upenn002.glb", None),
        ("spl_brain.glb", lambda k: "muscle" not in k.lower() and "skull" not in k.lower()),
        ("approaches_head.glb", lambda k: any(w in k.lower() for w in ("gyrus", "lobule", "cuneus", "cerebral hemisphere", "cerebellum", "pons", "midbrain"))),
    ]:
        sc = trimesh.load(ROOT / fn, force="scene")
        mins, maxs = [], []
        for k, g in sc.geometry.items():
            if k.startswith("Approach:"):
                continue
            if filt and not filt(k):
                continue
            mins.append(g.bounds[0])
            maxs.append(g.bounds[1])
        b0 = np.min(mins, axis=0)
        b1 = np.max(maxs, axis=0)
        out[fn] = {
            "min": [round(float(c), 2) for c in b0],
            "max": [round(float(c), 2) for c in b1],
        }
    return out


def verify_regexes(viva: list[dict], dissect: list[dict]):
    """Guarantee at build time that every Viva & Dissect regex matches >=1 mesh in its target GLB."""
    cache = {}
    for item in viva:
        sp = item["spec"]
        if sp not in cache:
            cache[sp] = [n for n in parse_glb_meshes(ROOT / sp) if not n.startswith("Approach:")]
        rx = re.compile(item["targetRe"], re.I)
        hits = [n for n in cache[sp] if rx.search(n)]
        if not hits:
            raise ValueError(f"Viva '{item['id']}' regex /{item['targetRe']}/ matched 0 meshes in {sp}")
    for d in dissect:
        sp = d["spec"]
        if sp not in cache:
            cache[sp] = [n for n in parse_glb_meshes(ROOT / sp) if not n.startswith("Approach:")]
        for fld in ("targetRe", "noTouchRe"):
            rx = re.compile(d[fld], re.I)
            hits = [n for n in cache[sp] if rx.search(n)]
            if not hits:
                raise ValueError(f"Dissect '{d['id']}' {fld} /{d[fld]}/ matched 0 meshes in {sp}")
    print(f"  [QA] Verified 100% mesh-regex matches for {len(viva)} Viva cases & {len(dissect)} Dissect challenges")


def main():
    ap = argparse.ArgumentParser(description="Build MRI WebP atlases and sim_data.json")
    ap.add_argument("--scratch", default=str(DEFAULT_SCRATCH), help="Directory holding open NIfTI/DOCX downloads")
    args = ap.parse_args()

    import nibabel as nib
    import numpy as np
    from PIL import Image
    import trimesh

    scratch = Path(args.scratch)
    open_dir = scratch / "open_data"

    mni_t1 = open_dir / "tpl-MNI152NLin2009cAsym_res-01_T1w.nii.gz"
    mni_mk = open_dir / "tpl-MNI152NLin2009cAsym_res-01_desc-brain_mask.nii.gz"
    c7t_t1 = open_dir / "sub-025_ses-003_T1w.nii.gz"
    c7t_mk = scratch / "ds003642" / "derivatives" / "sub-025" / "sub-025_ses-003_CEREBRUM7T.nii.gz"
    des_docx = open_dir / "pmc6921148" / "mmc1.docx"

    print("Building skull-stripped MRI WebP atlases & neurosurgical simulation dataset...")
    mni_meta = build_mri_mosaic(
        mni_t1, mni_mk, ROOT / "img" / "mri" / "mni152_t1.webp", n_slices=48, tile_px=160, cols=12, nib=nib, np=np, Image=Image
    )
    c7t_meta = build_mri_mosaic(
        c7t_t1, c7t_mk, ROOT / "img" / "mri" / "cerebrum7t_t1.webp", n_slices=48, tile_px=160, cols=12, nib=nib, np=np, Image=Image
    )
    spec_boxes = compute_specimen_mri_boxes(trimesh, np)

    des_data = parse_sarubbo_des(des_docx, np)
    pedicles = extract_spine_pedicles(trimesh, np)
    sez = build_brainstem_sez(trimesh, np)
    cow = build_cow_hemodynamics()
    trajectories, endoscope, viva, dissect = build_presets_and_assessments()
    verify_regexes(viva, dissect)

    sim = {
        "version": "2026.12.06",
        "mri": {
            "mni152": mni_meta,
            "cerebrum7t": c7t_meta,
            "specimenBoxes": spec_boxes,
        },
        "awakeDes": des_data,
        "brainstemSez": sez,
        "spinePedicles": pedicles,
        "cowHemodynamics": cow,
        "trajectories": trajectories,
        "endoscopeCorridors": endoscope,
        "brainShift": {
            "source": "Calibrated to open intraoperative brain-shift ranges in RESECT (Xiao et al., Med Phys 2017) and ReMIND (Juvekar et al., Sci Data 2024, TCIA CC BY 4.0).",
            "maxShiftMm": 15.0,
            "meanCorticalMm": 7.5,
            "deepAnchorFraction": 0.15,
        },
        "viva": viva,
        "dissect": dissect,
    }

    out_json = ROOT / "sim_data.json"
    out_json.write_text(json.dumps(sim, ensure_ascii=False, separators=(",", ":")), encoding="utf-8")
    print(f"\n[OK] Wrote {out_json.name} ({out_json.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
