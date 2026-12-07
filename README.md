# Advanced 3D Surgical Anatomy Atlas — Brain & Spine

Created and compiled by **Prajwal Ghimire**

An interactive, browser-based 3D atlas of craniospinal anatomy and neuro-oncological
pathology, built for neurosurgical teaching. Structures are clickable and labelled with
anatomy notes, operative approaches and pitfalls, and pointers to standard reference texts.

> **Educational use only.** This is a teaching aid built from open, de-identified datasets.
> It is not a medical device, is not patient-specific, and must not be used for diagnosis,
> operative planning or navigation. Craniotomy footprints and entry points are schematic
> approximations, not templates.

## What's in it

**Anatomy**

- **Craniospinal specimen** (embedded — works offline): cerebrum, diencephalon, midbrain,
  pons, medulla, cerebellum, spinal cord, C1–C7, occipital bone, vertebral arteries.
- **SPL-PNL brain**: 327 expert-segmented MRI structures, down to individual gyri
  (the atlas's outer skin surface is removed; head and neck muscles start hidden).
- **7T MRI brain & eloquent ROIs (`cerebrum7t_glasgow.glb`, 0.63 mm isotropic)**: CEREBRUM-7T
  out-of-the-scanner 7T MP2RAGE 6-class volumetric segmentation (hemispherically split grey-matter
  cortex, white-matter arborisation, and basal ganglia, plus ventricles, cerebellum and brainstem)
  co-registered with five 5-slice expert manual 7T eloquent ROI validation slabs (`MCX`, `EAC`,
  `EVC`, `HVC`, `HIP`) from OpenNeuro `ds003642` (CC0), plus two guided 7T walkthroughs.
- **FOCUS 100 µm Human Subcortex & Pathways (`focus_subcortex.glb`, 0.1 mm 7T)**: Friedrich & Horn (2026) subcortical human brain atlas resolving 317 clickable structures (163 basal ganglia, 27-per-side thalamic, brainstem, cranial-nerve & limbic nuclei/laminae + 154 subcortical white-matter micro-pathways in 1:1 MNI152 space) with 11 functional zone presets, 4 circuit walkthroughs, and 3 DBS trajectories (MGB Open Access License 1.0, non-commercial educational/research use).
- **SPL Head & Neck CT**: skull, mandible, cervical spine, ribs, neck muscles, cartilage,
  glands, and vessels (carotids, vertebrals, subclavians, jugulars) — plus six schematic
  **craniotomy footprints** projected onto the skull surface (pterional, retrosigmoid,
  midline suboccipital, far-lateral/transcondylar, frontal Kocher flap, subtemporal).
- **Temporal bone & otic capsule (OpenEar, 125 µm CBCT + histology)**: translucent right temporal
  bone & mastoid enclosing the intratemporal facial nerve (CN VII), chorda tympani, cochleovestibular
  nerve (CN VIII), malleus, incus, stapes, tympanic & round window membranes, scala tympani, scala
  vestibuli & semicircular canals, petrous internal carotid artery, and sigmoid sinus — plus 3 guided
  lateral skull-base microanatomy walkthroughs (facial recess, translabyrinthine corridor, petrous ICA triad).
- **Circle of Willis & variants (TopCoW)**: four real 13-vessel angiographic Circle of Willis trees
  compared side by side (complete balanced ring, aplastic left A1, unilateral fetal-type PCA, and
  triplicated ACA / median callosal 3rd-A2).
- **Spinal cord & white-matter tracts (PAM50)**: C3–C7 cervical enlargement with 30 bilateral
  ascending/descending white-matter tracts (fasciculus gracilis, fasciculus cuneatus, lateral & ventral
  corticospinal, spinothalamic/spinal lemniscus, spinocerebellar, rubrospinal, reticulospinal, vestibulospinal,
  tectospinal, MLF), ventral/intermediate/dorsal grey horns, dorsal nerve rootlets and CSF contour — paired
  with 5 guided spinal cord syndrome & safe-entry myelotomy walkthroughs.
- **Co-registered MNI overlay (16 toggleable layers)**: translucent brain shell with **FOCUS 100 µm Subcortical Nuclei (`focus_nuclei_mni.glb`) & Pathways (`focus_tracts_mni.glb`)**, the HCP-1065 population tractography atlas
  (87 bundles in two layers), the original 20 JHU tracts, **VENAT 7T cerebral venous system** (7 venous
  territories), **55 subcortical, brainstem & deep cerebellar nuclei** (CIT168 700 µm + Harvard AAN v2.0 +
  Levinson–Bari NTS + SUIT deep cerebellar nuclei), **SUIT cerebellar lobules I–X**, arterial
  territories, HCP-MMP parcellation, Jülich cytoarchitecture, schematic ventricular
  entry points (Kocher, Keen, Frazier, Dandy), **24 empirical Awake DES functional mapping hubs**
  (Sarubbo et al. 2020, `PMC6921148`, CC BY 4.0), **12 brainstem safe-entry & no-touch hazard markers**
  (Cavalcanti / Yagmurlu), and schematic **DBS & stereotactic targets**
  (AC, PC, AC–PC intercommissural line, and bilateral STN, GPi, Vim, ANT, CM-Pf, NAcc),
  each independently toggleable.

**Skull and craniometric keypoints**

- **Skull bones specimen** (BodyParts3D): 20 individually coloured cranial and facial bones with
  suture bands (coronal, sagittal, lambdoid, squamous, sphenoparietal, sphenofrontal,
  sphenosquamosal, occipitomastoid, frontozygomatic, frontonasal) computed from where the bones meet.
- **17 craniometric keypoints** computed from bone junctions: bregma, lambda, nasion, glabella, inion,
  opisthion, basion, and pterion, asterion, frontozygomatic suture, MacCarty keyhole (placed by the
  classic 1 cm rule) and mastoid tip on each side.
- **Cortical surface projections** on the approaches specimen: superior and inferior Rolandic points
  and anterior and posterior Sylvian points on both sides, computed from that model's gyri.

**Learning & surgical-inspection tools**:
- *5-Workspace Mode Switcher & Global Command Palette (`Alt+1..5` · `Ctrl+K` / `Cmd+K`)*: persistent workspace modes (`Anatomy`, `Approaches`, `Pathology & OR`, `Simulation`, `Exam Mock`) with context rail panels and fuzzy global jump search across specimens, 11 FOCUS zones, 87 walkthroughs, Simulation/Exam stations, and live 3D structures.
- *Smart depth picking & click-through cycling*: clicks pass automatically through translucent outer context/skull shells to select internal tracts, vessels and tumours; clicking the same spot repeatedly cycles deeper through overlapping anatomy (`Layer 1 of N`).
- *Virtual structure peeling (`Hide`)*: hide individual obstructing bones, lobes or tumour compartments (`H` key or `Hide` button) and restore all hidden structures with one click.
- *X-Ray mode (`X`)*: renders cortex, bone and soft tissue translucent so vascular trees, CSF ventricles, tracts and lesions stand out in 3D space.
- *3D Surgical Caliper (`Measure` / `M`)*: point-to-point 3D distance (`mm`) with stereotactic `ΔR/L`, `ΔA/P`, `ΔS/I` offsets (approximate atlas scale — educational only), plus a live zoom-aware `mm` scale bar and clickable 3D **Anatomical Orientation Compass** (`R / L / A / P / S / I`).
- *Tumour OR Studio (`Tumour OR` / `O`)*: interactive 4-tab neuro-oncological craniotomy companion paired directly with the 3D scene — (1) Taylor–Haughton Nasion–Inion Rolandic arc calculator + MRI central-sulcus sign explorer, (2) interactive 3D Mayfield 3-pin skull clamp placement checker (evaluating frontal sinus, thin squamous temporal bone, mastoid/sinus, SSS, vertex slip, flap collision, and cross-cranial opposition directly on 3D skull specimens) + registration sequence drill, (3) 6-tract white-matter 3D explorer + live DTI FA threshold sensitivity slider & QA checklist, and (4) live 3D `White Light` ↔ `Blue-Violet 405 nm (5-ALA)` fluorescence simulator, tumour margin guide, and intraoperative haemostasis matrix.
- *Sim Lab (`Sim Lab` / `S`)*: 5-tab interactive operative & functional simulation suite — (1) **OR Scope**: 7 surgical table head-position transforms (`Pterional`, `Temporal`, `Park-Bench`, `Prone Concord`, `Interhemispheric`, `Endonasal`) rotating the 3D specimen and orientation compass, plus a live 60 FPS circular **Virtual Neuroendoscope** (`0°`, `30°`, `45°` QEVO optics, `0–360°` rotary collar, corridor depth slider, and custom 2-click `Entry → Target`); (2) **Trajectory**: **9 cranial EVD/biopsy/DBS trajectories** (including 100 µm FOCUS STN, GPi & VIM/DRTT passes) with multi-ray clearance engine (`mm` distance to veins, arteries, sulcal banks & eloquent tracts) and CT-derived `T7–L5` **Spine Pedicle Screw** simulator with Gertzbein–Robbins breach grading; (3) **Brainstem SEZ**: 11 clickable 3D brainstem safe entry zones + no-touch Facial Colliculus hazard; (4) **Awake DES**: interactive 3D bipolar stimulation probe (`1–8 mA`) querying **1,820 empirical MNI stimulation sites** (Sarubbo et al. 2020, `PMC6921148`) paired with a live animated IONM oscilloscope (MEP, SSEP N20/P20 phase reversal, CN VII EMG); and (5) **CoW & Shift**: physics-based Hagen–Poiseuille Circle of Willis collateral & Yasargil clip solver across 5 anatomical variants + `0–15 mm` 3D gravity **Brain Shift** deformation with static pre-op navigation ghost contours.
- *Tri-Planar MRI & B-Mode iUS (`2` key)*: `#secPanel` switches seamlessly between **2D** anatomical mesh contours, synchronized **Tri-MRI** (`Axial + Coronal + Sagittal` **`0.1 mm` FOCUS 7T** `img/mri/focus7t_subcortex.webp`, skull-stripped `0.63 mm` CEREBRUM-7T & `1 mm` ICBM152 T1w mosaics with bidirectional 2D↔3D stereotactic crosshair sync and live `Vol:` volume switcher: `Auto`, `0.1mm 7T`, `1mm MNI`, `0.63mm 7T`), and sector-fan **B-Mode Intraoperative Ultrasound (`iUS`)**.
- *FRCS / Board Exam Mock Center (`Q`)*, *Instant search (`/` / `Ctrl+K`)* & *Labels* (`L`): timed (`60s/Q`) or untimed `10 / 20 / 30`-question mixed exam blocks alongside *3D Find*, *3D Name*, **36** *Clinical & Subcortex/DBS Viva* vignettes, **11** *Dissect OSCE* challenges, and inline *Rhoton Cadaveric Spotter*, with PGY filtering, `localStorage` spaced repetition, 5-domain score breakdown, missed-item review, and session history; plus *Share* (`U` — zero-backend `#state=` scene permalinks), cross-linked *Related guides in this atlas* chips, one-click *Open-access reference search* links (`Radiopaedia` + `PubMed Central`) on structure cards, PNG *Snapshot* export, *3D* red-cyan anaglyph stereo, and *VR* on WebXR headsets.
- Approach cards cite verified open-access primary literature (`StatPearls` / `PMC` / `Nature Communications`), include *Watch and learn* links across 17 curated free surgical and neuroimaging portals (`Neurosurgical Atlas`, `Rhoton`, `AO Surgery Reference`, `BraDiPho`, `Lead-DBS`, `EBRAINS Siibra`, `Radiopaedia`, etc.), and support `←` / `→` arrow-key stepping and `#specimen=<file>` / `#approach=<id>&step=<n>` deep links.

**Fibre dissection walkthroughs (BraDiPho — Left & Right Hemispheres)**

- **Left hemisphere (`bradipho_spc19.glb`) & Right hemisphere (`bradipho_spc12.glb`)** — two 12-stage
  photogrammetric 3D Klingler fibre dissections contrasting dominant left-hemisphere language streams
  (specimen 19, with manual SLS surface annotations and 16 HCP842/SCIL tractography bundles) against
  non-dominant right-hemisphere visuospatial attention & neglect networks (specimen 12, with 5 co-registered
  right-hemisphere SLS tractography bundles). *Ghost specimen* and *Show all tracts* let you compare dissected
  fibres directly with tractography.

**Guided surgical approaches (teaching)**

- **Approaches specimen** — a composite head built for approach teaching: the SPL Head & Neck CT
  skull, neck vessels and cervical spine; the SPL-PNL brain registered into that skull (affine fit
  to the inner table, a smooth radial warp, then a local correction that keeps every structure
  inside the cranial cavity); HCP-1065 tracts and cranial nerves and intracranial arteries from a CC0 MRA atlas
  (Mouches & Forkert 2019) mapped from MNI space; schematic dural venous sinuses.
- **37 guided approaches** (and **87 total walkthroughs** including syndromes, pathways, FOCUS subcortical/DBS circuits & dissections) with step-by-step cards, a surgeon's-view camera, progressive reveal
  (incision → bone opening → corridor/trajectory) and highlighted structures at risk:
  - *Cranial:* pterional, orbitozygomatic, supraorbital keyhole, bifrontal subfrontal, anterior
    interhemispheric transcallosal, subtemporal, retrosigmoid, midline suboccipital/telovelar,
    far-lateral, supracerebellar infratentorial, plus left-hemisphere neuro-oncological tumour
    craniotomies (frontal convexity/parasagittal, dominant temporal/peri-sylvian, and parietal
    intraparietal transsulcal).
  - *Skull base & endoscopic:* endoscopic transsphenoidal, extended transplanum/transtuberculum,
    transclival, anterior petrosal (Kawase), presigmoid retrolabyrinthine, translabyrinthine, transcochlear.
  - *Ventricular & functional:* EVD at Kocher point, Keen, Frazier and Dandy points, ETV, and DBS
    trajectories to STN, GPi and Vim.
  - *Spinal:* ACDF C5–C6, C5 corpectomy, C1–C2 posterior fixation (Goel–Harms) and posterior cervical
    laminectomy with lateral mass screws (on the approaches specimen); T10–T11 pedicle screws, TLIF L4–L5, L4 laminectomy, L4–L5 pedicle screws and T9 costotransversectomy (on the
    spinal metastasis specimen).
- Content lives in `approaches.json`; deep links work as `atlas.html#approach=pterional`.
- Registration check: SPL and MNI-derived deep landmarks agree to roughly 4–10 mm in the skull
  frame; flaps, corridors, incisions, entry points and angles are schematic and illustrative.

**Pathology**

- **Intracranial saccular aneurysms** — five angiographic Circle of Willis trees with segmented saccular
  aneurysms (AComA, MCA bifurcation, PComA, supraclinoid ICA, and cavernous/infraclinoid ICA).
- **Meningioma by skull-base & dural site** — 9 pre-operative cases (olfactory groove, medial/clinoidal
  and lateral sphenoid wing, frontal & temporal convexity, parasagittal peri-rolandic, posterior falcine,
  petroclival, and CPA/petrous) plus vasogenic brain oedema on one shared skull-stripped brain.
- **GBM by location** — 16 cases spanning every distinct side/region combination found
  across 80 screened subjects, all on one shared reference brain so corridors can be
  compared directly. Region-specific approach notes for nine territories.
- **Glioma by WHO 2021 molecular class** — 6 cases: glioblastoma IDH-wildtype grade 4;
  astrocytoma IDH-mutant grades 2, 3, 4; oligodendroglioma IDH-mutant 1p/19q-codeleted;
  astrocytoma IDH-wildtype grade 3. The teaching contrast is in the data — the IDH-mutant
  low-grade and codeleted cases have zero enhancing volume.
- **Single GBM case** — enhancing tumour, necrotic core, peritumoural oedema and brain
  surface, with compartment-by-compartment operative notes.
- **Brain metastases & longitudinal SRS response** — baseline pre-treatment parenchymal metastases and
  vasogenic oedema paired with post-stereotactic radiosurgery follow-up contours (PROTEAS cohort).
- **Paediatric posterior-fossa & midline CNS tumours** — 5 cases on one shared brain spanning fourth-ventricular/vermian
  medulloblastoma corridor, cerebellar cystic-solid pilocytic corridor, intrinsic ventral pontine DIPG/DMG,
  suprasellar hypothalamic-chiasmatic glioma, and thalamic DMG (BraTS-PEDs).
- **Vestibular schwannoma** — three tumours spanning 0.2 → 3.7 → 7.7 mL (intracanalicular
  to brainstem contact), cochlea, and an interval-growth pair from serial imaging.
- **Spinal metastasis** — eleven individually segmented vertebrae, T7–L5, from a planning CT.

**Reference illustrations** — 56 captioned 2D illustrations from Servier Medical Art (CC BY 4.0), shown under
"Illustration" when a matching structure is clicked and as "Illustrations" in each approach card (click to enlarge).
Mapping lives in `figures.json`; images in `img/smart/`.

**Lesion localisation** — 19 clinical syndrome cards in the Approaches list ("Lesion localisation"), run on the
Approaches specimen: lateral and medial medullary, Millard–Gubler, facial colliculus/Foville, locked-in, Weber,
Benedikt, Claude, Parinaud, cerebellopontine angle, Dejerine–Roussy, artery of Percheron, Foster Kennedy, cavernous
sinus, superior orbital fissure/orbital apex, Gradenigo, jugular foramen (Vernet/Collet–Sicard), Gerstmann, and uncal
herniation with the Kernohan notch. Each card steps through the lesion: structures in the lesion turn orange, a
magenta sphere marks the (schematic) lesion site, affected end-organs or spared structures are shown plainly, and
structures the atlas does not model (e.g. cranial nerve nuclei IV, VI, IX–XII, spinothalamic tract) are listed as
"not modelled" rather than drawn. Text is original and each card cites open-access sources (StatPearls / PMC).
The card format was inspired by the syndrome browser in NeuroAxis (github.com/linkbag/neuroaxis-atlas, MIT); no
text or data were copied. Teaching summaries only: real lesions rarely respect these boundaries.

**Pathway walkthroughs** — 13 step-by-step functional pathways in the Approaches list ("Pathways"): corticospinal,
corticobulbar/facial, dorsal column–medial lemniscus, trigeminal sensory, visual, pupillary light reflex, auditory,
dentato-rubro-thalamo-cortical, cortico-ponto-cerebellar, basal ganglia (direct/indirect/hyperdirect, nigrostriatal),
Papez circuit, language (dual stream) and oculosympathetic (Horner). The current step lights blue, earlier steps stay
visible, and relay nuclei or crossings the atlas does not model (gracile/cuneate nuclei, decussations, cochlear
nuclei, Edinger–Westphal, superior cervical ganglion…) appear as pale, approximate spheres. Each card links lesion
level to deficit, and cites verified open-access StatPearls chapters. Text is original; the idea came from NeuroAxis.

**Live 2D section** — the "2D" button (`2` key) next to the Sag/Cor/Ax section controls opens a zoomable, pannable panel that cuts every visible
structure with the clipping plane (paired with a 3D slice-plane frame in the viewport), displays the slice offset and `mm` scale bar, and draws the outlines in radiological orientation (patient right on screen left;
anterior up on axial, anterior left on sagittal). Click a region to select it, double-click to fly to it; it follows
approach, syndrome and pathway cards, so it shows only what is on screen. Implemented in plain JavaScript (plane–
triangle intersection with edge-keyed and UV-seam loop chaining); the approach was inspired by NeuroAxis's MIT-licensed section
contours, but the code was written for this viewer.

**Feedback** — a "Feedback" button (desktop bottom right; phone Tools sheet) opens a 5-minute questionnaire about what
works, accuracy concerns and what to add. It appears once a Google Forms or Microsoft Forms link is set in
`manifest.json` → `feedback.url` (optional `{info}` placeholder receives the atlas version and active view).

**Rhoton Collection plates** — 102 cadaveric photographs (1,171 outlined structures) from the *Rhoton Collection
Top 100* slide set. Courtesy of the Rhoton Collection, American Association of Neurological Surgeons
(AANS)/Neurosurgical Research and Education Foundation (NREF). Click a structure and matching plates appear under
"Rhoton Collection"; each approach card lists the relevant plates; the **Rhoton** button opens a gallery with a
structure search. In the plate viewer you can step through every outlined structure, view the original stereo pair
side by side or as red–cyan 3D, and test yourself ("Test me"). Every plate links to the
[Rhoton Collection YouTube channel](https://www.youtube.com/@RhotonCollection) via a topic search (these are channel
searches, not hand-picked videos). Data in `rhoton.json`, images in `img/rhoton/` (each file is one stereo pair,
left eye | right eye). Watermarks are retained; images are only resized; the outlines are the slide set's own
vector outlines converted to SVG. A few source spellings were normalised (e.g. "Gryus" → "Gyrus"), and two plates
filed under "Bones of the Orbit" in the source outline are shown as temporal-bone plates because of what they label.

**Viewer features:** specimen switcher, per-layer visibility, isolate, opacity and
brightness controls, sagittal/coronal/axial cross-section with a scrub slider,
click-to-label with anatomy + surgical relevance + further reading, and an in-page
*Credits & licence* panel populated from `manifest.json`.

**Mobile version (`mobile.html`):** a phone-first edition with the same content —
specimens, guided approaches, teaching notes and illustrations — laid out for touch:
a bottom tab bar (Specimens, Approaches, Layers, Find, Tools), pull-up note cards, a
compact step card for approaches, structure search, two-finger pan and pinch zoom.
Nothing is embedded: each specimen downloads when opened (sizes shown), and overlay
layers download only when switched on. The landing page and the desktop atlas point
phone users to it; `#approach=<id>` deep links work in both versions.

## Run locally

The page loads model files over HTTP, so it will **not** work from `file://`:

```bash
python -m http.server 8000
# open http://localhost:8000/atlas.html
```

## Rebuilding the page

`build_atlas.py` embeds a folder of `.glb` models into the viewer template
(`atlas-pilot.html` is the template; `atlas.html` is the built output):

```bash
python build_atlas.py --html atlas-pilot.html --models ./models --out atlas.html
```

Options: `--manifest` (order/labels), `--lookup` (teaching-note JSON injected as the
viewer's `LOOKUP` table).

Then regenerate the mobile edition from the built page (it reuses the same viewer
code and notes, and injects the phone UI from `mobile_layer.html`), and run the validation suite:

```bash
python build_mobile.py
python validate_atlas.py
```

To convert a new MNI152 NIfTI atlas (continuous probabilistic volume or discrete multi-label parcellation) into a co-registered `.glb` overlay aligned with `mni_shell.glb`:

```bash
python build_mni_glb.py --nifti volume.nii.gz --label "Atlas Name" --out overlay.glb
```

To convert a 0.63 mm CEREBRUM-7T segmentation NIfTI + manual ROI derivatives into `cerebrum7t_glasgow.glb`:

```bash
python build_cerebrum7t_glb.py --seg sub-025_ses-003_CEREBRUM7T.nii.gz --rois derivatives/sub-025 --out cerebrum7t_glasgow.glb
```

To rebuild the skull-stripped WebP MRI mosaics (`img/mri/mni152_t1.webp`, `img/mri/cerebrum7t_t1.webp`) and `sim_data.json`:

```bash
python build_sim_assets.py --scratch /path/to/open_downloads
```

`brain_cervical_spine.glb` is a hosted copy of the embedded core model, for the mobile page.

## Data sources & licences

| Layer | Source | Licence |
|---|---|---|
| Craniospinal specimen | BodyParts3D, DBCLS | CC BY-SA |
| SPL-PNL brain (327 structures) | Surgical Planning Lab / PNL, Brigham & Women's Hospital | 3D Slicer licence; cite SPL |
| SPL Head & Neck CT (59 structures) | Jakab & Kikinis, SPL; CT from the MANIX/OsiriX dataset | 3D Slicer licence, part B |
| HCP-MMP parcellation (424 areas) | HCPex (Huang et al.); HCP-MMP1 (Glasser et al. 2016) | see source repo |
| White-matter tracts (20 bundles) | JHU ICBM-DTI-81 (Mori/Hua/Wakana), via FSL | research / educational |
| Tracts & cranial nerves (87 bundles) | HCP-1065 tractography atlas, Yeh FC, *Nat Commun* 2022;13:4933, doi:10.1038/s41467-022-32595-4 | CC BY-SA 4.0 |
| Arterial territories (32) | Liu et al., *Scientific Data* 2023, doi:10.1038/s41597-022-01923-0 | CC BY-SA 4.0 |
| Cytoarchitecture (121 areas) | Jülich histological atlas (Eickhoff et al.), via FSL | **non-commercial** |
| MNI brain shell | ICBM152 2009c | see MNI terms |
| GBM cases | UPenn-GBM (Bakas et al., *Sci Data* 2022;9:453), TCIA | CC BY 4.0 |
| Molecular glioma cases | UCSF-PDGM (Calabrese et al.), TCIA, doi:10.7937/tcia.bdgf-8v37 | CC BY 4.0 |
| Vestibular schwannoma | Vestibular-Schwannoma-SEG (Shapey, Kujawa et al.), TCIA | CC BY 4.0 |
| Spinal metastasis | Spine-Mets-CT-SEG, TCIA | CC BY 4.0 |
| 2D reference illustrations (56) | Servier Medical Art, smart.servier.com (adapted: resized) | CC BY 4.0 |
| Fibre dissection specimens (left `spc-19` & right `spc-12`, 12 stages each, registered tractography) | BraDiPho, Fondazione Bruno Kessler — Vavassori et al., *Nat Commun* 2025;16:9801, doi:10.1038/s41467-025-64788-y; https://bradipho.eu | **CC BY-NC-SA 4.0** (non-commercial, share-alike) |
| Cadaveric plates (102 stereo photographs) | Rhoton Collection Top 100 — Courtesy of the Rhoton Collection, American Association of Neurological Surgeons (AANS)/Neurosurgical Research and Education Foundation (NREF); https://nref.org/education/The-Rhoton-Collection/ | Educational/media re-use with credit; **watermarks must not be removed**; commercial or non-educational use needs NREF permission |
| Skull bones specimen (20 bones), sutures and keypoints | BodyParts3D 4.0 — “BodyParts3D, © The Database Center for Life Science licensed under CC Attribution 4.0 International” (Mitsuhashi et al., *Nucleic Acids Res* 2009) — adapted | CC BY 4.0 |
| Intracranial arteries (approaches specimen) | Mouches & Forkert, *Sci Data* 2019;6:29, doi:10.1038/s41597-019-0034-5 (figshare vessel occurrence atlas) | CC0 |
| Cerebral venous system (`venat_veins.glb`, 7 territories) | VENAT 7T QSM venous atlas — Huck et al., *Hum Brain Mapp* 2019, figshare doi:10.6084/m9.figshare.7205960 | CC BY 4.0 |
| Subcortical, brainstem & deep cerebellar nuclei (`deep_nuclei_mni.glb`, 55 nuclei) & cerebellar lobules (`suit_cerebellum.glb`, 28 lobules) | CIT168 700 µm (Pauli et al., *Sci Data* 2018, CC BY 4.0); Harvard AAN v2.0 (Edlow et al., Dryad, CC0); Levinson–Bari NTS (*Sci Data* 2023, CC BY 4.0); SUIT cerebellum (Diedrichsen et al., *NeuroImage* 2009/2011) | CC BY 4.0 / CC0 / **CC BY-NC-SA** (SUIT) |
| FOCUS 100 µm human subcortex & micro-tracts (`focus_subcortex.glb`, `focus_nuclei_mni.glb`, `focus_tracts_mni.glb`, `img/mri/focus7t_subcortex.webp`) | Friedrich H, Horn A et al., *A precise atlas of the human subcortex* (2026, [focusatlas.org](https://www.focusatlas.org/)); built on the 100 µm ex-vivo 7T template (Edlow et al., *Sci Data* 2019;6:244) | **MGB Open Access License 1.0** (non-commercial academic use; Section 4 share-back) |
| Temporal bone & otic capsule (`openear_temporal.glb`, 14 structures) | OpenEar 3D human temporal bone library (ALPHA) — Sieber et al., *Sci Data* 2019, Zenodo doi:10.5281/zenodo.1473724 | CC BY 4.0 |
| Spinal cord & white-matter tracts (`pam50_spinal_cord.glb`, 39 structures) | PAM50 multimodal spinal cord template — De Leener et al., *NeuroImage* 2018 (Spinal Cord Toolbox) | MIT |
| Circle of Willis variants (`circle_of_willis.glb`, 4 variants) | TopCoW Benchmark — Yang et al., Zenodo doi:10.5281/zenodo.15692630 (IXI MRA / CTA) | CC BY-SA 3.0 / Open Educational |
| Intracranial saccular aneurysms (`case_aneurysms.glb`, 5 phenotypes) | RSNA Intracranial Aneurysm 26-Class Segmentation (derived lumen contours only) | Open Research / Educational |
| Meningioma (`case_library_meningioma.glb`, 9 cases) & Paediatric tumours (`case_peds_tumours.glb`, 5 cases) | ASNR-MICCAI BraTS Pre-op Meningioma (LaBella et al., *Sci Data* 2024) & BraTS-PEDs (Kazerooni et al.) | CC BY 4.0 |
| Brain metastases & SRS response (`case_brain_mets.glb`, longitudinal) | PROTEAS Brain Metastases Dataset — Zenodo doi:10.5281/zenodo.17253793 | CC BY 4.0 |
| 7T MRI brain & manual eloquent ROIs (`cerebrum7t_glasgow.glb` & `img/mri/cerebrum7t_t1.webp`, 0.63 mm MP2RAGE) | CEREBRUM-7T — Svanera et al., *Hum Brain Mapp* 2021 (`doi:10.1002/hbm.25636`); OpenNeuro `ds003642` v1.1.0 (`doi:10.18112/openneuro.ds003642.v1.1.0`, QEUH Glasgow / EU HBP, strictly skull-stripped) | CC0 1.0 |
| Awake Direct Electrical Stimulation atlas (`sim_data.json` & MNI hubs, 1,820 sites) | Sarubbo, Tate, De Benedictis, Duffau et al., *NeuroImage* 2020 (`doi:10.1016/j.neuroimage.2019.116237`) & *Data in Brief* 2020 (`PMC6921148`, `doi:10.1016/j.dib.2019.104892`) | CC BY 4.0 |
| Skull-stripped MNI152 T1w tri-planar mosaic (`img/mri/mni152_t1.webp`) | ICBM 152 Nonlinear Asymmetric 2009c 1 mm via TemplateFlow (Fonov et al., *NeuroImage* 2011; Ciric et al., *Nat Methods* 2022) | MNI Open Licence |
| Hemodynamic, brainstem SEZ & brain-shift educational models (`sim_data.json`) | Adapted from Alastruey et al., *J Biomech* 2007 (CoW 1D/0D parameters); Cavalcanti et al., *J Neurosurg* 2016 & Yagmurlu et al. (brainstem SEZs); Xiao et al., *Med Phys* 2017 (RESECT) & Juvekar et al., *Sci Data* 2024 (ReMIND, CC BY 4.0) | Educational / CC BY 4.0 |

Several datasets are **CC BY-SA**, so derived model files and this page inherit
share-alike obligations: keep the attribution visible and redistribute under compatible
terms. The **Jülich** layer, **BraDiPho** dissection specimens, and **FOCUS** subcortical atlas & 7T template (`focus_subcortex.glb`, `focus_nuclei_mni.glb`, `focus_tracts_mni.glb`, `img/mri/focus7t_subcortex.webp`) are non-commercial — remove
them if you publish commercially (and preserve MGB Open Access License 1.0 Section 4 share-back notices for FOCUS). The adapted `bradipho_spc19.glb` is shared under CC BY-NC-SA 4.0.
The **Rhoton Collection** plates may be re-used only for educational or media purposes with the credit line above;
remove `img/rhoton/` and `rhoton.json` (or ask NREF) before any commercial or non-educational use.

### Patient data

All patient-derived specimens come from open, de-identified, de-faced collections.
For the TCIA pathology cases, only derived lesion meshes and a brain surface are redistributed.
The source T1 volumes are **not** skull-stripped, so the brain surface is produced by an in-house
skull strip (intensity threshold, erosion to separate scalp, largest component, merged with the
tumour segmentation) and checked by volume (~1.3 L) and by slice overlay; it contains no scalp or
face. The vestibular schwannoma dataset's patient skull contour was deliberately excluded.
The SPL Head & Neck atlas, a published SPL teaching atlas, includes a skull surface derived from
the public MANIX sample CT; it contains no skin or face surface. The SPL-PNL brain atlas's skin
surface has been removed.

Descriptive text is original, written with reference to Youmans & Winn *Neurological
Surgery* (8th ed.), Figueiredo (ed.) *Brain Anatomy and Neurosurgical Approaches*,
Kobayashi *Neurosurgery of Complex Vascular Lesions and Tumors*, and the WHO
Classification of CNS Tumours (5th ed., 2021). No text is reproduced from those works.

## Code licence

Viewer and build script: MIT (see `LICENSE.md`). Anatomical and patient-derived model files
retain their own licences — see the table above and `NOTICE`.

---

<!-- PRAZG_SUITE_README_START -->
## Open Neuro & Pathology AI Suite

Part of the open-access neurosurgery, neuroimaging, neuro-oncology, and computational pathology web suite by [@prazg](https://github.com/prazg):

| Tool | Live App | Repository | Focus |
|---|---|---|---|
| **NeuroScope-RANO** | [Open App](https://prazg.github.io/neuroscope-rano/) | [`prazg/neuroscope-rano`](https://github.com/prazg/neuroscope-rano) | Zero-upload NIfTI MRI volumetrics, RANO 2.0, RANO-Resect (EOR) & AI segmentation QA |
| **OpenNeuroAtlas** | [Open App](https://prazg.github.io/openneuroatlas/) | [`prazg/openneuroatlas`](https://github.com/prazg/openneuroatlas) | Living registry of 44 open neurosurgery & neuroimaging datasets, foundation models & MICCAI benchmarks |
| **CNS5-Audit** | [Open App](https://prazg.github.io/cns5-audit/) | [`prazg/cns5-audit`](https://github.com/prazg/cns5-audit) | WHO CNS5 (2021) classifier, RANO 2.0 / RANO-BM / RANO-Resect calculators & CLAIM/TRIPOD+AI leakage auditor |
| **NeuroCorridor-3D** | [Open App](https://prazg.github.io/neurocorridor-3d/) | [`prazg/neurocorridor-3d`](https://github.com/prazg/neurocorridor-3d) | Interactive 3D MNI-152 eloquent neuroanatomy, white-matter tractography & surgical corridor sandbox |
| **3D Neurosurgical Atlas** *(this repo)* | [Open App](https://prazg.github.io/3D_Neurosurgical_Atlas/) | [`prazg/3D_Neurosurgical_Atlas`](https://github.com/prazg/3D_Neurosurgical_Atlas) | Interactive browser-based 3D atlas of craniospinal anatomy, 83 walkthroughs & neuro-oncological pathology |
| **Brain Trials Finder** | [Open App](https://prazg.github.io/brain_trials_finder/) | [`prazg/brain_trials_finder`](https://github.com/prazg/brain_trials_finder) | Discovers actively recruiting neuro-oncology clinical trials across ClinicalTrials.gov, ISRCTN, EU CTIS & WHO ICTRP |
| **Brain Radiology FM** | [Open App](https://prazg.github.io/Brain_Radiology_FM_Portal/) | [`prazg/Brain_Radiology_FM_Portal`](https://github.com/prazg/Brain_Radiology_FM_Portal) | Interactive PACS portal & GPU runner for 28 open-weight 3D Brain MRI, Head CT & fMRI foundation models |
| **Histology FM** | [Open App](https://prazg.github.io/Histology_FM_Portal/) | [`prazg/Histology_FM_Portal`](https://github.com/prazg/Histology_FM_Portal) | Graphical frontend & GPU runner for 55 open-weight clinical & preclinical histology foundation models |
| **Animal Pathology FM** | [Open App](https://prazg.github.io/Animal_Pathology_FM_Portal/) | [`prazg/Animal_Pathology_FM_Portal`](https://github.com/prazg/Animal_Pathology_FM_Portal) | Frontend & local runner for open-weight preclinical, rodent & veterinary pathology foundation models |
| **Remote DICOM Viewer** | [Open App](https://prazg.github.io/Remote_Dicom_Viewer/) | [`prazg/Remote_Dicom_Viewer`](https://github.com/prazg/Remote_Dicom_Viewer) | Secure browser-based DICOM viewer for sending scans for remote radiological reporting |

<!-- PRAZG_SUITE_README_END -->
