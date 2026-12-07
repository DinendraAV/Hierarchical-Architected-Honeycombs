# Handoff: Hierarchical Honeycomb Journal Paper (numerical side)

Prepared: 7 December 2026, for continuing in a new chat inside the "Metamaterial Journal Paper" project.
Covers everything from the start of the project (October 2026) to the HHC geometry scripts (2 to 7 December 2026).

Sources: the project chats ("Metamaterial damage modelling journal paper", "Abaqus MCP server connection", "Abaqus run progress and warnings", "Project progress summary", and the current HHC geometry chat), the project export of 2 November, the project memory, and the GitHub repo `DinendraAV/Hierarchical-Architected-Honeycombs` (last commit 2 December, "Added new geometry-gen scripts").

Tags: [Certain] = read from run files, scripts or the repo. [Likely] = inference made in the chats, not confirmed. [Unverified] = I could not confirm it from any source; check before relying on it.

---

## 0. Where things stand, in five lines

1. **Baseline analysis setup is fixed.** Prof. Lomazzi chose run `PS_v5_C30_tie_t161_ctrl_12` (RHC, closed core, TIE platens, Abaqus/Standard implicit dynamic quasi-static, contact stabilization on core self-contact). The hierarchical specimens are to be run with exactly this setup.
2. **HHC-1, HHC-2 and HHC-3 geometries are locked** and have geometry-only Abaqus scripts (one fused face each), in `Codes/Geometry_codes/`.
3. **No hierarchical analysis has been run yet.** The first priority is to check that the HHC specimens survive the implicit run.
4. **The full Abaqus run script for the HHCs has not been written.** The user said not to write it until he gives the go-ahead.
5. **Three conflicts must be settled before the HHC runs mean anything** (Section 7): the baseline RHC is at T = 1.608 mm while the HHC host is at T = 1.2 mm; the HHCs are not at equal density with the RHC; and the baseline mesh (0.5 mm) is coarser than the narrowest HHC slot (0.44 mm).

---

## 1. Project definition

- **Goal:** journal paper that fixes the weaknesses of the IAC 2025 conference paper on biomimetic hierarchical honeycombs (Dinendra's master-thesis work). Supervisor: Prof. Luca Lomazzi, PoliMi, Mechanical Engineering.
- **Division of work:** Lomazzi runs all experiments (quasi-static compression, low- and high-velocity impact, DIC, high-speed cameras). Dinendra does all numerical modelling.
- **Material:** printed TPU (candidate Ultimaker TPU 95A). Placeholder neo-Hookean model: E = 67 MPa, nu = 0.49, entered directly as C10 = 11.2416, D1 = 0.001791 (user wants direct C10/D1). Density 1.22e-9 t/mm³. No rate dependence, no Mullins.
- **Assigned load case:** in-plane quasi-static compression at 5 mm/min (must stay 5 mm/min).
- **Original scope statement:** RHC against HHC-2 at equal relative density, bare core. The HHC work in December extended this to HHC-1, HHC-2 and HHC-3.
- **Schedule:** experiments from mid-November 2026, weekly Tuesday meetings, completion target April 2027. Coupon curves expected from Lomazzi at 5 and 500 mm/min.
- **Weaknesses of the IAC paper the journal paper must fix:** mass not controlled between geometries (3 to 5.6 times), unreliable relative densities, HHC description not matching the figures, oversimplified sandwich model, unrealistic "low-velocity" impact, no mesh convergence, no energy checks, no validation.

---

## 2. The baseline run: `PS_v5_C30_tie_t161_ctrl_12`

This is the reference for every hierarchical run. Run on 23 November 2026, 21:03:50 to 21:38:51 (35 min), in `D:\Temporary`.

### 2.1 Model

| Item | Setting |
|---|---|
| Script | `Codes/build_planestrain_closed.py` (from-scratch builder, one closed part, no model dependencies) |
| Geometry | RHC, pointy-top hexagons, load along Y. D = 9.393 mm across flats (9.392 in some notes), T = 1.608 mm, pitch 11.0 mm, NX = 5, NY = 7, hole fillet R = 0.5 mm |
| Closing plates | 1 mm solid plate top and bottom, same part and same face as the lattice (not a separate body) |
| Envelope | W = 56.608 mm, lattice height H = 57.1577 mm, total height with plates 59.1577 mm |
| Relative density | 30.0% of the 56.608 × 59.1577 mm envelope, plates included (solid area 1005.4 mm², from model mass 1.22656e-6 t) [Certain]. Lattice alone: about 27.1% |
| Analysis type | Plane strain, depth 1 mm (forces are per 1 mm depth) |
| Element | CPE4H (hybrid, full integration) |
| Mesh | 0.5 mm in-plane [Certain, from the plot title and run names]. The script in the repo now reads `INPLANE_SIZE = 0.25` (commit of 24 November); whether a 0.25 mm run was done is [Unverified] |
| Material | Neo-Hookean, C10 = 11.2416, D1 = 0.001791 |
| Platens | Two discrete rigid wires with reference points; bottom fixed, top moves at 5 mm/min; lateral motion fixed |
| Platen link | `PLATEN_LINK = 'TIE'`: plate outer face tied to the platen (no contact search, needs GAP_TOP = GAP_BOT = 0) |
| Core self-contact | Surface `S_HC`, penalty friction 0.3, hard normal |
| Step | `DYNAMIC_QS` (Abaqus/Standard implicit dynamic, quasi-static application), nlgeom on |
| Travel | COMPRESS = 30 mm, step time 360 s, 52.4 to 52.5% nominal strain |
| Increments | INIT_FRAC = MAX_FRAC = 1e-3 (max increment 0.36 s), MIN_FRAC = 1e-9, MAX_NUM_INC = 20000 |
| Output | Field 100 intervals, history 400 intervals; ALLAE, ALLIE, ALLKE, ALLSD, ALLWK, ALLFD, ETOTAL; U and RF of both platen RPs |

### 2.2 Manual edits in the .inp (NOT in the script)

The successful run used three lines added by hand to the input file. The build script does not write them. [Certain]

```
*Contact Controls, slave=S_HC, master=S_HC, stabilize
*Controls, parameters=time incrementation
, , , , , , , 15, , ,
```

- The build script appends a suffix to model and job names (for example `_12`), so a hand-edited .inp must be run under its exact suffixed name. Rerunning the script overwrites the edits, so set `SUBMIT = False` when you only want the .inp.
- Diffing the `_ctrl` and `_ctrl_12` inputs showed these three lines are the only difference. `I_A = 15` had no effect (zero cutbacks, so the attempt limit was never approached). The contact stabilization carried the run. [Certain]
- Data-check warning to expect: "no initial stabilization applied ... minimum clearance 2.6741 is greater than the damping range 0.24775". Harmless: damping only acts where surfaces close.
- **For the HHC runs these lines must be added again** (by hand, or the HHC run script must write them).

### 2.3 Results

Solver: 1000 increments, 0 cutbacks, 1123 iterations, completed successfully. Zero negative-eigenvalue and zero excessive-distortion warnings.

Quality gates (all passed):

| Check | Value |
|---|---|
| AE/IE | 1.74%, flat across the run (was 5.07% at 20.6% density) |
| KE/IE | about 0 |
| SD/IE (stabilization) | 0 until 30% strain; 0.003% at 36%, 0.043% at 40%, 0.213% at 45%, peak 0.355% at 52.3% |
| ETOTAL | −1.75 mJ, 0.31% of internal energy |
| Platen force balance | max abs(RF_top + RF_bot) = 1.91e-6 N against a 28.4 N peak |

Undamped reference check: `PS_v5_C30_tie_t161_ctrl` (same input without the three lines) aborted at 38.02% strain. The two curves are identical to five decimals up to 33.5% strain (+0.003% at 30%, +0.015% at 33.5%, +0.71% at 37.5%). [Certain] So the stabilization only acts once walls close, and the vanishing negative eigenvalues are most likely the viscous term making the tangent positive definite, not suppressed buckling. [Likely]

Response (per 1 mm depth):

| Quantity | Value |
|---|---|
| Knee (end of linear rise) | about 10% strain, 0.320 MPa |
| Plateau | 12 to 50% strain, mean 0.375 MPa, range 0.335 to 0.474 MPa |
| Densification strain | 50.2% (maximum of energy-absorption efficiency, peak efficiency 0.352) |
| End of travel | 0.5064 MPa at 52.4% strain |
| Energy to 5 / 10 / 20 / 30% strain | 14.809 / 54.749 / 163.384 / 276.825 mJ |
| Total energy absorbed | 568.3 mJ, 0.817 J/g |
| Effective Poisson ratio | 0.66 at 1% strain, 0.52 at the knee, crosses zero at about 40%, −0.009 at the end. Transverse strain peaks at +5.39% at 10.4% strain |

Against the 20.6% density closed run: stress at 30% strain rose from about 0.096 to 0.361 MPa and energy to 30% from 72.3 to 276.8 mJ, a factor of 3.8 for a 1.46-fold density increase, consistent with bending-dominated scaling. [Likely]

### 2.4 Extraction

```
abaqus python extract_results.py PS_v5_C30_tie_t161_ctrl_12.odb
```
with `H = 57.1577`, `W = 56.608`, `GAP_TOP = 0.0`, `MASS_T = 1.2265560E-06`. Outputs `<job>_history.csv` and `<job>_lateral.csv`. `plot_results.py` plots them. For the HHCs, H, W and MASS_T must be changed (Section 6.6).

### 2.5 What the baseline still lacks

- **Mesh check at 0.25 mm.** Everything above is one mesh. The open-core lean at 27% strain turned out to be mesh dependent, so a reviewer will ask. [Unverified] whether it was run after the 24 November script change.
- **Skin check** (relevant only to FINGERS runs, not TIE).
- The "Plane-Strain Compression Study: Record of Work" Claude Docs artifact predates the TIE and 30% runs and was never updated.

---

## 3. Run history, in order

### 3.1 October: Abaqus/Explicit 3D and the plane-strain slice (dropped)

- 3D SolidWorks STEP patch, 10 mm cells, 1 mm walls, C3D8R, rigid platens, general contact, friction 0.3, smooth-step loading, mass scaling.
- 1000 mm/s test: inertia dominated (KE/IE about 1.3), 18 surface intersections from flush platens. Fixed with small gaps.
- Rate study: KE/IE 0.264, 0.047, 0.018 at 212, 85, 53 mm/s.
- Hourglass energy 15 to 17% of internal energy. Plane-strain single-layer slice mesh study:

| Mesh | AE/IE | KE/IE | Energy to 3% (mJ) | Stress at 3.5% (MPa) |
|---|---|---|---|---|
| 0.50 mm, 1 layer | 0.222 | 0.033 | 56.28 | 0.0272 |
| 0.33 mm, 1 layer | 0.106 | 0.078 | 54.65 | 0.0272 |
| 0.33 mm, 2 layers | 0.102 | 0.080 | 54.46 | 0.0276 |
| 0.25 mm, 1 layer | 0.058 | 0.145 | 53.58 | 0.0270 |

- Long 3D runs killed by external SIGTERM (cause never fully established; Windows Modern Standby matched one kill). Restart patch was overwritten by the data check (bug fixed).
- 50% strain Explicit run: energy event at 0.1994 s (about 13.8% strain), ALLAE going negative after buckling onset. Clean part 0 to 11% matched Gibson and Ashby within 2%.
- Explicit at 5 mm/min was later shown impractical: about 7e8 increments at 0.5 mm, roughly 13,500 h. Explicit also needs CPE4R and brings back hourglass control. Decision: stay with Abaqus/Standard implicit. [Certain]

### 3.2 November: Abaqus/Standard implicit, plane strain

| Run | Geometry | Platen link | Outcome |
|---|---|---|---|
| Open core, 0.5 mm (`build_planestrain_run.py`) | RHC, no plates | Contact, friction 0.3 | Lean near 27% strain with a 17% stress drop |
| Open core, 0.25 mm | same | same | A +2.3% step instead of the drop: the lean is mesh dependent |
| Closed core, full-face contact | RHC + 1 mm plates | CONTACT | Chattered from increment 1: zero-clearance, zero-force nodes over the holes flip open/closed |
| `PS_v5_C30_cls_m05` | closed, 20.6% density, T = 1 mm | FINGERS (contact only on the six 1 mm finger segments per plate) | Completed 20.05 mm (about 35% strain); AE/IE 4 to 5%; no lean. About 15% stiffer than the open core in the first 10%, effective Poisson ratio 0.04 at the end vs 0.111 open. Energy to 5/10/20/30%: 4.060 / 14.971 / 42.844 / 72.266 mJ |
| `PS_v5_C30_tie_t161_m05` | closed, 30% density, T = 1.608 mm | TIE | Aborted at 38.20% strain (increment 163, 262 s): penetration error in core self-contact, then divergence; 24 negative-eigenvalue warnings; excessive distortion at 109 points. Zero platen contact messages: TIE removed platen chatter |
| `PS_v5_C30_tie_t161_ctrl` | same | TIE | Max increment cut from 1.8 to 0.36 s. Aborted at 38.02% strain; 7 cutbacks, 15 negative eigenvalues. Undamped reference for the baseline |
| **`PS_v5_C30_tie_t161_ctrl_12`** | same | TIE | **Baseline. Completed 52.4% strain** (Section 2) |

Lessons that carry over: the professor's closed-core suggestion removed the fictitious lateral sliding; TIE removed platen chatter; the remaining failure mode is core self-contact at about 37% strain, fixed by contact stabilization.

### 3.3 Late November: Prony series (deferred)

- Lomazzi asked to add a TPU Prony series to the hyperelastic model and rerun.
- Reference in the project: "Prony series of TPU.pdf" (Polymers 2022, 14, 5285: DMA on TPU films, generalized Maxwell model, n = 7 elements chosen).
- User wanted the constants computed numerically, without an extra calibration run, then decided to drop the Prony work for now ("let this be as it is"). No Prony constants are in use. [Certain]
- Caveat for later: that source is small-strain DMA on a film, not printed TPU 95A under large compression. [Likely]

---

## 4. Hierarchical geometry (2 to 7 December)

### 4.1 What was decided

- Each HHC patch is the RHC patch with an HHC insert fused into every cell: one part, one face, one material. Same bounding box as the RHC patch, same plates, all 32 cells filled (22 full + 10 half cells clipped at the plates).
- Inserts reconstructed exactly from the FLEX STEP files (`FLEX_H1.stp`, `FLEX_H2.stp`, `FLEX_H3.stp`; raw coordinates are in metres numerically) and scaled uniformly by s = D/10 to fit the new holes.
- Web factor k = 1.2: ring walls and spokes thickened by 20% about their centrelines; core size and hole fit unchanged.
- Slot fillets tried (R = 0.15 mm), then removed at the user's request because the rounded slots did not look like the original HHC-1. All slot corners are sharp (`SLOT_FILLET = 0.0`). R = 0.15 also did not fit the innermost HHC-3 slots.
- Host wall reduced from T = 1.608 to **T = 1.2 mm** because the wall looked too thick against the webs. Pitch kept at 11.001 mm, so **D = 9.801 mm**.

### 4.2 Locked parameters

Common: D = 9.801, T = 1.2, pitch 11.001, NX = 5, NY = 7, PLATE_T = 1.0, INS_SCALE = D/10, WEB_FACTOR = 1.2, SLOT_FILLET = 0.0. Patch 56.2050 × 59.1629 mm (lattice height 57.1629 mm). Bounding box in Abaqus: x 0 to 56.2050, y −1.0 to 58.1629.

Unscaled insert (hole apothem 5.0, module 0.5), ring centres as apothems:

| | Rings (centre apothem) | Core apothem | Gaps | Slots per cell |
|---|---|---|---|---|
| HHC-1 | 4.0 | 3.0 | 0.75, 0.75 | 12 |
| HHC-2 | 4.0, 2.75 | 2.0 | 0.75, 0.75, 0.5 | 18 |
| HHC-3 | 4.0, 2.75, 1.5 | 0.75 | 0.75, 0.75, 0.75, 0.5 | 24 |

Six radial spokes along the vertex diagonals in every insert. N = 3 is the maximum depth (a fourth ring would leave no core).

### 4.3 Scripts

`Codes/Geometry_codes/build_hhc1_geometry.py`, `build_hhc2_geometry.py`, `build_hhc3_geometry.py` (committed 2 December; identical to my working copies).

- Abaqus/CAE 2020, Python 2.7, File > Run Script in an empty database. Builds model `HHCn_GEOMETRY`, sketch `coreProfile`, part `ClosedCore` (BaseShell), checks one face, bounding box and area within 0.1%, saves a .cae. Optional 3D copy off by default. Outside Abaqus they run a self-check and write a PNG preview.
- Built-ins restored after the Abaqus star imports (Abaqus shadowed `sum`, which broke the first HHC-1 run).
- HHC-3 has `MIN_SLOT_AREA = 0.0` (keep every slot). I recommended 0.1 mm² to fill the tiny clipped slivers; not decided.

Self-check results at the locked settings [Certain]:

| | Loops | Face area (mm²) | rho lattice | rho with plates | Slot widths (mm) |
|---|---|---|---|---|---|
| RHC at T = 1.2 (reference) | — | — | 0.2063 | — | — |
| HHC-1 | 344 | 2178.3632 | 0.6430 | 0.6551 | 0.686 (outer) |
| HHC-2 | 516 | 2068.7520 | 0.6089 | 0.6221 | 0.441 / 0.637 / 0.686 |
| HHC-3 | 688 (608 full + 80 clipped) | 1991.7096 | 0.5849 | 0.5990 | 0.441 / 0.637 / 0.637 / 0.686 |

Status: the user saw HHC-1 in Abaqus (that screenshot triggered the fillet removal). After the T = 1.2 change and the builtins fix, a clean Abaqus run of all three has **not been reported back**. [Unverified]

### 4.4 Hierarchy rule (for the methods section)

Module m = D/20 (0.490 mm here), web thickness t = k·m = 0.588 mm.
- Ring centre apothems: c_i = 8m − 2.5m(i − 1): equal radial spacing, nominal centreline diameters 0.8D, 0.55D, 0.3D.
- Innermost gap g_in = 1.5m for N = 1, m for N ≥ 2; core apothem a_core = c_N − m/2 − g_in.
- Insert area A_ins = 2√3 [a_core² + 2t(Σc_i + a_h − a_core − N·t)], a_h = D/2; φ = A_ins / A_h, A_h = (√3/2)D².
- Relative density: rho_HHC = 1 − (D/p)²(1 − φ); rho_RHC = 1 − (D/p)². Verified against the STEP files to four decimals and against the Abaqus face areas.

Defensible: similarity scaling, equal spacing (cited from the IAC paper), N = 3 limit, closed-form density. Empirical, to be stated as design choices: the innermost gap, k = 1.2, T = 1.2.

Draft wording given to the user:
> The hierarchical inserts are generated from a single length scale, the module m = D/20, where D is the across-flats dimension of the hexagonal cell void. Nested hexagonal rings are placed at equally spaced radial positions with a pitch of 2.5m, following the design principle of the earlier study (IAC-25), and are connected by six radial spokes aligned with the cell diagonals. The number of hierarchical levels is limited to three, since a fourth ring would leave no room for the core. Ring walls and spokes have a thickness of 1.2m (0.588 mm), a 20% increase over the nominal module made when the host wall thickness was raised to 1.2 mm. The innermost gap and the web thickening factor were selected geometrically, not by optimisation. Because the insert is fused to the host walls, the relative density follows in closed form from the insert area fraction φ.

### 4.5 IAC paper against the CAD

- IAC says equal radial spacing and spokes equal to wall thickness: both match the FLEX CAD.
- IAC states infill diameters 8, 5, 3 mm. CAD has 8, 5.5, 3 (centrelines), which is what equal spacing gives. HHC-2's 5 mm in the IAC text is likely the inner face, or an error. **Open: confirm with the CAD author.**
- IAC RHC wall 1 mm; FLEX CAD matrix wall 0.5 mm. **Open: which one the flexural specimens had.**
- IAC relative densities (effective density / 2810): 0.121 RHC, 0.679, 0.494, 0.389. CAD volume over envelope: 0.619, 0.555, 0.512. Do not reuse the IAC values.
- The new design breaks the IAC "spokes equal wall" rule (0.588 vs 1.2 mm). The paper has to say so and why.

---

## 5. Meshing plan proposed for the HHCs (not yet applied)

- CPE4H, quad-only medial-axis meshing, global size about 0.3 mm, void edges seeded at about 0.12 to 0.14 mm (seed via `findAt` on segment midpoints).
- Expected size about 90,000 to 100,000 elements per HHC, against about 16,000 for the RHC baseline.
- Pilot to about 1 mm of travel first, then a convergence pair (0.15 vs 0.12 mm on the void edges).
- HHC-3 clipped slivers: `MIN_SLOT_AREA = 0.1` would remove them; undecided.

---

## 6. Plan for the HHC runs (nothing built yet)

Order agreed in the chats: confirm geometry in Abaqus, then mesh block, then the full run script, only on the user's go-ahead.

1. Rerun the three geometry scripts in an empty database and confirm faces = 1, bounding box and area match.
2. Add the mesh block (Section 5) and check element quality.
3. Build the run script from `build_planestrain_closed.py` with the baseline settings: TIE, DYNAMIC_QS, CPE4H, 5 mm/min, friction 0.3, 30 mm travel, MAX_FRAC 1e-3, same outputs.
4. Add the three stabilization lines (Section 2.2) to the HHC input, since the script does not write them.
5. Pilot run, then full run. Watch for self-contact failure: slots and rings close far earlier than RHC cells, so the HHCs will likely densify at a much lower strain than 50%. [Likely]
6. Extraction constants for the HHCs: W = 56.2050, H = 57.1629 (lattice), GAP_TOP = 0.0, MASS_T from the model (area × 1 mm × 1.22e-9 t/mm³, for example HHC-1: 2178.3632 × 1.22e-9 = 2.6576e-6 t).

---

## 7. Conflicts to settle before the HHC runs

1. **Baseline geometry differs from the HHC host.** The baseline RHC is D = 9.393, T = 1.608 (30% with plates). The HHC host is D = 9.801, T = 1.2. The baseline *setup* carries over; the baseline *curve* is not a like-for-like RHC. A new RHC run at D = 9.801, T = 1.2 with the baseline setup is needed for the comparison. `build_planestrain_closed.py` has not been edited (user's decision pending).
2. **Densities are not equal.** RHC lattice 0.206 against 0.643, 0.609, 0.585 for the HHCs. The original scope asked for equal density. Either normalise every result by density or adjust T or k per design. This must be decided before the paper's comparison is framed.
3. **Mesh.** The baseline mesh is 0.5 mm. The narrowest HHC slot is 0.441 mm. "Exactly the same setup" cannot include the mesh size; the HHCs need the finer mesh in Section 5, and the RHC comparison should ideally use a matching size.
4. **Stabilization lines live only in the hand-edited .inp.** Easy to forget.
5. **Implicit survival is untested** for geometries with about 6 times more self-contact surfaces. This is exactly what the first HHC run is meant to show.

---

## 8. Open items

| # | Item | Owner |
|---|---|---|
| 1 | Report the Abaqus printout of all three HHC geometry scripts at T = 1.2 | Dinendra |
| 2 | Decide RHC re-baseline at D = 9.801, T = 1.2 | Dinendra / Lomazzi |
| 3 | Decide equal-density strategy (normalise, or tune T or k) | Dinendra / Lomazzi |
| 4 | 0.25 mm mesh check of the baseline (status unknown) | Dinendra |
| 5 | HHC mesh block, then full run script (only on go-ahead) | Claude |
| 6 | HHC-3 `MIN_SLOT_AREA` (0.0 or 0.1) | Dinendra |
| 7 | Confirm HHC-2 middle ring diameter (5.5 vs 5 mm) with the CAD author | Dinendra |
| 8 | Confirm wall thickness of the flexural specimens (1 vs 0.5 mm) | Dinendra |
| 9 | Prony series (deferred); TPU coupon data at 5 and 500 mm/min from Lomazzi | Lomazzi |
| 10 | Printability of 0.44 mm slots and 0.588 mm webs in TPU 95A | Lomazzi |
| 11 | Optional: one-page geometry definition with equations and parameter table; update the "Record of Work" doc | Claude, on request |
| 12 | Validation against experiment: nothing validated yet | both |

---

## 9. Working conventions for the next chat

- Edit only what is asked in scripts; no extra features (restart patches, runtime estimates). Give exact line-by-line changes when asked.
- When the user sets a plan, build it; raise disagreements, but do not substitute a different plan.
- Show a PNG and wait for confirmation before writing a geometry script.
- Use [Certain] / [Likely] / [Guessing] where confidence matters.
- Run files live in `D:\Temporary` on the user's PC (reachable through the device bridge with `device_request_folder_access` on that exact path; staged files appear under `/mnt/user-data/uploads/Temporary/`). Check job status by the `.lck` file and the `.sta` tail.
- Abaqus 2020 Python 2.7 quirks: star imports shadow `sum` and other built-ins; `m.interactionProperties` is the right repository name; command-line jobs do not appear in the CAE Job Monitor.
- Repo: `DinendraAV/Hierarchical-Architected-Honeycombs`; scripts in `Codes/`, HHC geometry in `Codes/Geometry_codes/`. No PDFs, ODBs or employer material in the repo.
