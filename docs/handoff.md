# Handoff: Hierarchical Honeycomb Journal Paper (numerical side)

Last updated: 9 December 2026: Explicit run 3 settings agreed and script `HHC1_planestrain_tie_exp_r3.py` written; not yet run.
First prepared: 7 December 2026. Covers everything from the start of the project (October 2026).

Master copy: project docs, `claude/handoff.md`. It is updated after every run is checked, whether the run completed or failed (Section 9).

Sources: the project chats, the project export of 2 November, the project memory, the GitHub repo `DinendraAV/Hierarchical-Architected-Honeycombs` (last commit 2 December, "Added new geometry-gen scripts"), and the run files in `E:\temporary`.

Tags: [Certain] = read from run files, scripts or the repo. [Likely] = inference, not confirmed. [Unverified] = not confirmed from any source; check before relying on it.

---

## 0. Where things stand

1. **Baseline analysis setup is fixed.** Prof. Lomazzi chose run `PS_v5_C30_tie_t161_ctrl_12` (RHC, closed core, TIE platens, Abaqus/Standard implicit dynamic quasi-static, contact stabilization on core self-contact). It is the default for every run of every HHC specimen. Only the mesh (geometry dependent) differs. (Decided 7 December.)
2. **HHC-1 failed twice in implicit** (Section 5). r1 (sharp corners) stopped at 12.3% strain at a real buckling mode: the user confirmed the **plug rotates on its spokes** in the r1 .odb. r2 (0.05 mm corner fillets) stopped at 6.8% from a **meshing error**: the fillet arcs were seeded like straight edges and produced 3,973 elements under 0.03 mm (smallest 0.0047 mm).
3. **Inference:** implicit quasi-static cannot pass the plug-rotation bifurcation at about 12% strain in the perfect geometry. [Likely]
4. **Decision (9 December, user): run HHC-1 directly in Abaqus/Explicit**, without changing geometry (locked r1 design, sharp corners), material, friction, TIE or BCs. Explicit needs a different element (CPE4R), mass scaling and a shorter step time. The RHC is not rerun in Explicit for now (user's call). Settings agreed and script written (Section 5.3); not yet run.
5. **HHC-2 and HHC-3 have no run script yet.** They follow once HHC-1 runs through; the same instability is expected there.
6. **Still unresolved** (Section 7): the baseline RHC is at T = 1.608 / 30% density while the HHC host is at T = 1.2 and HHC-1 is at 65.5% (with plates). The HHC-1 curve is not a like-for-like comparison with the baseline curve.

---

## 1. Project definition

- **Goal:** journal paper that fixes the weaknesses of the IAC 2025 conference paper on biomimetic hierarchical honeycombs (Dinendra's master-thesis work). Supervisor: Prof. Luca Lomazzi, PoliMi, Mechanical Engineering.
- **Division of work:** Lomazzi runs all experiments (quasi-static compression, low- and high-velocity impact, DIC, high-speed cameras). Dinendra does all numerical modelling.
- **Material:** printed TPU (candidate Ultimaker TPU 95A). Placeholder neo-Hookean model: E = 67 MPa, nu = 0.49, giving C10 = 11.2416, D1 = 0.001791 (the run scripts compute them from E and nu exactly as the baseline did). Density 1.22e-9 t/mm³. No rate dependence, no Mullins.
- **Assigned load case:** in-plane quasi-static compression at 5 mm/min (must stay 5 mm/min).
- **Original scope statement:** RHC against HHC-2 at equal relative density, bare core. The HHC work in December extended this to HHC-1, HHC-2 and HHC-3.
- **Schedule:** experiments from mid-November 2026, weekly Tuesday meetings (8 December meeting cancelled; results to be reported to Lomazzi), completion target April 2027. Coupon curves expected from Lomazzi at 5 and 500 mm/min.
- **Weaknesses of the IAC paper the journal paper must fix:** mass not controlled between geometries (3 to 5.6 times), unreliable relative densities, HHC description not matching the figures, oversimplified sandwich model, unrealistic "low-velocity" impact, no mesh convergence, no energy checks, no validation.

---

## 2. The baseline run: `PS_v5_C30_tie_t161_ctrl_12`

The reference setup for every hierarchical run. Run on 23 November 2026, 21:03:50 to 21:38:51 (35 min), in `D:\Temporary`.

### 2.1 Model

| Item | Setting |
|---|---|
| Script | `Codes/build_planestrain_closed.py` (from-scratch builder, one closed part, no model dependencies) |
| Geometry | RHC, pointy-top hexagons, load along Y. D = 9.393 mm across flats, T = 1.608 mm, pitch 11.0 mm, NX = 5, NY = 7, hole fillet R = 0.5 mm |
| Closing plates | 1 mm solid plate top and bottom, same part and same face as the lattice |
| Envelope | W = 56.608 mm, lattice height H = 57.1577 mm, total height with plates 59.1577 mm |
| Relative density | 30.0% of the envelope, plates included (solid area 1005.4 mm², model mass 1.22656e-6 t) [Certain]. Lattice alone: about 27.1% |
| Analysis type | Plane strain, depth 1 mm (forces are per 1 mm depth) |
| Element | CPE4H (hybrid, full integration) |
| Mesh | 0.5 mm in-plane [Certain]. The script in the repo now reads `INPLANE_SIZE = 0.25` (commit of 24 November); whether a 0.25 mm run was done is [Unverified] |
| Material | Neo-Hookean, C10 = 11.2416, D1 = 0.001791 |
| Platens | Two discrete rigid wires with reference points; bottom fixed, top moves at 5 mm/min; lateral motion fixed |
| Platen link | `PLATEN_LINK = 'TIE'`: plate outer face tied to the platen (no contact search, needs GAP_TOP = GAP_BOT = 0) |
| Core self-contact | Surface `S_HC`, penalty friction 0.3, hard normal |
| Step | `DYNAMIC_QS` (implicit dynamic, quasi-static application), nlgeom on |
| Travel | COMPRESS = 30 mm, step time 360 s, 52.4 to 52.5% nominal strain |
| Increments | INIT_FRAC = MAX_FRAC = 1e-3 (max increment 0.36 s), MIN_FRAC = 1e-9, MAX_NUM_INC = 20000 |
| Output | Field 100 intervals, history 400 intervals; ALLAE, ALLIE, ALLKE, ALLSD, ALLWK, ALLFD, ETOTAL; U and RF of both platen RPs |

### 2.2 The three stabilization lines

The baseline used three lines added by hand to the .inp (the baseline build script does not write them) [Certain]:

```
*Contact Controls, slave=S_HC, master=S_HC, stabilize
*Controls, parameters=time incrementation
, , , , , , , 15, , ,
```

- `I_A = 15` had no effect in the baseline (zero cutbacks). The contact stabilization carried the run. [Certain]
- **The HHC run scripts write these lines themselves** (keyword block inserted after `*Dynamic`) and check the written .inp for them. No hand editing is needed for HHC runs. [Certain, confirmed in the r1 .inp and .msg]

### 2.3 Results

Solver: 1000 increments, 0 cutbacks, 1123 iterations, completed successfully. Zero negative-eigenvalue and zero excessive-distortion warnings.

| Check | Value |
|---|---|
| AE/IE | 1.74%, flat across the run |
| KE/IE | about 0 |
| SD/IE (stabilization) | 0 until 30% strain; 0.003% at 36%, 0.043% at 40%, 0.213% at 45%, peak 0.355% at 52.3% |
| ETOTAL | −1.75 mJ, 0.31% of internal energy |
| Platen force balance | max abs(RF_top + RF_bot) = 1.91e-6 N against a 28.4 N peak |

Undamped reference `PS_v5_C30_tie_t161_ctrl` aborted at 38.02% strain; curves identical to five decimals up to 33.5% strain. So the stabilization only acts once walls close. [Certain]

| Quantity (per 1 mm depth) | Value |
|---|---|
| Knee | about 10% strain, 0.320 MPa |
| Plateau | 12 to 50% strain, mean 0.375 MPa, range 0.335 to 0.474 MPa |
| Densification strain | 50.2% (peak energy-absorption efficiency 0.352) |
| End of travel | 0.5064 MPa at 52.4% strain |
| Energy to 5 / 10 / 20 / 30% strain | 14.809 / 54.749 / 163.384 / 276.825 mJ |
| Total energy absorbed | 568.3 mJ, 0.817 J/g |
| Effective Poisson ratio | 0.66 at 1%, 0.52 at the knee, crosses zero at about 40%, −0.009 at the end |

### 2.4 Extraction

```
abaqus python extract_results.py <job>.odb
```
with `H`, `W`, `GAP_TOP = 0.0`, `MASS_T` set per run (baseline: H = 57.1577, W = 56.608, MASS_T = 1.2265560E-06). Outputs `<job>_history.csv` and `<job>_lateral.csv`; `plot_results.py` plots them.

### 2.5 What the baseline still lacks

- Mesh check at 0.25 mm [Unverified whether run].
- The "Plane-Strain Compression Study: Record of Work" Claude Docs artifact predates the TIE and 30% runs and was never updated.

---

## 3. Run history before the HHCs

### 3.1 October: Abaqus/Explicit 3D and the plane-strain slice (dropped)

- 3D STEP patch, C3D8R, rigid platens, general contact, friction 0.3, mass scaling. Inertia dominated at 1000 mm/s; hourglass energy 15 to 17% of IE.
- Plane-strain slice mesh study (AE/IE 0.222 / 0.106 / 0.058 at 0.50 / 0.33 / 0.25 mm; energy to 3% within 5%).
- Long runs killed by external SIGTERM (Windows Modern Standby matched one kill).
- Explicit at 5 mm/min impractical (about 13,500 h). Decision: Abaqus/Standard implicit. [Certain]

### 3.2 November: Abaqus/Standard implicit, plane strain

| Run | Geometry | Platen link | Outcome |
|---|---|---|---|
| Open core, 0.5 mm | RHC, no plates | Contact | Lean near 27% strain, 17% stress drop |
| Open core, 0.25 mm | same | same | +2.3% step instead: the lean is mesh dependent |
| Closed core, full-face contact | RHC + plates | CONTACT | Chattered from increment 1 |
| `PS_v5_C30_cls_m05` | closed, 20.6%, T = 1 mm | FINGERS | Completed about 35% strain; AE/IE 4 to 5% |
| `PS_v5_C30_tie_t161_m05` | closed, 30%, T = 1.608 | TIE | Aborted 38.20%: self-contact penetration, then divergence |
| `PS_v5_C30_tie_t161_ctrl` | same | TIE | Aborted 38.02%; undamped reference |
| **`PS_v5_C30_tie_t161_ctrl_12`** | same | TIE | **Baseline, completed 52.4%** |

### 3.3 Late November: Prony series (deferred)

Lomazzi asked for a TPU Prony series; the user deferred it ("let this be as it is"). No Prony constants in use. Reference: "Prony series of TPU.pdf" (Polymers 2022, 14, 5285; small-strain DMA on film, a caveat for printed TPU 95A). [Certain]

---

## 4. Hierarchical geometry (2 to 7 December)

### 4.1 What was decided

- Each HHC patch is the RHC patch with an HHC insert fused into every cell: one part, one face, one material. All 32 cells filled (22 full + 10 half cells clipped at the plates).
- Inserts reconstructed from `FLEX_H1/H2/H3.stp`, scaled by s = D/10. Web factor k = 1.2 (ring walls and spokes 0.588 mm).
- Host wall T = 1.2 mm, pitch 11.001 mm, D = 9.801 mm.
- Slot corners: sharp in the locked geometry scripts (`SLOT_FILLET = 0.0`; R = 0.15 was rejected on looks). **From run r2, the HHC-1 run script uses R = 0.05 mm** to remove the corner singularity that ended r1 (Section 5). The geometry-only scripts in the repo are unchanged.

### 4.2 Locked parameters

Common: D = 9.801, T = 1.2, pitch 11.001, NX = 5, NY = 7, PLATE_T = 1.0, INS_SCALE = D/10, WEB_FACTOR = 1.2. Patch 56.2050 × 59.1629 mm (lattice height 57.1629 mm). Bounding box: x 0 to 56.2050, y −1.0 to 58.1629.

| | Rings (centre apothem, unscaled) | Core apothem | Slots per cell |
|---|---|---|---|
| HHC-1 | 4.0 | 3.0 | 12 |
| HHC-2 | 4.0, 2.75 | 2.0 | 18 |
| HHC-3 | 4.0, 2.75, 1.5 | 0.75 | 24 |

Self-check results [Certain]:

| | Loops | Face area (mm²) | rho lattice | rho with plates |
|---|---|---|---|---|
| RHC at T = 1.2 (reference) | — | — | 0.2063 | — |
| HHC-1, sharp corners (r1) | 344 | 2178.3632 | 0.6430 | 0.6551 |
| HHC-1, R = 0.05 (r2) | 344 | 2179.6026 | 0.6434 | 0.6555 |
| HHC-2 | 516 | 2068.7520 | 0.6089 | 0.6221 |
| HHC-3 | 688 | 1991.7096 | 0.5849 | 0.5990 |

The HHC-1 geometry built correctly in Abaqus (one face, bounding box and area exact, 8 December). HHC-2 and HHC-3 have not been reported back from Abaqus at T = 1.2. [Unverified]

### 4.3 Hierarchy rule (for the methods section)

Module m = D/20 (0.490 mm), web thickness t = k·m = 0.588 mm. Ring centre apothems c_i = 8m − 2.5m(i − 1). Innermost gap g_in = 1.5m for N = 1, m for N ≥ 2; a_core = c_N − m/2 − g_in. A_ins = 2√3 [a_core² + 2t(Σc_i + a_h − a_core − N·t)], a_h = D/2; φ = A_ins / A_h. rho_HHC = 1 − (D/p)²(1 − φ). (Draft methods wording is in the 7 December version of this file.)

### 4.4 IAC paper against the CAD

- HHC-2 middle ring: IAC says 5 mm, CAD gives 5.5 mm. Open.
- IAC RHC wall 1 mm vs FLEX CAD matrix wall 0.5 mm. Open.
- Do not reuse the IAC relative densities (0.121, 0.679, 0.494, 0.389).
- The new design breaks the IAC "spokes equal wall" rule (0.588 vs 1.2 mm); the paper must say so.

---

## 5. HHC run log

### Run settings common to all HHC runs (unless an entry says otherwise)

Baseline setup of Section 2 (TIE, DYNAMIC_QS, CPE4H, neo-Hookean, friction 0.3, 30 mm at 5 mm/min, 0.36 s max increment, same outputs, the three stabilization lines written by the script). Mesh: quad-only medial axis, global seed 0.30 mm, every slot edge seeded at 0.13 mm. Run from the Abaqus Command window in `E:\temporary`:
```
cd /d E:\temporary
abaqus job=<job> datacheck cpus=4 interactive
abaqus job=<job> continue cpus=4 interactive
```
Progress: `Get-Content E:\temporary\<job>.sta -Wait -Tail 20` in PowerShell. Finished when the .sta ends with "COMPLETED SUCCESSFULLY" or "HAS NOT BEEN COMPLETED" and the .lck file is gone.

### 5.1 Run 1: `HHC1_planestrain_tie_r1` (8 December 2026) — FAILED at 12.3% strain

**Changes vs baseline:** HHC-1 geometry (sharp slot corners), HHC mesh. Script `HHC1_planestrain_tie_r1.py`.

**Model** [Certain]: 154,349 CPE4H elements (0 triangles), 167,298 nodes, 486,929 equations. 1,365 elements flagged distorted before the run (angles 19.6° to 45°, at slot corners; no nodes adjusted by tie or contact). Mass 2.6576028e-6 t. Data check clean apart from that warning.

**Outcome** [Certain]:

| Item | Value |
|---|---|
| Started / wallclock | 12:01:11, 13,920 s (3 h 52 min) |
| Last converged increment | 235, step time 84.6 s = 7.05 mm travel = **12.3% nominal strain** |
| Cutbacks | 0 up to increment 235; 11 on increment 236, from 0.36 s to the 3.6e-7 s minimum |
| Iterations | 709 total; 3 to 9 per increment (baseline: about 1.1) |
| Severe discontinuity iterations | intermittent from about increment 200 (10.5% strain) |
| Negative eigenvalue warnings | 41, first at increment 231 (about 12.1% strain) |
| Excessive distortion | on attempts 4 to 11 of increment 236, up to 79 integration points |
| Termination | "time increment required is less than the minimum specified"; residual force reached 3.6e3, solution diverging |
| Self-contact | converged on every iteration (penetration errors about 1e-9 mm): **not the cause** |
| CPU | 19,023 s total, of which 8,765 s system time (46%, high for a direct solver) |

**Findings:**
- The 48 elements that distorted all sit at the **spoke–ring junctions**, 3.3 to 4.3 mm from the cell centre along the spoke diagonals: the sharp re-entrant corners where the inner slots meet the ring and spoke. They are concentrated in the central cells of rows 2 and 3 (x about 17 to 28 mm, y about 15 to 28 mm). [Certain]
- **None of the 48 was among the 1,365 elements flagged before the run.** Initial mesh quality was not the cause; the elements were sheared to failure by deformation concentrating at the sharp corners. [Certain]
- The largest displacement increments in the failing increment were in the host wall between two cells of row 1 (nodes 80403, 80440): where the collapse mode starts. [Certain]
- Mechanism: at about 12% strain the central cells start to collapse (the RHC baseline knee was at about 10%). The sharp corners concentrate the deformation into a few elements, they invert, and the implicit solver cannot step through the bifurcation. [Likely]
- The contact stabilization in the baseline does not help here, because contact is not the problem. [Certain]
- Usable results: the .odb (608 MB) holds the response to 12.2% strain (linear rise, knee, energies). **Not yet extracted.** Constants: H = 57.1629, W = 56.2050, GAP_TOP = 0.0, MASS_T = 2.6576028E-06.

**Decision for the next run** (8 December, agreed with the user): option 1, a small slot-corner fillet. It is a geometry change, so the analysis settings stay identical to the baseline. Options set aside for now, because they change the baseline setup and the RHC would have to be rerun with them:
- dynamic application `MODERATE_DISSIPATION` instead of `QUASI_STATIC` (inertia helps through buckling);
- global stabilization (static step with a damping factor; ALLSD/ALLIE must then be shown small).

### 5.2 Run 2: `HHC1_planestrain_tie_r2` (8 December 2026) — FAILED at 6.8% strain

**Changes vs r1 (only these):**
- `SLOT_FILLET = 0.05` mm on every slot corner (r1: 0.0). The fillet fits every slot, including the clipped half-cell slots.
- The slot-edge seed picks straight edges and fillet arcs: 2,752 edges (r1: 1,376).
- Face area 2179.6026 mm² (+0.06%), rho 0.6434 lattice / 0.6555 with plates.

Script `HHC1_planestrain_tie_r2.py`. The data check was run from the CAE Job Manager by accident (20:44); the analysis was then started from the command line with `continue` on the same input. Both used the same .inp, so this has no effect. [Certain]

**Model** [Certain]: 180,084 CPE4H elements, 194,150 nodes, 683,560 variables. **238 elements flagged distorted before the run (r1: 1,365)**: the fillets fixed the initial corner quality. Mass 2.6593218e-6 t. Expected data-check warning present: "no initial stabilization ... minimum clearance 0.15612 is greater than the damping range 0.11287".

**Outcome** [Certain]:

| Item | Value |
|---|---|
| Started / wallclock | 20:49:01, 4,991 s (1 h 23 min) |
| Last converged increment | 130, step time 46.8 s = 3.90 mm travel = **6.8% nominal strain** (r1: 12.3%) |
| Increments 1 to 130 | no cutbacks, 1 to 4 iterations each (r1 at the same strain: 2), no warnings |
| Failing increment | 131: negative eigenvalue from its first iteration (first and only negative-eigenvalue warnings of the run: 37), 8 iterations with the residual oscillating without converging, then 11 cutbacks to the 3.6e-7 s minimum |
| Excessive distortion | attempts 5 to 7 of increment 131: 7,704, then 831, then 28 integration points |
| Termination | "time increment required is less than the minimum specified"; solution diverging |
| Self-contact | **no penetration or contact messages in the whole .msg**: no slot had closed by 6.8% strain |
| CPU | 6,956 s total, of which 3,591 s system time (52%) |

**Findings:**
- **The r2 failure was a meshing artefact, not the r1 buckling mode.** [Likely] Evidence [Certain]:
  - r1 showed no instability at all at 6.8% strain; a 0.05 mm fillet cannot move a cell-buckling point from about 12% to 6.8%.
  - r2's mesh had far smaller elements: smallest edge 0.0047 mm (r1: 0.015 mm); 3,973 elements with an edge under 0.03 mm (r1: 338). The 0.05 mm fillet arcs (0.05 to 0.1 mm long) were seeded at 0.13 mm with curvature refinement, which chopped them into tiny elements. This was an error in the r2 script.
  - In the failing increment, each cutback attempt distorted a different region (attempt 5: x 10.7 to 28.5 mm, y 26 to 44 mm; attempt 6: x 33.9 to 43.8 mm; attempt 7: one small spot), the signature of Newton divergence on ill-conditioned tiny hybrid elements, not of one collapse mode.
- **No rotation in the r2 .odb** (checked by the user). Expected either way: the r2 instability began inside the failed increment, and the .odb stores only converged increments. [Certain]
- **r1 mechanism confirmed:** the user saw the plug rotation in the r1 .odb. r1 had 5 converged increments (231 to 235) after the first negative eigenvalue, so the mode was saved. The rotation shears the spoke–ring corners, which is where r1's elements failed. [Certain for the rotation; Likely that it caused the failure]
- Contact is excluded as a cause in both runs (r2 had no contact messages at all). [Certain]
- An earlier version of this entry read r2 as the same bifurcation as r1 in another cell; that reading was wrong and is withdrawn.
- Usable results: the r2 .odb (429 MB) holds the response to 6.8% strain. MASS_T = 2.6593218E-06, H = 57.1629, W = 56.2050, GAP_TOP = 0.0. Not yet extracted. Overlaying r1 and r2 up to 6.8% would show whether the fillet changed the pre-buckling response (expected: negligible).

### 5.3 Run 3: `HHC1_planestrain_tie_exp_r3`, Abaqus/Explicit — script ready, NOT YET RUN

**Decision (user):** run HHC-1 directly in Explicit, keeping geometry, material, friction, TIE, BCs and travel. If HHC-1 runs, the RHC is expected to run too, so no RHC Explicit run for now. The implicit options (imperfection, MODERATE_DISSIPATION) are set aside.

**User's reasons, assessed:** TIE removes the platen contact problems of October (flush platens, 18 intersections) [Certain]; the closed plates remove lateral sliding [Certain]; true 2D CPE4R removes the depth hourglass modes of the October 50 mm single-layer C3D8R slice (element aspect up to 200), the first suspect for the October energy event [Likely]. Unchanged by 2D: the stable increment is set by element size, and CPE4R still has in-plane hourglass modes. [Certain]

**Lessons from the October/November Explicit runs and what is done now:**

| October/November | Now |
|---|---|
| 1000 mm/s: KE/IE 1.3, invalid. Rate study (constant speed): KE/IE 0.264 / 0.047 / 0.018 at 212 / 85 / 53 mm/s | Average 85 mm/s or lower, smooth start; KE/IE gate below 5% |
| Flush platens gave 18 surface intersections | TIE, no platen contact |
| Amplitude end time differed from step time; RP DOFs not fixed in every step | Script sets amplitude time = step time and fixes all RP DOFs in the initial step |
| 50 mm-deep single-layer C3D8R slice: ALLAE/IE 0.222 / 0.106 / 0.058 at 0.5 / 0.33 / 0.25 mm (4 elements across the 1 mm wall) | 2D CPE4R, enhanced hourglass; webs 0.588 mm at 0.13 mm = about 4.5 elements across, so expect ALLAE/IE near 5% [Likely] |
| ALLAE went negative at 12.4% strain (energy event at 13.8%, buckling onset), never fully diagnosed | Main remaining risk, because HHC-1 buckles near 12% too. Watch the sign of ALLAE and ETOTAL; fallback CPE6M (modified triangles, no hourglass) |
| Mass scaling added +122% to +164% mass | r1 mesh at target 5e-8 s adds 0.9% (13,242 elements scaled) [Certain, computed from the r1 .inp] |
| SIGTERM kills: closed command window, Windows sleep | Run from the Abaqus Command window, keep the PC awake |
| Restart patch overwritten by the data check (Claude's bug) | Any keyword additions written into the model keywords at build, as with the stabilization lines |
| Energy drift in long single-precision runs | Double precision |

**Mass-scaling options on the r1 mesh** [Certain, computed; characteristic length approximated from the element geometry]: unscaled stable increment 1.55e-8 s (smallest element 0.015 mm, wave speed 9.7e5 mm/s). Target 5e-8 s: 0.9% added mass. 1e-7 s: 38%. 2e-7 s: 345%. The r2 mesh is worse (unscaled 4.9e-9 s; 2.8% added at 5e-8 s).

**Agreed settings (user, 9 December):** pilot to **20% nominal strain**, **60 mm/s**, **restart requests on**, **r1 geometry** (sharp corners).

| Item | r3 setting |
|---|---|
| Script | `HHC1_planestrain_tie_exp_r3.py` (geometry, mesh seeds, part, platens and assembly code identical to r1) |
| Geometry / mesh | r1: sharp slot corners; 0.30 mm global, 0.13 mm on all 1,376 slot edges (r1 gave 154,349 elements) |
| Element | CPE4R, Explicit library, enhanced hourglass control, distortion control default (on for hyperelastic) |
| Material | unchanged (C10 = 11.2416, D1 = 0.001791, rho 1.22e-9) |
| Contact | general contact, included pair S_HC self only; same property (penalty friction 0.3, hard normal) |
| Platens / BCs | TIE as before; bottom RP fixed; top RP U1, UR3 fixed; top V2 = −60 mm/s with a smooth-step ramp over 0.01 s, then constant |
| Travel / step | 11.4326 mm = 20% of H = 57.1629 mm; step time 0.19554 s |
| Mass scaling | semi-automatic, at the beginning, below minimum, target 5e-8 s (about 0.9% added mass expected) |
| Increments | about 3.9e6 |
| Precision | double: set on the command line with `double=both` (the CAE job setting is not used for command-line runs) |
| Restart | 40 intervals, overlay (written into the model at build, so the data check cannot drop it) |
| Output | field U, V, RF, S, LE (100 intervals); history ALLAE, ALLIE, ALLKE, ALLSE, ALLVD, ALLDC, ALLFD, ALLWK, ETOTAL and platen U1, U2, RF1, RF2 (1000 intervals) |
| Dropped (Standard only) | `*Contact Controls ... stabilize`, `*Controls` I_A line, CPE4H; the script checks the .inp does not contain them |

Commands (Abaqus Command window, `cd /d E:\temporary`):
```
abaqus job=HHC1_planestrain_tie_exp_r3 datacheck cpus=4 double=both interactive
abaqus job=HHC1_planestrain_tie_exp_r3 continue cpus=4 double=both interactive
abaqus job=HHC1_planestrain_tie_exp_r3 recover cpus=4 double=both interactive   (only if the run is killed)
```

**Gates:** KE/IE < 5% (where IE > 5% of its maximum), ALLAE/IE < 5% (10% if defended) and ALLAE never negative, |ETOTAL|/IE < 1%, PERCENT CHNG MASS about 1%. Also check ALLDC (distortion control) and ALLVD (bulk viscosity) stay small.

**Run time:** [Guessing] roughly 10 to 25 h, from the October slice rate.

**What to look for:** whether the plug rotation (about 12% strain in r1) passes without an energy event; the force–displacement curve against r1 up to 12% (should agree closely if inertia is small).

## 6. Plan

1. Build r3 in CAE, check the printout, data check, then run (Section 5.3).
2. Check the Explicit run against the energy gates; extract the response through the plug-rotation event.
3. Extract r1 (to 12.2%) and r2 (to 6.8%) for the report to Lomazzi; overlay them.
4. If HHC-1 runs through: write the HHC-2 and HHC-3 run scripts on the same pattern (fillet decision carries over).
5. Settle the comparison basis (Section 7) before the paper's comparison is framed.

---

## 7. Conflicts still to settle

1. **Baseline geometry differs from the HHC host.** Baseline RHC is D = 9.393, T = 1.608 (30% with plates); the HHC host is D = 9.801, T = 1.2. A new RHC run at D = 9.801, T = 1.2 with the baseline setup is needed for a like-for-like comparison. Not decided.
2. **Densities are not equal.** RHC lattice 0.206 against 0.643, 0.609, 0.585. HHC-1 with plates is 65.5% against the baseline's 30.0%, so its forces are higher partly from mass alone. Equal density cannot be reached by thinning T or webs alone: the HHC-1 solid core alone fills 36% of each hole, so the HHC-1 lattice density stays near 0.49 even with zero-thickness webs [Certain, from the closed-form density]. Options: normalise by density, redesign the inserts (core size, k), or raise the RHC density.
3. **Mesh.** Baseline 0.5 mm; HHCs 0.30 / 0.13 mm. The RHC comparison should ideally use a matching size.
4. **Fillet consistency.** From r2 the HHC-1 slots have R = 0.05 mm fillets. Any RHC re-baseline and the HHC-2/HHC-3 runs should state their corner treatment explicitly.

---

## 8. Open items

| # | Item | Owner |
|---|---|---|
| 1 | Run r3 (Explicit, 20% strain) and report | Dinendra |
| 2 | Extract r1 (to 12.2%) and r2 (to 6.8%) for the report to Lomazzi | Dinendra |
| 3 | Decide RHC re-baseline at D = 9.801, T = 1.2 | Dinendra / Lomazzi |
| 4 | Decide equal-density strategy | Dinendra / Lomazzi |
| 5 | HHC-2 and HHC-3 run scripts (after HHC-1 runs through) | Claude |
| 6 | Report the HHC-2 and HHC-3 geometry printouts at T = 1.2 | Dinendra |
| 7 | 0.25 mm mesh check of the baseline (status unknown) | Dinendra |
| 8 | HHC-3 `MIN_SLOT_AREA` (0.0 or 0.1) | Dinendra |
| 9 | Confirm HHC-2 middle ring diameter (5.5 vs 5 mm) and flexural-specimen wall (1 vs 0.5 mm) with the CAD author | Dinendra |
| 10 | Prony series (deferred); TPU coupon data at 5 and 500 mm/min | Lomazzi |
| 11 | Printability of 0.44 mm slots, 0.588 mm webs and 0.05 mm corner radii in TPU 95A | Lomazzi |
| 12 | Commit `HHC1_planestrain_tie_r1.py`, `_r2.py` and `_exp_r3.py` to the repo (not yet committed) | Dinendra |
| 12a | Run the data check from the command line only (r2's was started from the CAE Job Manager by accident; harmless) | Dinendra |
| 13 | High system time (r1 46%, r2 52% of CPU): possibly disk I/O; check if run time becomes a problem | Dinendra / Claude |
| 14 | Validation against experiment: nothing validated yet | both |

---

## 9. Working conventions

- **Handoff rule (standing, every chat in this project):** after each run's results are checked, completed or failed, update this file: run name and date, changes from the previous run, outcome, findings with confidence tags, next direction and changes, refreshed Section 0 and open items. Master copy in the project docs at `claude/handoff.md`; also sent in the chat.
- Edit only what is asked in scripts; no extra features. Give exact line-by-line changes when asked.
- When the user sets a plan, build it; raise disagreements, but do not substitute a different plan.
- Show a PNG and wait for confirmation before writing a geometry script.
- Use [Certain] / [Likely] / [Guessing] where confidence matters.
- **Run files now live in `E:\temporary`** (earlier runs: `D:\Temporary`). Reachable through the desktop app when the user adds that folder; the user grants access to that folder only.
- Run scripts: File > Run Script in an empty CAE database; `SUBMIT = False` writes the .inp and .cae; the job is run from the Abaqus Command window.
- Abaqus 2020 Python 2.7 quirks: star imports shadow `sum` and other built-ins (restored in all scripts); command-line jobs do not appear in the CAE Job Monitor; the kernel command line is the `>>>` tab of the message area.
- Repo: `DinendraAV/Hierarchical-Architected-Honeycombs`; scripts in `Codes/`, HHC geometry in `Codes/Geometry_codes/`. No PDFs, ODBs or employer material in the repo.
