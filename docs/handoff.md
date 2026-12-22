# Handoff: Hierarchical Honeycomb Journal Paper (numerical side)

Last updated: 22 December 2026: HHC-2 r1 to r4 done and compared, including the CPE6M run (5.7 to 5.10). Earlier, 17 December: meeting follow-up (print material Flexible 80A V2, STLs sent, repo up to date, material model unchanged until Lomazzi's card; 5.6); HHC-2 run 1 script built with the HHC-1 r4 setup (5.7), not yet run.
First prepared: 7 December 2026. Covers everything from the start of the project (October 2026).

Master copy: project docs, `claude/handoff.md`. It is updated after every run is checked, whether the run completed or failed (Section 9).

Sources: the project chats, the project export of 2 November, the project memory, the GitHub repo `DinendraAV/Hierarchical-Architected-Honeycombs` (last commit 2 December, "Added new geometry-gen scripts"), and the run files in `E:\temporary`.

Tags: [Certain] = read from run files, scripts or the repo. [Likely] = inference, not confirmed. [Unverified] = not confirmed from any source; check before relying on it.

---

## 0. Where things stand

1. **Baseline analysis setup is fixed.** Prof. Lomazzi chose run `PS_v5_C30_tie_t161_ctrl_12` (RHC, closed core, TIE platens, Abaqus/Standard implicit dynamic quasi-static, contact stabilization on core self-contact). It is the default for every run of every HHC specimen. Only the mesh (geometry dependent) differs. (Decided 7 December.)
2. **HHC-1 failed twice in implicit** (Section 5). r1 (sharp corners) stopped at 12.3% strain at a real buckling mode: the user confirmed the **plug rotates on its spokes** in the r1 .odb. r2 (0.05 mm corner fillets) stopped at 6.8% from a **meshing error**: the fillet arcs were seeded like straight edges and produced 3,973 elements under 0.03 mm (smallest 0.0047 mm).
3. **Inference:** implicit quasi-static cannot pass the plug-rotation bifurcation at about 12% strain in the perfect geometry. [Likely]
4. **Decision (9 December, user): run HHC-1 directly in Abaqus/Explicit**, without changing geometry (locked r1 design, sharp corners), material, friction, TIE or BCs. Explicit needs a different element (CPE4R), mass scaling and a shorter step time. The RHC is not rerun in Explicit for now (user's call). Run 3 (Section 5.3) **passed the 12% plug-rotation point that stopped implicit r1** and reached 14.0% strain before being interrupted from outside (no Abaqus error). Results to 13.8% are in the .odb; restart point at 13.8%.
5. **HHC-1 r4 (Explicit, 350 mm/s) completed and passed every gate (5.4).** **HHC-2 r1 with the exact r4 setup completed (17 December, 4 h 45 min, 20% lattice strain; 5.7)**: all gates pass, but ALLAE/ALLIE ends at 4.97%, rising. Per unit mass HHC-2 absorbs within 1.5 to 2.5% of HHC-1 to 19% strain. **HHC-2 r2 (10% mesh pilot, global seed 0.25 mm; 5.8) completed: the mesh barely changed (+0.9% elements), so ALLAE/ALLIE barely moved (2.72 → 2.66% at 9.66%).** EASEDEN (18 December) puts the hourglass energy at the spoke–host-wall junctions at the hole corners and along the spokes; the top 1% of elements hold 52% of it. **HHC-2 r3 (spoke edges 0.10 mm, 20%; 5.9) lowered ALLAE/ALLIE only from 4.97 to 4.66% at the end; force within 1.4% of r1, so the response is mesh-insensitive.** **HHC-2 r4 (CPE6M; 5.10) completed: ALLAE/ALLIE 1.17% at the end, force 1.5 to 4.5% below CPE4R, same curve shape, but 118% added mass and about 16 h.** **Next (user, 22 December): HHC-3 with the CPE4R setup (5.11). r1 uses a 3.5e-8 s mass-scaling target, lowered from 5e-8 s after a first data check gave 22.6% added mass; completed to 20%. ALLAE/ALLIE passes 5% at 12.6% specimen strain and ends at 6.30%. Energy per mass of HHC-1, 2 and 3 agrees within 1.7% at the end: no ranking.** Next proposed: the RHC at T = 1.2 with the same setup.
6. **Still unresolved** (Section 7): the baseline RHC is at T = 1.608 / 30% density while the HHC host is at T = 1.2 and HHC-1 is at 65.5% (with plates). The HHC-1 curve is not a like-for-like comparison with the baseline curve.
7. **Print material (17 December): Formlabs Flexible 80A Resin V2**, an SLA photopolymer elastomer, not a TPU [Certain, Formlabs product page]. The placeholder neo-Hookean (E = 67 MPa, from the TPU 95A datasheet) stays until Lomazzi's material card (his instruction). Feature sizes sit below Formlabs' design limits for this resin (Section 8, item 11).

---

## 1. Project definition

- **Goal:** journal paper that fixes the weaknesses of the IAC 2025 conference paper on biomimetic hierarchical honeycombs (Dinendra's master-thesis work). Supervisor: Prof. Luca Lomazzi, PoliMi, Mechanical Engineering.
- **Division of work:** Lomazzi runs all experiments (quasi-static compression, low- and high-velocity impact, DIC, high-speed cameras). Dinendra does all numerical modelling.
- **Material:** specimens printed in **Formlabs Flexible 80A Resin V2** (SLA resin; decided by 17 December; earlier candidate Ultimaker TPU 95A, FDM). Placeholder neo-Hookean model, kept until Lomazzi's material card: E = 67 MPa, nu = 0.49, giving C10 = 11.2416, D1 = 0.001791 (the run scripts compute them from E and nu exactly as the baseline did). Density 1.22e-9 t/mm³. No rate dependence, no Mullins.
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

**From 15 December: `extract_results_v2.py` and `plot_results_v2.py`** (in `E:\temporary`; to be committed to `Codes/`). Run-agnostic: nothing to edit per run.
```
abaqus python extract_results_v2.py <job>.odb            (closed core; add --plate 0 for an open core)
python plot_results_v2.py <job> [<job2> ...] [--strain lattice]
```
- Reads width, specimen height, gaps, depth, density and mass from the .odb; Standard or Explicit; history output, or the field frames when the history is missing (killed Explicit runs), plus the Explicit .sta for kinetic and total energy.
- **Strain convention (agreed 15 December):** primary strain = compression / **specimen height including the plates** (59.1629 mm for the HHCs), matching the test. Lattice strain is measured from the plate–lattice interface nodes in every field frame (exact), else rescaled and flagged.
- Drops diverged points (|value| ≥ 1e20). CSV headers record solver, data source, heights, gaps, mass and the lattice-strain method.
- Plots: force–compression (specimen strain on top), stress–strain, energies (log), energy ratios with the 5% line, effective Poisson ratio; several runs overlaid.
- Tested 15 December against a mock .odb with known answers (mass, specimen and lattice strain, plate shortening, dropped point, Poisson ratio), in history and frames modes; **not yet run on a real .odb**.
- **First real use, 15 December (r1 and r3) — works.** Mass 2.6576 g, interface nodes 175 + 155, r1 history (1 diverged point dropped), r3 field frames + .sta. In specimen strain: work to 5% r1 88.18 / r3 87.85 mJ; to 10% r1 355.82 / r3 349.67 mJ (0.1339 / 0.1316 J/g); r1 ends at 11.92% specimen (12.34% lattice), r3 at 13.37% (13.85%). r1 AE/IE max 1.62%, SD/IE 1.13%; r3 KE/work max 0.19% (from 0.5% strain), about 1e-5 past 6%. Effective Poisson ratio 0.38 for both to about 6.5% specimen strain, then falls, earlier and faster in r3 (0.22 at 13.4%) than r1 (0.28 at 11.9%). Plots: `HHC1_r1_vs_r3_*.png` in `E:\temporary`. The user's Windows Python has no matplotlib (`python -m pip install matplotlib`).
- Numbers in this file from before 15 December (baseline knee 10%, densification 50.2%, r1 and r3 strains) are **lattice strains**; re-extract with v2 before any table in the paper.

Old scripts, kept for reproducing earlier numbers: `abaqus python extract_results.py <job>.odb` with `H`, `W`, `GAP_TOP`, `MASS_T` edited per run (baseline: H = 57.1577, W = 56.608, MASS_T = 1.2265560E-06); `plot_results.py` plots its CSVs. The copy in `E:\temporary` still has old constants (H 57.1577, W 56.0, GAP_TOP 0.05).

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

### 5.3 Run 3: `HHC1_planestrain_tie_exp_r3`, Abaqus/Explicit (9–10 December 2026) — INTERRUPTED at 14.0% strain, recoverable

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

**Outcome (status checked 15 December)** [Certain, from the .sta and the file list in `E:\temporary`]:

| Item | Value |
|---|---|
| Data check | clean; 3 harmless warnings (hourglass section-control note, OP=NEW ignored for general contact, 1,061 distorted elements at the sharp corners) |
| Added mass | **5.13%** for the whole run (my 0.9% estimate was low: Abaqus uses a smaller characteristic length for CPE4R) |
| Started | 9 December, 05:28 UTC (10:56 local per the .sta) |
| Last .sta line | 10 December, 00:43 UTC: increment 4,799,157, step time 0.1387 s = **14.0% nominal strain**, wallclock 18 h 46 min |
| How it stopped | the .sta just ends: no error, no "completed" or "not completed" line, and the .lck file is still there. The job was stopped from outside Abaqus (PC shutdown, sleep, update or closed window) [Likely] |
| Saved results | .odb (738 MB), 70 of 100 field frames, last at 0.13688 s = **13.8% strain**; history output to the stop |
| Restart point | restart number 1 (overlay) at 0.13688 s; restart files (.abq 306 MB, .pac, .sel, .stt, .mdl, .prt) present |
| Stable increment | 5e-8 s at the start; fell from about 7% strain (element 10701, 0.02 mm edge, spoke–plug corner, cell row 1, x = 44.6 mm) to 1.38e-8 s at 14% |
| Kinetic energy | about 0.002 mJ throughout; largest spike 0.0062 mJ at 12.8% strain |
| Total energy | −2.9e-4 mJ at 12.4% strain, step to −1.06e-3 mJ at 12.8%, then flat at about −1.1e-3 mJ |

**Findings:**
- **Explicit got past the point where implicit failed.** r1 stopped at 12.3%; r3 ran on to 14.0% with no instability. [Certain]
- The small kinetic-energy spike and the step in total energy at about 12.8% strain coincide with the expected plug rotation. Both are tiny in absolute terms; they need to be compared with ALLIE from the .odb before the energy gates can be called passed. [Likely]
- **The .odb history output is empty** (one point at t = 0): Abaqus/Explicit had not written its history when the job was killed. All energies (ALLIE, ALLAE, ALLDC, ALLVD) and the history RF/U are lost for r3. The 71 field frames survived. [Certain]
- **ALLAE/ALLIE (hourglass) and ALLDC cannot be checked for r3.** Only a run that finishes gives them.
- The falling stable increment at a sharp spoke–plug corner made the run slower than estimated: at the stop, about 16 h of wallclock remained to 20%.

**Force–displacement from the field frames** (`extract_frames.py`, written 15 December, run by the user) [Certain]:

| Strain | 0.5% | 2.6% | 4.6% | 6.7% | 8.7% | 9.7% | 11.8% | 12.8% | 13.8% |
|---|---|---|---|---|---|---|---|---|---|
| Top force (N per mm depth) | 5.6 | 29.0 | 53.5 | 78.5 | 99.6 | 104.8 | 113.4 | 116.9 | 122.4 |
| Stress (MPa) | 0.10 | 0.52 | 0.95 | 1.40 | 1.77 | 1.86 | 2.02 | 2.08 | 2.18 |

- Linear rise at about 11.5 to 12.2 N per 1% strain up to about 7%; **knee at about 8 to 9% strain (about 100 N, 1.8 MPa)**; slope then falls to 3.4 to 4.9 N per 1% between 9 and 12.8%, and rises again to 5.3 N per 1% from 12.8 to 13.8%. No load drop. [Certain]
- Work done on the patch: 81.9 mJ to 5%, **328.3 mJ to 10%** (0.1235 J/g), 578.5 mJ to 13.8%.
- **Inertia is negligible at 60 mm/s:** top and bottom platen forces agree within 0.64 N (0.5% of the peak); the curve is smooth (largest frame-to-frame second difference 0.75 N); kinetic energy in the .sta (at most 0.0062 mJ) is about 1e-5 of the work done; total energy −1.1e-3 mJ is about 2e-6 of it. [Certain]
- The knee at 8 to 9% comes before r1's first negative eigenvalue (12.1%); the run-time slowdown also started near 7%, when the spoke–plug corner element began to collapse. Whether the knee is the plug rotation needs the deformed frames 40 to 60. [Likely]
- Against the RHC baseline (not like-for-like, Section 7): energy to 10% 328.3 vs 54.7 mJ, per mass 0.1235 vs 0.0446 J/g.

**r1 (implicit, 5 mm/min) against r3 (Explicit, 60 mm/s)** — r1 extracted 15 December with `extract_results.py`; the copy in `E:\temporary` still had old constants (H = 57.1577, W = 56.0, GAP_TOP = 0.05, RHC mass), so its printed summary is wrong. Values below recomputed from the raw U and RF columns with H = 57.1629, no gap, MASS_T = 2.6576028e-6; the last r1 history point (RF = 9.6e25 N, the diverged increment) excluded. [Certain]

| Strain | 1% | 4% | 6% | 7% | 8% | 9% | 10% | 11% | 12% |
|---|---|---|---|---|---|---|---|---|---|
| r1 force (N) | 11.23 | 46.34 | 70.83 | 83.15 | 94.86 | 105.02 | 111.49 | 118.55 | 124.47 |
| r3 force (N) | 11.19 | 46.16 | 70.48 | 82.66 | 93.61 | 101.47 | 106.19 | 110.67 | 114.10 |
| r3 / r1 | 0.997 | 0.996 | 0.995 | 0.994 | 0.987 | 0.966 | 0.952 | 0.934 | 0.917 |

- Work to 5 / 10 / 12%: r1 82.2 / 333.3 / 468.5 mJ (0.0309 / 0.1254 / 0.1763 J/g); r3 81.9 / 328.3 / 454.5 mJ.
- r1 energy ratios at 12.3%: ALLAE/ALLIE 1.62%, ALLSD/ALLIE 1.13% (ALLIE 487.4 mJ).
- **Up to 7% strain the two agree within 0.6%**: Explicit at 60 mm/s with CPE4R reproduces implicit at the real 5 mm/min with CPE4H. Strong evidence that the speed-up does not change the pre-knee response. [Certain]
- **From about 8% r3 is softer, by 8.3% at 12%.** Inertia would make r3 stiffer, not softer, so the gap is not a rate effect. [Certain] Two candidates: (1) r3 takes the buckled (softer) branch near its real onset, while the implicit quasi-static operator's mass and damping terms keep r1's tangent positive definite past it (negative eigenvalues only at 12.1%), so r1 stays on the stiffer symmetric path [Likely]; (2) CPE4R hourglass or distortion-control softening at the collapsing spoke–plug corners [Possible; not checkable for r3, ALLAE lost]. Deciding evidence: r4's ALLAE/ALLIE and ALLDC/ALLIE, and the deformed shapes of r1 and r3 at about 10% (frame 50 in r3).

**Next (proposed 15 December, awaiting the user's decision): r4 = r3 with faster loading, to finish within 8 h.**
- User requirement: the run must complete in 8 h or less.
- Proposal: **speed only, about 300 mm/s** (5 times r3), everything else identical, including mass scaling fixed at the beginning (5.13%). Estimated run time about 7 h to 20% strain, from r3's measured rate (35 h total at 60 mm/s). [Likely]
- Why speed only and not updating mass scaling: with KE at about 1e-5 of the work, kinetic energy 25 times higher is still about 3e-4; updating mass scaling would add mass exactly at the collapsing corner elements, which are the critical region. [Likely]
- Validation built in: r4 must reproduce r3's curve (60 mm/s) up to 13.8%, and r1's (implicit, true 5 mm/min) up to 12%. Top–bottom force balance and KE/IE checked from the r4 history.
- r3 is not recovered; its frames serve as the 60 mm/s reference.

### 5.4 Run 4: `HHC1_planestrain_tie_exp_r4`, Abaqus/Explicit at 350 mm/s (15 December) — COMPLETED to 20% lattice strain

**Change vs r3 (only this):** platen speed 350 mm/s (r3: 60 mm/s). Chosen over the proposed 300 mm/s so the run ends before 19:30 the same day, for the meeting with Lomazzi. Everything else identical: r1 geometry with sharp corners, mesh, CPE4R enhanced, mass scaling fixed at the beginning (5e-8 s, 5.13% added mass), general contact, TIE, restart, double precision, travel 11.4326 mm (20% lattice, 19.3% specimen strain).

- Step time 0.03766 s. The 0.01 s smooth velocity ramp is unchanged, so it now covers 1.75 mm (about 3% specimen strain), not 0.3 mm as in r3.
- Estimated run time about 6 h (r3: 8.9e6 increments to 20% at 60 mm/s; at 350 mm/s about 1.5e6, at the measured 70 increments per second). [Likely]
- Expected KE/work about 3e-4 (34 times r3's). [Likely]
- **Checks:** reproduce r3 to 13.4% and r1 to 7.5% specimen strain; ALLAE/ALLIE and ALLDC/ALLIE from the history output; top–bottom force balance.
**Outcome (15 December)** [Certain, from the .sta and `extract_results_v2.py`]:
- Started 10:59 local. The Abaqus Command window was closed by accident at 12:27 (step time 0.01789 s, 7.9% lattice strain); recovered from the restart written at that same increment (`recover`, about 12:46); **completed successfully at 18:14**. 1,713,411 increments, 19,672 s solver wallclock. Stable increment fell from 4.5e-8 to 1.09e-8 s (corner elements 10701, 11476). Added mass 5.13%.
- **History output: kept from 0.01887 s (8.25% specimen strain) to the end, 500 points; the history between 0 and 0.0179 s was lost with the closed window** (only t = 0 survived). The extractor drew a straight line across that gap, so r4's force below 8.25% and its `work_mJ` are not valid; ALLIE and everything from 8.25% on are. For the plots the t = 0 row and the pre-gap lateral frames were removed (copies in Claude's workspace, originals unchanged in `E:\temporary`). Field frames 0 to 100 are all in the .odb, so the early part can be re-extracted from frames if needed.
- End: 19.32% specimen / 20.01% lattice strain; force 166.5 N per mm depth (2.963 MPa), still rising, no load drop. Force at 13 / 15 / 17 / 19% specimen strain: 120.2 / 132.3 / 147.9 / 163.5 N (stiffening after about 13%).
- **Energy gates (from 8.25% on) all pass:** ALLKE/ALLIE at most 4.0e-4; **ALLAE/ALLIE 2.7% at 10%, 3.7% at 15%, 4.3% at the end (rising, under 5%)**, never negative; ALLDC/ALLIE at most 9e-5; ALLVD/ALLIE at most 4.9e-4; ETOTAL −0.012 mJ against ALLIE 1074 mJ. Platen force balance within 1.5 N. ALLIE and external work agree within 1%.
- **r4 (350 mm/s) reproduces r3 (60 mm/s):** force within 0.7% from 8 to 13% specimen strain (e.g. 10%: 107.78 vs 107.80 N); effective Poisson ratio curves coincide (0.35 at 8.4% falling to 0.21 at 19%). The loading rate does not change the response. [Certain]
- Against r1 (implicit) r4 is lower by the same amount as r3 (0.947 at 10%, 0.927 at 11% specimen strain), so that gap is not a rate effect. Remaining candidates: element formulation (CPE4R vs CPE4H) and the buckled vs unbuckled path. Hourglass energy (2.7% of ALLIE at 10%) is small, though not negligible; a mesh-refinement or CPE4R implicit check would separate them. [Likely]
- Energy (ALLIE) to 10% specimen strain 349.6 mJ (r3 work 349.7, r1 355.8); to 15% 698.1 mJ; to 19% 1043 mJ.
- Plots: `HHC1_r1_r3_r4_*.png` in `E:\temporary`. For plotting elsewhere, trimmed r4 CSVs (t = 0 row and pre-gap lateral frames removed) are `HHC1_planestrain_tie_exp_r4_trimmed_{results,lateral,sta}.csv` in `E:\temporary`; plot with the prefix `HHC1_planestrain_tie_exp_r4_trimmed`.

**Next direction (proposed):** Explicit at 350 mm/s with this setup is validated for HHC-1 (rate independence shown, energy gates pass). Apply it to HHC-2, HHC-3 and the RHC at T = 1.2; consider going beyond 20% strain to densification; keep the PC awake and the window untouched; consider ALLAE/ALLIE approaching 5% at large strain (finer mesh or a check at 30% strain).

- Run commands as for r3, with `exp_r4`. Extract with `extract_results_v2.py`, plot with `plot_results_v2.py HHC1_planestrain_tie_r1 HHC1_planestrain_tie_exp_r3 HHC1_planestrain_tie_exp_r4`.

### 5.5 Material model, failure and the Prony series (15 December)

- **No yield, plasticity or failure can appear** in any run so far: the TPU is neo-Hookean (purely elastic, no damage, no rate dependence, no Mullins). The knee at about 8% is elastic buckling (plug rotation), not yield; the absence of a load drop comes from the dense (65.5%) insert carrying load after rotation; stiffening after about 13% is likely the onset of slot closure. [Certain for the model; Likely for the interpretation]
- Missing physics to state in the paper or test: strain stiffening at large local strains (neo-Hookean underestimates it; check LE at the corners in r4's last frame), viscoelasticity and hysteresis, Mullins softening, permanent set, and layer-interface tearing at sharp corners in printed parts (not representable in 2D).
- **Prony series (Lomazzi's request):** the paper in the project (Polymers 2022, 14, 5285) is a TPU film (E′ about 12 to 23 MPa over 1 Hz to 10 kHz, relaxation times about 1e-4 to 1 s) and gives its coefficients only as curves, so it does not transfer to printed TPU 95A at 5 mm/min. At 5 mm/min (360 s) Maxwell terms with τ well below 100 s are fully relaxed, so the quasi-static response is the long-term one. [Likely]
- **Conflict:** a Prony series makes the rate scaling of r3/r4 invalid (Explicit at 350 mm/s would see an artificial strain rate); a viscoelastic quasi-static run would have to run at the true 5 mm/min, which is impractical in Explicit and brings back the implicit buckling problem. [Certain]
- **Proposal to Lomazzi:** quasi-static runs stay rate-independent, with the hyperelastic model calibrated to his 5 mm/min coupon curve (the relaxed response); Prony terms are added for the 500 mm/min and impact cases. Ways to get Prony terms: (1) published relaxation or DMA data for printed TPU 95A in the seconds-to-hours range, fitted by least squares; (2) let Abaqus fit them from relaxation, creep or frequency data given directly in the material definition; (3) best: his coupons at 5 and 500 mm/min (inverse fit of 1 to 2 terms), plus one stress-relaxation hold (for example 10% strain, 10 to 30 min).

### 5.6 Meeting with Lomazzi (15 December) and STL files for printing

- **Outcome (user's report):** Lomazzi reviewed the HHC-1 runs and was pleased. He will print the specimens, run coupon tests and provide a **material card**; he asked for the specimens as STL files and suggested near-cubic specimens.
- **STL files (15 December):** made by `make_stl.py` (to be committed to `Codes/Helpers/`) from the project's own 2D geometry code, extruded to **55 mm** out of plane (specimens about 56 × 59 × 55 mm). In-plane x–y as in the models (load along y, origin at the bottom-left of the lattice, plates at y = −1 to 0 and 57.16 to 58.16), extrusion along z. Units mm, binary STL.

| File | Geometry | Solid area (mm²) | Volume (cm³) | Mass at 1.22 g/cm³ |
|---|---|---|---|---|
| `RHC_baseline_T1p608_extruded_55mm.stl` | baseline RHC, D = 9.393, T = 1.608, hole fillets R 0.5 | 1004.8 | 55.26 | about 67 g |
| `HHC1_extruded_55mm.stl` | locked HHC-1, T = 1.2, sharp corners | 2178.4 | 119.81 | about 146 g |
| `HHC2_extruded_55mm.stl` | locked HHC-2 | 2068.8 | 113.78 | about 139 g |
| `HHC3_extruded_55mm.stl` | locked HHC-3 | 1991.7 | 109.54 | about 134 g |

  All four are watertight; volume equals 2D area × 55 mm to 0.001%. Fillet arcs (RHC only) as 3° chords. [Certain]
- Not sent: an RHC at T = 1.2 (not decided). The material card will replace the placeholder neo-Hookean model; re-run HHC-1 (r4 setup) and the others with it.

**Follow-up (user, 17 December)** [Certain]:
- Specimens will be printed in **Flexible 80A V2** (the user's words: "Flexible 80A V2 TPU"). Formlabs sells Flexible 80A Resin V2 as an SLA photopolymer elastomer (Shore 83A, tensile strength 10 MPa, elongation at break 230%, compression set 32% at 25% strain), not a TPU. The paper's "printed TPU" wording and the TPU Prony reference (Polymers 2022) no longer describe the specimen material. To confirm with Lomazzi.
- STL files sent to Lomazzi.
- Git repo up to date (last commit 15 December, "Update handoff.md"; run scripts r1 to r4, `extract_results_v2.py`, `plot_results_v2.py`, `make_stl.py` committed). Item 12 closed.
- **Material model unchanged** until Lomazzi supplies the material card (his suggestion). If the card is neo-Hookean with the same nu, forces from the placeholder runs scale linearly with C10 (quasi-static, rate independent, friction scale-free), so the deformation and strains carry over [Likely]. A model of another form (Ogden, Mooney–Rivlin, Prony terms) means rerunning everything.
- Next immediate step: HHC-2 with the exact r4 setup (5.7).

### 5.7 HHC-2 run 1: `HHC2_planestrain_tie_exp_r1`, Abaqus/Explicit at 350 mm/s (17 December) — COMPLETED to 20% lattice strain; gates pass, hourglass energy at the 5% limit at the end

**Change vs HHC-1 r4 (only this): geometry = locked HHC-2** (`build_hhc2_geometry.py`): core apothem 2.0, ring 2 at 2.75, ring 1 at 4.0 (walls 0.5), 6 spokes 0.5, webs ×1.2 (0.588 mm), insert scale 0.9801, sharp slot corners. Slot widths: core gap 0.441, middle gap 0.637, outer gap 0.686 mm.

Everything else identical to r4: SPEED 350 mm/s with 0.01 s smooth ramp; travel 11.4326 mm (20% lattice, 19.3% specimen strain), step time 0.03766 s; CPE4R enhanced hourglass, distortion control default; mesh 0.30 mm global, 0.13 mm on every slot edge, quad-only medial axis; semi-automatic mass scaling at the beginning, target 5e-8 s; general contact S_HC self only, friction 0.3 penalty / hard normal; TIE to rigid platens; neo-Hookean placeholder; restart 40 intervals overlay; double precision; same field and history output.

Script: `HHC2_planestrain_tie_exp_r1.py` (to be committed to `Codes/Run codes/HHC-2/`). Code differences from r4: run name, the insert parameters (`RINGS0`, `CORE_A0` replace `RING_C0`, `RING_T0`, `PLUG_A0`), `slot_ranges` (three slot rings, the same rule as `build_hhc2_geometry.py`), the slot-loop check (18 per full cell, 12 per half cell) and labels.

**Self-check outside Abaqus** [Certain]: 32 cells (22 full + 10 half), 516 slot loops, 2,064 slot edges to seed (r4: 1,376), patch 56.2050 × 59.1629 mm, face area 2068.7520 mm² (= the locked geometry), rho 0.6089 lattice / 0.6221 with plates. Expected mass 2.5238774e-6 t.

**Build in Abaqus/CAE (17 December, `E:\temporary`)** [Certain, from the script printout]: every step OK. One face; bounding box exact (x 0 to 56.2050, y −1.0 to 58.1629); Abaqus face area 2068.7520 mm² = script. All 2,064 slot edges seeded. **144,568 CPE4R elements (0 triangles), 160,147 nodes**: fewer than HHC-1 (r1/r3/r4 mesh: 154,349), not more as guessed above. Mesh analysis checks: 415 warning elements, 0 failed (HHC-1: 1,365 flagged in the r1 Standard check, 1,061 in the r3 Explicit data check). The .inp contains the Explicit step, mass scaling, restart, contact inclusions, the TIE and CPE4R, and no Standard-only lines. Extraction constants: H = 57.1629, W = 56.2050, GAP_TOP = 0.0, MASS_T = 2.5238774E-06.
- Revised run-time estimate: cost per increment about 0.94 times r4's, so about 5 to 6 h **if** the stable increment falls no faster than in r4 (4.5e-8 to 1.09e-8 s) [Likely]. Watch the .sta for it.
- Next: data check, then `continue`.

**Outcome (17 December)** [Certain, from the .sta, .msg and .dat in `E:\temporary`, parsed in a cell]:
- Analysis started 11:21:57 local; **"THE ANALYSIS HAS COMPLETED SUCCESSFULLY"**, no .lck left. 1,147,130 increments (r4: 1,713,411), step time 0.03766 s = 19.32% specimen / 20% lattice strain. Wallclock **17,124 s (4 h 45 min)**; user 16,365 s, system 675 s (4%). No interruption, so the history output should be complete from t = 0 (unlike r4).
- .dat: 3 warnings, the same harmless set as r3/r4 (hourglass section-control note, OP=NEW ignored for general contact, 415 distorted elements). .msg: no contact or other messages. Mass 2.52388e-6 t unscaled (= script).
- **Added mass 7.355%** (r4: 5.131%): more elements fall below the 5e-8 s target in HHC-2 (smaller core-gap corners) [Likely]. Fixed at the beginning, so the same for the whole run.
- **Stable increment stayed near 4.2 to 4.9e-8 s up to 14% specimen strain, then fell to 1.64e-8 s at 16% and 1.36e-8 s at the end** (critical element 71957 from 16.8%). In r4 it fell from about 7 to 8% (3.47e-8 s at 8%, 2.0e-8 s at 10%). The local corner collapse that slows the run starts about 7% later in strain in HHC-2 [Certain for the increment; Likely that it marks corner collapse].
- Kinetic energy 0.034 to 0.06 mJ to 8%; **peak 0.179 mJ at 11.3% specimen strain** (0.11 to 0.13 mJ at 10 to 12%), then 0.06 mJ at the end. r4 peaked near 0.097 mJ at 12%. The peak at 11.3% is a candidate for a snap event (instability of one level); check the force curve and frames 55 to 60 [Likely].
- ETOTAL 0 to 8%, then −0.0010 mJ at 10%, −0.0060 at 14%, **−0.0167 mJ at the end** (r4: −0.0120). Against ALLIE (to be extracted; r4: 1,074 mJ at the end) this is about 1e-5 [Likely].
**Extraction (17 December, `extract_results_v2.py`, user's printout; table values read from `HHC2_planestrain_tie_exp_r1_results.csv`)** [Certain]:
- History complete: 1,001 points, 0 dropped; lattice strain measured at the plate–lattice interfaces (258 + 228 nodes, 101 frames). Mass 2.5238767 g. End 19.32% specimen / 20.007% lattice strain.
- **Energy gates:**
  - ALLKE/ALLIE: max 2.06% at 0.51% specimen strain, during the 0.01 s velocity ramp when ALLIE is under 1 mJ; 1.1% at 1%, 0.2% at 3%, at most 0.21% after 3%, about 1e-4 past 14%. Passes. (r4's 4e-4 covers only 8.25% onward; its early history was lost.)
  - **ALLAE/ALLIE (hourglass): 1.83% already at 0.5% strain, rising steadily: 1.91% at 5%, 2.86% at 10%, 3.70% at 12%, 4.36% at 15%, 4.78% at 18%, 4.97% at the end (ALLAE 49.9 mJ of 1,003 mJ). Under 5%, but only just, and still rising.** Never negative. At equal strain it runs 0.2 to 0.7 points above r4 (r4: 2.69% at 10%, 4.29% at the end).
  - ALLDC/ALLIE at most 5.7e-5; ALLVD/ALLIE at most 1.05e-4; ETOTAL −0.0167 mJ against ALLIE 1,003 mJ (2e-5). ALLIE and external work agree within 0.7% (1,003.3 vs 1,010.1 mJ). Platen force balance within 2.44 N (r4: 1.5 N).
- **Response:**
  - Linear rise about 10.7 to 11.4 N per 1% strain to about 8%; knee near 9 to 10% (96.4 N at 9%, 104.1 N at 10%); slope 2.4 to 3.7 N per 1% between 10 and 13%; four small drops of at most 0.9 N between 12.75 and 13.33% (local snaps, no global load drop); then stiffening, about 6 N per 1% from 14%. End force (= peak) 150.1 N per mm depth, 2.670 MPa.
  - The kinetic-energy peak at 11.3% in the .sta (0.179 mJ) is about 4e-4 of ALLIE there and shows as no load drop; the local snaps at 12.75 to 13.3% are the visible events [Certain for the numbers; Likely that they are local slot or ring instabilities].
  - Against HHC-1 r4 (trimmed, from 8.3%): force ratio HHC-2/HHC-1 0.936 at 9%, 0.966 at 10%, 0.96 to 0.965 to 12%, then falling to 0.941 at 15% and 0.902 at the end. Mass ratio 0.950. ALLIE to 10 / 15 / 19%: 324.4 / 656.6 / 974.3 mJ (r4: 350.2 / 698.2 / 1,042.1). Per mass to 10%: 0.1284 J/g (HHC-1: 0.1316 from r3/r4); to 19%: 0.386 vs 0.392 J/g. **Per unit mass the two are within 1.5 to 2.5%; HHC-2 stiffens less after 14%.** Densities differ (0.622 vs 0.655 with plates), so this is not an equal-density comparison.
- Work to 5 / 10% specimen strain (printout): 80.50 / 324.00 mJ.
- Plots: `compare_HHC1_planestrain_tie_exp_r4_trimmed_vs_HHC2_planestrain_tie_exp_r1_*.png` in `E:\temporary`.

**Findings:**
- The r4 Explicit setup carries over to HHC-2 without change: completed in 4 h 45 min, all gates pass. [Certain]
- **Hourglass energy is the limiting check.** ALLAE/ALLIE starts at 1.8% in the elastic range (so it comes from the mesh, not from the collapse) and reaches 4.97% at 20% lattice strain. Going further toward densification with this mesh would cross 5% [Likely, from the steady trend]. HHC-3 (smaller core gap 0.75 unscaled, more slots) is likely to be higher still [Likely].

**Next direction (decided 17 December, user):** try to lower the hourglass energy in HHC-2 itself with a finer mesh, first as a short pilot (r2, Section 5.8). HHC-3 waits for its outcome.

### 5.8 HHC-2 run 2: `HHC2_planestrain_tie_exp_r2`, mesh pilot to 10% lattice strain (17 December) — COMPLETED; the finer global seed barely changed the mesh

**Changes vs HHC-2 r1 (only these):**
- `MESH_GLOBAL = 0.25` mm (r1: 0.30). Slot-edge seed unchanged at 0.13 mm, so the smallest (corner) elements, the stable increment and the added mass should stay about as in r1 [Likely].
- `END_STRAIN = 0.10` of the lattice height (r1: 0.20): travel 5.7163 mm, step time 0.02133 s; 10% lattice = 9.66% specimen strain. (User chose lattice 10% over specimen 10%.)
- Field output on the core: `EASEDEN` (element artificial strain energy density) added to S and LE, to show where the hourglass energy sits. The script checks that the .inp contains it.

**Why:** r1's ALLAE/ALLIE was 1.83% at 0.5% strain, while the response was linear, and reached 4.97% at 20% lattice strain, so it comes from the mesh, not the collapse [Likely]. The October slice study halved ALLAE/IE per refinement (0.222 / 0.106 / 0.058 at 0.50 / 0.33 / 0.25 mm). The webs already have about 4.5 elements across (0.13 mm); the 0.30 mm global seed governs the 1.2 mm host walls, the plates and the solid core. The pilot also gives the first point of the mesh-convergence check the IAC paper lacked (r1 at 0.30 mm vs r2 at 0.25 mm, to 10%).

**Self-check outside Abaqus** [Certain]: geometry identical to r1 (516 slot loops, 2,064 slot edges, face area 2068.7520 mm²).

**Expected:** element count about 1.2 to 1.4 times r1's 144,568 [Guessing]; run time about 2 to 2.5 h (r1 reached 10% specimen strain in 1 h 46 min; time scales with the element count, since the stable increment stays at 4.5 to 4.9e-8 s up to 10% in r1) [Likely for the scaling]. The 0.01 s velocity ramp is unchanged and covers the first 3% of specimen strain, as in r1.

**Benchmark (r1 at the same strain):** ALLAE/ALLIE 2.50% at 9% and 2.86% at 10% specimen strain (about 2.7% at 9.66%); 1.83% at 0.5%; 1.91% at 5%. Force r1: 96.4 N at 9%, 104.1 N at 10%; ALLIE to 9% 264.7 mJ.

**Reading the outcome:**
- ALLAE/ALLIE roughly halved: the coarse regions carry it; a full HHC-2 run at 0.25 mm (and HHC-3 at the same mesh) would end near 3% instead of 5%.
- Barely changed: the energy is in the webs or at the corners; EASEDEN shows where. Then the options are a finer slot-edge seed (costly: smaller stable increment, more added mass) or CPE6M.
- Force and ALLIE against r1 to 9.66%: the mesh-convergence measure.

Commands (Abaqus Command window, `cd /d E:\temporary`):
```
abaqus job=HHC2_planestrain_tie_exp_r2 datacheck cpus=4 double=both interactive
abaqus job=HHC2_planestrain_tie_exp_r2 continue cpus=4 double=both interactive
abaqus python scripts\extract_results_v2.py HHC2_planestrain_tie_exp_r2.odb
python scripts\plot_results_v2.py HHC2_planestrain_tie_exp_r1 HHC2_planestrain_tie_exp_r2
```

**Outcome (17 December)** [Certain, from the .sta, .dat and `extract_results_v2.py`; comparison from the two results CSVs (r1's now in `E:\temporary\HHC-2_r1\`)]:
- Completed successfully; **wallclock 7,309 s (2 h 02 min)**. **145,889 elements (r1: 144,568, +0.9%)**. Added mass 7.515% (r1: 7.355%). Stable increment 4.75e-8 s at 4.3% strain (r1: 4.83e-8). Data check: same 3 warnings, 406 distorted elements (r1: 415).
- Gates: ALLKE/ALLIE max 2.09% at 0.5% (ramp), at most 0.21% after 3%; **ALLAE/ALLIE max 2.66%**; ALLDC 0; ALLVD 3.5e-7; force balance 2.2 N. End 9.66% specimen / 10.003% lattice, 101.7 N (1.810 MPa). Work to 5%: 80.49 mJ (r1: 80.50).
- **r1 vs r2 at equal specimen strain:**

| Strain | 0.5% | 2% | 5% | 8% | 9% | 9.66% |
|---|---|---|---|---|---|---|
| Force r1 / r2 (N) | 5.37 / 5.36 | 21.51 / 21.51 | 55.07 / 55.16 | 89.29 / 89.19 | 96.38 / 96.21 | 101.74 / 101.73 |
| ALLAE/ALLIE r1 / r2 | 1.83 / 1.79% | 1.85 / 1.82% | 1.91 / 1.87% | 2.07 / 2.03% | 2.50 / 2.45% | 2.72 / 2.66% |
| ALLIE r1 / r2 (mJ) | 0.78 / 0.78 | 12.63 / 12.63 | 80.34 / 80.60 | 209.1 / 208.6 | 264.7 / 264.6 | 302.7 / 303.3 |

**Findings:**
- **The 0.30 → 0.25 mm global seed hardly changed the mesh** (+0.9% elements): with 2,064 slot edges seeded at 0.13 mm, the medial-axis mesher fills almost every region at the slot-edge size; the global seed reaches only regions far from any slot (mainly the plates) [Certain for the count; Likely for the reason]. My estimate of +20 to 40% elements was wrong.
- Hence ALLAE/ALLIE fell by only about 2% of its value (2.72 → 2.66% at 9.66%), and force and ALLIE agree within 0.3%. **This is not a mesh-convergence point and does not show that the hourglass energy sits in the webs**: the element size changed almost nowhere. [Certain]
- The useful output is the EASEDEN field (100 frames), read by `easeden_zones.py` (below).

**`easeden_zones.py` (written 17 December):** Abaqus Python, read-only on the .odb. Multiplies EASEDEN by each element's area × depth and sums the energy by region of the HHC-2 cell (plates, host walls, ring 1, ring 2, spokes, solid core; zones from the element centroid's hexagonal apothem about the nearest cell centre, same rule as the slots), plus a slot-corner band (centroid within 0.15 mm of a slot vertex) and the share held by the top 0.1 / 1 / 5% of elements. Checks the sum against ALLAE from the history (reference and current element areas). Default frames: middle (about 3.4% specimen strain) and last. Writes `<job>_easeden_frame<N>.csv`. Zone logic checked outside Abaqus on test points; not yet run on the .odb.
```
abaqus python scripts\easeden_zones.py HHC2_planestrain_tie_exp_r2.odb
```

**Where the hourglass energy sits (`easeden_zones.py` on the r2 .odb, 18 December)** [Certain for the numbers]:
- **Check:** EASEDEN × current element area sums to exactly ALLAE (0.6581 mJ at frame 50, 8.0697 mJ at frame 100); EASEDEN is per current volume. The breakdown is reliable.

| Zone | Area (mm², share of solid) | Share of ALLAE, frame 50 (3.4% strain) | Share, frame 100 (9.66%) | Density at frame 100 (mJ/mm²) |
|---|---|---|---|---|
| Host walls | 678.9 (33%) | 40.6% | 43.7% | 0.0052 |
| Spokes | 188.0 (9%) | 25.1% | 27.0% | **0.0116** |
| Ring 1 (outer) | 434.2 (21%) | 21.0% | 19.5% | 0.0037 |
| Ring 2 (inner) | 296.5 (14%) | 8.9% | 6.8% | 0.0019 |
| Solid core | 358.9 (17%) | 2.9% | 2.2% | 0.0005 |
| Plates | 112.3 (5%) | 1.5% | 0.9% | 0.0006 |

- The shares barely change from 3.4% (linear range) to 9.66%: the hourglassing comes from elastic bending present from the start, not from the collapse. [Certain]
- **Highly concentrated:** the top 0.1% of elements (145) hold 16.3% of ALLAE, the top 1% (1,458) 51.6%, the top 5% (7,291) 79.0%. The 0.15 mm slot-corner band holds 23 to 27%.
- From the frame-100 CSV (Claude, 18 December): the top 1% of elements are in the host walls (27.2% of ALLAE), spokes (17.1%) and ring 1 (6.0%); core, ring 2 and plates hold almost nothing. **Host-wall energy sits at the hole corners**, 20 to 40° from the flat normal about the cell centre, where the spokes reach the host wall and the three walls meet (29.1% of all ALLAE), against 7.4% at mid-flat. By row, the second rows from each plate (rows 1 and 5) carry most (13.8% and 10.8% of ALLAE in the top 1%).
- **Interpretation:** the hourglass energy is concentrated at the **spoke–host-wall junctions at the hole corners and along the spokes** (0.588 mm wide, about 4.5 elements across at 0.13 mm), where bending is strongest. The solid core and inner ring, the only regions the global seed refined, carry about 3% of it, which is why r2 changed nothing. [Likely]

**Options for the next mesh change (to decide):**
1. **Local refinement at the spokes and junctions:** seed the slot edges that border the spokes (the two slanted edges of each slot) at about 0.08 to 0.10 mm, keeping the ring-face edges at 0.13 mm. That gives about 6 to 7 elements across each spoke and finer junctions. Cost: smaller corner elements, so more added mass at the 5e-8 s target (from 7.4% to perhaps 10 to 20%, [Guessing]) or a smaller target and a longer run. Test first as a 10% pilot; read the element count and the data-check mass change before running on.
2. **CPE6M** (modified quadratic triangles): no hourglass modes at all; changes the element type from HHC-1 r4; more nodes and a smaller stable increment.
3. **Accept** the current mesh: ALLAE/ALLIE 2.7% at 10% and 4.97% at 20% lattice strain, under the 5% gate; state it and the concentration at the junctions in the paper. Does not allow running beyond 20% within the gate.

**Decision (user, 18 December): option 1, as a full 20% run first, then decide.** (Element choice explained to the user the same day: HHC-1 r1/r2 used CPE4H; Explicit has no hybrid elements, so r3/r4 and all HHC-2 runs use CPE4R enhanced; CPE6M stays the fallback, and would also test whether the element formulation causes the HHC-1 r1 vs r4 gap.)

### 5.9 HHC-2 run 3: `HHC2_planestrain_tie_exp_r3`, spoke edges at 0.10 mm, to 20% lattice strain (script built 18 December) — NOT YET RUN

**Changes vs HHC-2 r1 (only these):**
- Slot edges that border the spokes (the two short slanted ends of every slot) seeded at `MESH_SPOKE_EDGE = 0.10` mm (r1: 0.13). Ring-face edges and the clip edges at the plates stay at 0.13 mm; global seed 0.30 mm as r1 (r2's 0.25 mm dropped: it changed nothing). About 6 elements across a 0.588 mm spoke (r1: about 4.5). These edges bound the spoke–host-wall junctions at the hole corners, where r2's EASEDEN put the energy.
- EASEDEN added to the core field output (as in r2), so `easeden_zones.py` can show whether the energy moved.

Script `HHC2_planestrain_tie_exp_r3.py`. Edge split, self-check outside Abaqus [Certain]: 2,064 slot edges = 972 spoke edges (2 in each of the 456 full slots, 1 in each of the 60 clipped slots) + 1,092 ring-face and clip edges; checked on a plot of one cell (spoke ends red, ring faces and clip edges blue). Geometry identical to r1 (516 slot loops, face area 2068.7520 mm²). The build stops if any edge of either group is not found for seeding.

**Data check (18 December, 05:11)** [Certain, from the user's printout]: clean, same 3 .dat warnings as r1; no initial overclosures. **150,404 elements** (4 domains: 37,588 / 37,629 / 37,625 / 37,562; r1 144,568, +4.0%). Unscaled initial stable increment 7.69e-9 s (critical elements 71023, 71002, 70981; mean 6.56e-8 s). **Added mass 8.062%** (r1 7.355%). Expected run time about 5 h (r1 4 h 45 min × 1.04), more if the stable increment falls faster after 14% [Likely]. Cleared to `continue`.

**First attempt (18 December): power outage, recover failed, .odb damaged** [Certain, from the .sta, .msg and file list]:
- Started 05:12 local (per the .sta). Ran normally to increment 269,114, step time 0.0131826 s = **4.84% specimen / 5.0% lattice strain**, wallclock 1 h 05 min; stable increment 4.70e-8 s; kinetic energy 0.060 mJ; added mass 8.062%. Last restart written at 0.0131826 s (overlay), field frame 35. Then the power failed.
- `recover` started 11:59:43 local: restarted from increment 269,115, but **"Unable to open odb file"** and **"Error creating step named: Step-1 No ddb file by specified name in container"**: the .odb (413 MB) was damaged by the power cut. The recovered run went on for 2 min to increment 277,064 (0.01356 s, the time of field frame 36), then the solver hit a **segmentation fault on rank 0 and aborted** (.msg), almost certainly when it tried to write frame 36 to the damaged .odb [Likely]. .lck removed.
- Lost: about 1 h 05 min of solver time. The restart files hold the state at 5% strain, but an Explicit recover needs a working .odb, and a fresh .odb from that point would lack frames 0 to 35 and the early history (the r4 problem). **Decision proposed: rerun r3 from the start** (`abaqus job=HHC2_planestrain_tie_exp_r3 cpus=4 double=both interactive`, overwrite old files; or rename the old r3 files first). Optional: test whether the old .odb still opens in Abaqus/Viewer.

**Rerun from the start (18 December): COMPLETED** [Certain, from the .sta, .msg, .dat; .sta compared with r1's in a script]:
- "THE ANALYSIS HAS COMPLETED SUCCESSFULLY"; **wallclock 20,349 s (5 h 39 min)** (r1: 4 h 45 min); user 19,776 s, system 393 s. Fresh .odb 1.07 GB, 100 field frames. 150,404 elements, added mass 8.062%, 412 distorted elements in the data check (same three warnings as r1). No errors in the .msg.
- Stable increment: 4.69e-8 s at 5%, 4.36e-8 s at 10%, 4.20e-8 s at 12%, then **fell at about 13 to 14% (1.72e-8 s at 14%)**, a little earlier than r1 (2.82e-8 s at 15%, 1.64e-8 s at 16%); 1.35e-8 s at the end (r1: 1.36e-8). The smaller spoke elements collapse slightly earlier. [Certain for the increments; Likely for the reason]
- Kinetic energy 0.060 mJ to 8%; peaks 0.146 mJ at 11.3% (r1: 0.179) and **0.205 mJ at 13.4%** (largest of the run); 0.062 mJ at the end (r1 the same). ETOTAL −0.0128 mJ at the end (r1: −0.0167).
**Extraction and EASEDEN (18 December, user's printouts; table from the r1 and r3 results CSVs)** [Certain]:
- History complete (1,001 points, 0 dropped); end 19.32% specimen / 20.009% lattice; peak = end force 150.0 N (2.670 MPa); force balance 2.15 N; ALLKE/ALLIE max 2.08% at 0.5% (ramp), at most 0.21% after 3%; **ALLAE/ALLIE max 4.66%**; ALLDC/ALLIE 5.4e-5; ALLVD/ALLIE 1.4e-4; ALLAE never negative. Work to 5 / 10%: 80.34 / 322.84 mJ (r1: 80.50 / 324.00).

| Specimen strain | 0.5% | 5% | 10% | 12% | 14% | 16% | 18% | 19.3% |
|---|---|---|---|---|---|---|---|---|
| ALLAE/ALLIE r1 / r3 | 1.83 / 1.70% | 1.91 / 1.78% | 2.86 / 2.76% | 3.70 / 3.51% | 4.22 / 4.02% | 4.49 / 4.25% | 4.78 / 4.50% | 4.97 / 4.66% |
| Force r1 / r3 (N) | 5.4 / 5.4 | 55.1 / 55.0 | 104.1 / 102.9 | 111.4 / 111.2 | 118.5 / 116.9 | 130.3 / 129.6 | 142.7 / 142.5 | 149.9 / 149.9 |
| ALLIE r1 / r3 (mJ) | 0.8 / 0.8 | 80.3 / 80.2 | 324.4 / 323.2 | 450.3 / 448.4 | 585.2 / 583.0 | 731.3 / 728.6 | 891.4 / 888.4 | 1,001.4 / 998.4 |

- EASEDEN check exact (46.6418 vs ALLAE 46.6408 mJ at frame 100). Shares at frame 50 (step time 0.01883 s, about 8.2% specimen strain) / frame 100 (19.3%): host walls 40.6 / 49.6%, spokes 25.9 / 24.8%, ring 1 20.5 / 18.0%, ring 2 8.3 / 6.1%, core 3.0 / 1.0%, plates 1.7 / 0.4%; slot-corner band 28.0 / 19.1%; top 1% of elements hold 49%. Spoke energy density still about 1.8 times the host walls' at the end. Same distribution as r2 (r2 frame 100, 9.66%: host 43.7%, spokes 27.0%).
- Force drops over 0.5 N: 24 small drops (0.5 to 1.3 N) between 13.3 and 16% specimen strain (r1: 4, between 12.75 and 13.3%), with the stable-increment fall at 13 to 14%: the finer spoke mesh resolves more local snapping.

**Findings:**
- **Refining the spoke edges from 0.13 to 0.10 mm lowered ALLAE/ALLIE by only 5 to 7% of its value** (4.97 → 4.66% at the end; 2.86 → 2.76% at 10%), for 4% more elements and 19% more run time (5 h 39 min vs 4 h 45 min). The distribution did not change: the spokes and junctions still carry the same share. So the hourglass energy is not set by the number of elements across the spokes at this level of refinement [Likely]; CPE4R with enhanced control gives about 4.7 to 5% at 20% strain in HHC-2 whatever the local seed.
- **The response is mesh-insensitive:** force within 1.4% at every strain and ALLIE within 0.5% between r1 and r3 (and r2 within 0.3% to 10%). Usable in the paper as a local mesh-sensitivity check (spoke edges 0.13 vs 0.10 mm; global 0.30 vs 0.25 mm). [Certain for the numbers]
- Gates pass for r3 as for r1. Local refinement is not a route to a large hourglass reduction with CPE4R; CPE6M (5.10) is the remaining route, as the user planned.

**Expected / watch:**
- Element count above r1's 144,568; the spoke edges are short, so the increase should be moderate [Guessing]. Read it in the build printout.
- **Added mass:** more corner elements below the 5e-8 s target; r1 7.355%. Read PERCENT CHNG MASS in the data check. Above about 15% the added mass sits where the deformation concentrates; decide then whether to continue.
- Run time: r1 took 4 h 45 min; scales with the element count, and the late fall of the stable increment (r1 after 14% strain) could be steeper with smaller corner elements. At risk of the 8 h limit [Guessing].
- Success measure: ALLAE/ALLIE against r1 (1.91% at 5%, 2.86% at 10%, 4.36% at 15%, 4.97% at the end); force against r1 (104.1 N at 10%, 124.5 N at 15%, 150.1 N at the end) as a local mesh-sensitivity check.

Commands (Abaqus Command window, `cd /d E:\temporary`):
```
abaqus job=HHC2_planestrain_tie_exp_r3 datacheck cpus=4 double=both interactive
abaqus job=HHC2_planestrain_tie_exp_r3 continue cpus=4 double=both interactive
abaqus python scripts\extract_results_v2.py HHC2_planestrain_tie_exp_r3.odb
python scripts\plot_results_v2.py HHC-2_r1\HHC2_planestrain_tie_exp_r1 HHC2_planestrain_tie_exp_r3
abaqus python scripts\easeden_zones.py HHC2_planestrain_tie_exp_r3.odb
```

### 5.10 CPE6M runs to 20%: `HHC2_planestrain_tie_exp_r4` COMPLETED (21 to 22 December); `HHC1_planestrain_tie_exp_r5` NOT YET RUN

**Decision (user, 18 December):** after HHC-2 r3 completes, change the element to CPE6M and run 20% lattice strain on HHC-1 and HHC-2.

**Changes (only these):** HHC-1 r5 = HHC-1 r4; HHC-2 r4 = HHC-2 r1, each with:
- Element **CPE6M** (modified quadratic triangle, Explicit library; `ElemType(UNKNOWN_QUAD, EXPLICIT)` + `ElemType(CPE6M, EXPLICIT)`) instead of CPE4R with enhanced hourglass control. (Corrected 22 December: CPE6M **does** use hourglass control, per the Abaqus element library; ALLAE is lower than with CPE4R, not zero. Header comment in both scripts is wrong on this point.)
- Mesh shape **TRI, free**, instead of quad-only medial axis. Same seeds: 0.30 mm global, 0.13 mm on every slot edge (r3's spoke refinement not carried: no hourglass to target). The build stops if any element is not a six-node triangle; the .inp check looks for `cpe6m` and confirms no `cpe4r`.
- Everything else as HHC-1 r4 / HHC-2 r1: 350 mm/s, 0.01 s ramp, 20% lattice strain, mass scaling target 5e-8 s at the beginning, general contact, TIE, material, restart, double precision, outputs (no EASEDEN).
- Self-check outside Abaqus passes for both (HHC-1 344 slot loops, 2178.3632 mm²; HHC-2 516, 2068.7520 mm²). Not yet run inside Abaqus; `UNKNOWN_QUAD` and the triangle meshing are the parts to watch in the build printout.

**Purpose:** (1) remove the hourglass energy; (2) test whether the element formulation causes HHC-1's gap after about 8% strain between implicit r1 (CPE4H) and Explicit r3/r4 (CPE4R), 5 to 8% lower force. If r5 moves toward r1, it is the element; if it stays with r4, it is the buckling path.

**Cost risk (raised with the user):** at the same seeds a triangle mesh has about twice as many elements as the quad mesh and, being quadratic, about four times as many nodes; CPE6M also has a smaller stable increment than CPE4R at the same size, so at the 5e-8 s target more mass is added. Run time could be about 3 to 4 times HHC-2 r1's (roughly 14 to 20 h) and added mass well above 7% [Guessing]. Read the element and node counts in the build printout and PERCENT CHNG MASS in the data check, and time the first 20 to 30 min in the .sta, before running on. If over the 8 h limit or the added mass is large, the option is a coarser seed for CPE6M (quadratic elements need fewer per thickness), decided then.

**HHC-2 r4 build (21 December)** [Certain, user's printout]: every step OK; geometry exact (one face, bbox, area 2068.7520 mm²); all 2,064 slot edges seeded; **236,914 CPE6M elements, all six-node triangles, 503,301 nodes** (HHC-2 r1: 144,568 elements, 160,147 nodes, so 1.64 times the elements and 3.14 times the nodes); mesh analysis checks: **0 warning, 0 failed elements** (r1: 415 warnings); .inp contains `cpe6m` and no `cpe4r`, no Standard-only lines. (The summary's "none (cpe6m) hourglass" and "expected about 1 %" mass lines are cosmetic leftovers.) Next: data check for PERCENT CHNG MASS and the unscaled stable increment, then time the first 20 to 30 min.

**HHC-2 r4 (CPE6M) run: COMPLETED (21 December)** [Certain, from the .sta, .dat, .msg; .sta compared with HHC-2 r1's in a script]:
- "THE ANALYSIS HAS COMPLETED SUCCESSFULLY"; **total solver time about 15 h 50 min** (r1 4 h 45 min, r3 5 h 39 min): started 04:18, stopped after 3 h 20 min at step time 0.01103 s without an error message; a first recover at 13:18 made no progress; a second at 14:58 continued from the restart at 0.01036 s and ran 45,864 s (12 h 44 min) to the end (the 12 h 44 min first reported was this last segment only); .odb 3.98 GB; 236,980 elements in the 4 domains (incl. platens); .dat 1 warning only (OP=NEW), no distorted elements; no errors in the .msg.
- **Unscaled initial stable increment 1.80e-8 s; element mean 3.36e-8 s**, below the 5e-8 s target for most elements, so **mass scaling added 117.6%** (mass × 2.18; CPE4R runs: 7.4 to 8.1%). Not checked at the data check before the run.
- Stable increment 4.70e-8 s at 5%, 3.90e-8 s at 10%, 3.43e-8 s at 14%, fell at about 16 to 17% (2.06e-8 s at 17%), 1.79e-8 s at the end (r1 1.36e-8).
- Kinetic energy about twice r1's throughout (0.12 mJ to 8%, as expected from 2.18 times the mass); **max 0.515 mJ at 9.6% strain**; 0.31 mJ at the end. ETOTAL −0.0010 mJ at 10%, −0.020 at 15%, **−0.115 mJ at the end** (r1 −0.017), about 1e-4 of ALLIE if ALLIE is near 1,000 mJ [Likely].
- **Concern:** 118% added mass, concentrated in the smallest elements at the slot corners, where the deformation localises. In inertia terms, doubling the density is like loading about 1.5 times faster (inertia scales with density × speed²), and HHC-1 r3/r4 showed no rate effect between 60 and 350 mm/s, so the global response may still be quasi-static [Likely]; but the extra mass sits exactly at the critical corners. Decide only after comparing force and ALLKE/ALLIE with r1/r3.

**Extraction and comparison (22 December, user's printout and the r1/r3/r4 results CSVs)** [Certain]:
- History: 726 points; **0 to 3.19% specimen strain lost at the interruption** (only t = 0 survived). Ignore r4's energies, energy ratios and Poisson ratio below 3.2% (straight-line fill; the Poisson plot's rise from 0 is an artefact). Force there is close to linear, so work totals are little affected.
- Gates from 3.2% on: ALLKE/ALLIE at most 0.38% (at the first point after the gap), at most about 0.18% from 5% strain (the 0.515 mJ peak at 9.6%); ALLAE/ALLIE max 1.17%; ALLDC/ALLIE 1.4e-5; ALLVD/ALLIE 0.11%; ETOTAL −0.116 mJ of 980 mJ; ALLWK 986.9 mJ; platen force balance 2.91 N. All pass.

| Specimen strain | 5% | 8% | 10% | 12% | 14% | 16% | 18% | 19.3% |
|---|---|---|---|---|---|---|---|---|
| Force r1 (CPE4R), N | 55.1 | 89.2 | 104.1 | 111.4 | 118.6 | 130.3 | 142.6 | 149.9 |
| Force r4 (CPE6M), N | 54.3 | 87.7 | 100.3 | 108.7 | 116.7 | 127.2 | 136.3 | 143.2 |
| r4 / r1 | 0.985 | 0.983 | 0.963 | 0.976 | 0.984 | 0.976 | 0.956 | 0.956 |
| ALLIE r4 / r1 | 0.985 | 0.984 | 0.983 | 0.980 | 0.981 | 0.982 | 0.979 | 0.977 |
| ALLAE/ALLIE r1 / r4 | 1.91 / 0.39% | 2.07 / 0.43% | 2.86 / 0.56% | 3.70 / 0.66% | 4.22 / 0.72% | 4.49 / 0.85% | 4.78 / 1.07% | 4.97 / 1.17% |

- Knee, plateau slope, absence of a load drop and effective Poisson ratio (0.39 falling to 0.20) are the same in r1, r3 and r4.

**Findings:**
- CPE6M cuts the hourglass share by about 4 to 5 times, for 3.3 times the run time and 118% added mass.
- CPE6M is 1.5% softer in the linear range, and 2 to 4.5% softer after the knee; ALLIE is 1.5 to 2.3% lower. In the linear range the 1.5% matches the difference in ALLAE/ALLIE (1.91 − 0.39%), so CPE4R's hourglass stiffness explains it [Likely]. The larger gap past 17% strain is not explained; mesh, element and added mass all changed together.
- Added mass is an unlikely cause of the softening: kinetic energy is negligible, top and bottom forces agree, and inertia normally stiffens a compression response [Likely, not proven].
- **HHC-2's numerical uncertainty from element choice is therefore about 2% in energy and up to 4.5% in force.** The HHC-1 vs HHC-2 difference in energy per unit mass (1.5 to 2.5%, Section 5.7) is of the same size: do not claim a ranking from it.
- For the HHC-1 implicit/Explicit gap (CPE4H r1 above CPE4R r3/r4 by 5 to 8% after 8% strain): in HHC-2, CPE6M lies below CPE4R, i.e. removing hourglass stiffness moves the curve away from the implicit one. Hourglass error is then unlikely to cause that gap; the buckling path is the leading explanation [Likely, inferred from HHC-2].

**Recommendation (user to decide):** keep CPE4R with the r1/r4 mesh for all specimens; use HHC-2 r4 as the element-sensitivity check; do not run HHC-1 r5 as it stands (about 16 h, about 118% added mass). Next: HHC-3, then the RHC at T = 1.2, both with CPE4R. If HHC-1 CPE6M is still wanted, first cut its cost and added mass with coarser seeds.

Commands (each, Abaqus Command window, `cd /d E:\temporary`):
```
abaqus job=<job> datacheck cpus=4 double=both interactive
abaqus job=<job> continue cpus=4 double=both interactive
abaqus python scripts\extract_results_v2.py <job>.odb
```

Extraction (Abaqus Command window; the extraction scripts now live in `E:\temporary\scripts`, r4's trimmed CSVs in `E:\temporary\r4`):
```
cd /d E:\temporary
abaqus python scripts\extract_results_v2.py HHC2_planestrain_tie_exp_r1.odb
python scripts\plot_results_v2.py r4\HHC1_planestrain_tie_exp_r4_trimmed HHC2_planestrain_tie_exp_r1
```

**Expectations and risks:**
- Element count about 1.3 to 1.6 times r4's (1.5 times the seeded slot edges) [Guessing]. r4 took 19,672 s solver wallclock; HHC-2 could take about 7 to 9 h, **at or over the 8 h limit** [Guessing]. The stable increment is set by the smallest corner elements; the 0.441 mm core gap may give smaller ones than HHC-1. Read the element count and the data-check mass-scaling summary first; the .sta after about 30 min gives the real rate.
- Added mass expected near r4's 5.13%; read PERCENT CHNG MASS in the .sta. (The script's summary line still says "expected about 1 %", inherited from r3/r4.)
- The nested second level may buckle at a different strain than HHC-1's plug rotation (about 8 to 9% knee in r3/r4).
- Keep the PC awake and the Abaqus Command window untouched (r4 lost its history output before 8.25% when the window was closed).

Commands (Abaqus Command window, `cd /d E:\temporary`):
```
abaqus job=HHC2_planestrain_tie_exp_r1 datacheck cpus=4 double=both interactive
abaqus job=HHC2_planestrain_tie_exp_r1 continue cpus=4 double=both interactive
abaqus job=HHC2_planestrain_tie_exp_r1 recover cpus=4 double=both interactive   (only if the run is killed)
```
Gates as r4: KE/IE < 5%, ALLAE/IE < 5% and never negative, |ETOTAL|/IE < 1%, ALLDC and ALLVD small. Extract with `abaqus python extract_results_v2.py HHC2_planestrain_tie_exp_r1.odb`; compare with `plot_results_v2.py HHC1_planestrain_tie_exp_r4_trimmed HHC2_planestrain_tie_exp_r1`.

### 5.11 HHC-3 run 1: `HHC3_planestrain_tie_exp_r1`, Abaqus/Explicit at 350 mm/s, CPE4R, mass-scaling target 3.5e-8 s (22 December) — COMPLETED to 20% lattice strain; hourglass energy exceeds the 5% gate from 12.6% specimen strain (6.30% at the end)

**Decision (user, 22 December):** go on to HHC-3 with the CPE4R setup of HHC-1 r4 / HHC-2 r1. HHC-1 r5 (CPE6M) is not run for now.

**Changes vs HHC-2 r1 (only these):** (1) **mass-scaling target 3.5e-8 s** instead of 5.0e-8 s (background below); (2) **geometry = locked HHC-3** (`build_hhc3_geometry.py`): core apothem 0.75, rings at 1.5, 2.75 and 4.0 (walls 0.5), 6 spokes 0.5, webs ×1.2 (0.588 mm), scale 0.9801, sharp corners. Slot widths from the core outwards: 0.441 / 0.637 / 0.637 / 0.686 mm. Also corrected the summary text on expected added mass (print only).

**Self-check outside Abaqus** [Certain]: 688 slot loops, 2,752 slot edges to seed, face area 1991.7096 mm², rho 0.5849 lattice / 0.5990 with plates; every slot vertex identical to `build_hhc3_geometry.py` (maximum difference 0). Expected mass 2.4298857e-6 t. Not yet built inside Abaqus.

**New in HHC-3: very short slot edges at the innermost gap.** Shortest edge 0.085 mm (20 edges, on the 20 half-slots clipped at the plates, 0.094 mm² each), then 0.170 mm; HHC-1's shortest is 0.686 mm, HHC-2's 0.441 mm. All slots are kept, as in the locked drawing (`MIN_SLOT_AREA = 0.0`; 0.1 would fill the 20 half-slots). These edges may give smaller elements and more added mass [Likely].

**Background: why the target time increment was lowered.** r1 was first built with the HHC-1/HHC-2 target of 5.0e-8 s. Its data check showed too much added mass, so the target was lowered before any analysis was run. The run keeps the name r1 (user's decision, 22 December: no separate .cae for what was only a data check).

**First build and data check, target 5.0e-8 s (22 December)** [Certain, user's printouts]: build clean, geometry exact, 2,752 of 2,752 slot edges seeded, **146,400 CPE4R elements** (0 triangles), 162,946 nodes, no failed elements. Data check completed, no initial overclosures; unscaled initial stable increment 4.06e-9 s (HHC-2 r3: 7.69e-9), mean 5.84e-8 s; **added mass 22.62%** (HHC-1 r4 5.13%, HHC-2 r1 7.36%). Analysis not started.

**Cause** (stable increment of every element computed from the .inp meshes; after one calibration factor on the HHC-3 smallest increment, the calculation gives 22.62 / 7.35 / 5.13% for HHC-3 / HHC-2 / HHC-1, matching Abaqus) [Certain for the numbers]:
- The solid core and innermost gap hold 42,036 elements of about 0.054 mm (0.134 mm elsewhere). They are 6% of the mass but take 15.7 of the 22.6 points: their own mass would rise by about 260% (3.6 times). The 0.170 mm slot edges there are probably split into two elements and that size spreads through the core [Likely].
- The plate-side rows contribute only 3.4 points, so **filling the 20 clipped half-slots would not fix it** (Claude's earlier suggestion, withdrawn).

| Mass-scaling target (s) | 5.0e-8 | 4.5e-8 | 4.0e-8 | 3.5e-8 | 3.0e-8 |
|---|---|---|---|---|---|
| Estimated added mass, HHC-3 mesh | 22.6% | 16.0% | 10.6% | **6.5%** | 3.5% |
| Increments relative to 5e-8 (HHC-2 r1 history) | 1.00 | 1.06 | 1.14 | **1.24** | 1.37 |

**Decision (user, 22 December): `DT_TARGET = 3.5e-8` s in r1;** same geometry and mesh. Added mass about 6.5%, in line with HHC-1 and HHC-2; run time about 6 h if the stable increment develops as in HHC-2 r1 [Likely]. The target only sets the smallest accepted increment and hence the artificial mass; it does not change speed, step time, material or strain, and does not affect hourglass energy. The paper should report the target and the added mass per specimen.
- Before rebuilding, delete or move the old `HHC3_planestrain_tie_exp_r1.*` files (5.0e-8 s data check) from `E:\temporary`; otherwise the script names the new model and job `_r1_2`.
- **Rebuild and data check at 3.5e-8 s (22 December)** [Certain, user's printouts]: job name `HHC3_planestrain_tie_exp_r1` (no `_2`), same mesh (146,400 elements, 544 with mesh warnings, 0 failed), no initial overclosures, initial stable increment 3.5e-8 s, **added mass 6.474%** (estimated 6.5%). Cleared to `continue`.

**Outcome (22 December)** [Certain, from the .sta and .msg; .sta compared with HHC-1 r4 and HHC-2 r1 in a script]:
- "THE ANALYSIS HAS COMPLETED SUCCESSFULLY" in one uninterrupted job (no recover), 1,410,339 increments (estimated 1.42e6), added mass 6.474%, no errors in the .msg, .odb 0.996 GB with 100 field frames.
- **Computing time 21,298 s (5 h 55 min), but wallclock 41,598 s (11 h 33 min)**: about 5.6 h with no computing, probably the PC asleep or suspended [Likely]. The results are not affected.
- Stable increment 3.39e-8 s at 3%, 3.12e-8 s at 10%, 3.02e-8 s at 15%, then falls at 15 to 16% specimen strain (1.75e-8 s at 16%), 1.14e-8 s at the end. The fall starts at about 7 to 8% in HHC-1, 14 to 15% in HHC-2 and 15 to 16% in HHC-3.
- Kinetic energy 0.057 mJ to 8%, max 0.158 mJ at 13.75% (HHC-1 0.149 at 12.4%, HHC-2 0.179 at 11.3%). ETOTAL −0.0082 mJ at the end.

**Extraction and comparison of the three HHCs (22 December, user's printout and the results CSVs)** [Certain]:
- History complete (1,001 points). End 19.32% specimen / 19.99% lattice; 142.8 N (2.540 MPa), still rising, no force drop above 0.5 N; mass 2.42988 g; force balance 1.06 N; ALLIE 969.9 mJ, work 975.6 mJ.
- Gates: ALLKE/ALLIE at most 0.21% after 3% strain (2.06% in the ramp); ALLDC 3.7e-5; ALLVD 1.9e-4; ETOTAL −0.008 mJ. **ALLAE/ALLIE FAILS the 5% gate: 2.5% at 0.5%, 2.7% at 5%, 4.0% at 10%, crosses 5% at 12.62% specimen / 13.05% lattice strain, 6.30% at the end.** Under the 10% limit allowed only if defended.

| Specimen strain | 5% | 10% | 12% | 15% | 19.3% |
|---|---|---|---|---|---|
| Force HHC-1 / 2 / 3 (N) | 60.4 / 55.1 / 52.3 | 107.8 / 104.1 / 100.6 | 115.5 / 111.4 / 109.5 | 132.3 / 124.5 / 120.6 | 166.2 / 149.9 / 142.5 |
| Force per mass (N/g) | 22.7 / 21.8 / 21.5 | 40.6 / 41.2 / 41.4 | 43.5 / 44.1 / 45.1 | 49.8 / 49.3 / 49.6 | 62.5 / 59.4 / 58.7 |
| ALLIE per mass (J/g) | 0.0331 / 0.0319 / 0.0315 | 0.1315 / 0.1283 / 0.1270 | 0.1812 / 0.1786 / 0.1782 | 0.2627 / 0.2601 / 0.2616 | 0.4033 / 0.3967 / 0.3983 |
| ALLAE/ALLIE (%) | – / 1.91 / 2.69 | 2.68 / 2.86 / 3.97 | 3.29 / 3.70 / 4.85 | 3.73 / 4.36 / 5.49 | 4.29 / 4.97 / 6.30 |

(HHC-1 at 5% from r3 at 60 mm/s, with work instead of ALLIE: r4's early history is lost.)

**Findings:**
- **Energy per mass is the same for the three levels within 1.7% at the end and 3.4% at 10%.** Element choice alone moved HHC-2 by about 2% (5.10), so no ranking can be claimed. With the hourglass energy removed, the end values are 0.386 / 0.377 / 0.373 J/g (3.3% spread). To 20% strain, extra hierarchy gives no measurable gain in energy per mass with this material.
- Total force falls with level, mostly from the lower mass (2.658 / 2.524 / 2.430 g). Per mass, HHC-3 carries slightly more just after the knee (+3.7% over HHC-1 at 12%) and less at the end (−6%): the stiffening after about 14% is weaker at higher levels.
- Hourglass share rises with level at every strain, already in the linear range: more thin webs in bending [Likely].
- Not like for like with an RHC: no RHC run exists at T = 1.2 with this setup, and all values use the placeholder material.

**Hourglass options for HHC-3 (to decide):** (a) accept to 20% and report 6.3% with the HHC-2 evidence (spoke refinement changed force by at most 1.4%; CPE6M lowered energy by about 2% and force by up to 4.5%) [recommended for now]; (b) quote HHC-3 only to 12.6% specimen strain; (c) rerun with CPE6M and a lower mass-scaling target. All HHC runs will be repeated with Lomazzi's material card, so (c) is better decided then.
**Next proposed:** RHC at D = 9.801, T = 1.2 with the r4 setup, the missing reference.

**Watch:** element count and mesh checks in the build printout; PERCENT CHNG MASS and the initial stable increment in the data check (stop and review above about 15%); ALLAE/ALLIE, which may pass 5% before 20% strain (HHC-2 r1 ended at 4.97%) [Guessing].

Commands (Abaqus Command window, `cd /d E:\temporary`):
```
abaqus job=HHC3_planestrain_tie_exp_r1 datacheck cpus=4 double=both interactive
abaqus job=HHC3_planestrain_tie_exp_r1 continue cpus=4 double=both interactive
abaqus python scripts\extract_results_v2.py HHC3_planestrain_tie_exp_r1.odb
```

## 6. Plan

1. r4 completed and validated (Section 5.4). **Now: HHC-2 run 1 with the r4 setup (5.7).** Then HHC-3, and the RHC at T = 1.2 if decided.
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
| 1 | r4 done; decide next: HHC-2, HHC-3 and RHC (T = 1.2) with the r4 setup | Dinendra / Lomazzi |
| 1a | Fix the constants in `E:\temporary\extract_results.py` (H 57.1629, W 56.2050, GAP_TOP 0.0, MASS_T 2.6576028e-06) | Dinendra |
| 1b | Compare r1 and r3 deformed shapes at about 10% strain (r3 frame 50) | Dinendra |
| 2 | Extract r1 (to 12.2%) and r2 (to 6.8%) for the report to Lomazzi | Dinendra |
| 3 | Decide RHC re-baseline at D = 9.801, T = 1.2 | Dinendra / Lomazzi |
| 4 | Decide equal-density strategy | Dinendra / Lomazzi |
| 5 | HHC-2 and HHC-3 run scripts (after HHC-1 runs through) | Claude |
| 6 | Report the HHC-2 and HHC-3 geometry printouts at T = 1.2 | Dinendra |
| 7 | 0.25 mm mesh check of the baseline (status unknown) | Dinendra |
| 8 | HHC-3 `MIN_SLOT_AREA` (0.0 or 0.1) | Dinendra |
| 9 | Confirm HHC-2 middle ring diameter (5.5 vs 5 mm) and flexural-specimen wall (1 vs 0.5 mm) with the CAD author | Dinendra |
| 10 | Prony series (deferred); TPU coupon data at 5 and 500 mm/min | Lomazzi |
| 11 | Printability in Flexible 80A Resin V2: Formlabs' guidance gives minimum wall 0.6 mm (recommended 0.8), minimum hole 0.8 mm, and says the resin is not suited to very fine features or thin walls. HHC webs are 0.588 mm, slots 0.44 to 0.69 mm | Lomazzi |
| 11a | Confirm the print material: Flexible 80A V2 is a Formlabs SLA resin, not a TPU; update the paper's material wording | Dinendra / Lomazzi |
| 12 | ~~Commit run scripts to the repo~~ done (repo up to date, 17 December); commit `HHC2_planestrain_tie_exp_r1.py` | Dinendra |
| 12a | Run the data check from the command line only (r2's was started from the CAE Job Manager by accident; harmless) | Dinendra |
| 13 | High system time (r1 46%, r2 52% of CPU): possibly disk I/O; check if run time becomes a problem | Dinendra / Claude |
| 14 | Validation against experiment: nothing validated yet | both |
| 15 | Ask Lomazzi (meeting 15 December): RHC rerun at T = 1.2; density strategy; Explicit for all specimens; strain definition of his test; coupon curves; a stress-relaxation hold for the Prony series; printability | Dinendra |
| 17 | ~~Send the STL files to Lomazzi~~ done (17 December); agree print orientation | Dinendra |
| 19 | HHC-2 r3 (5.9) done: spoke refinement lowered ALLAE/ALLIE only 4.97 → 4.66%; response unchanged (force within 1.4%) | done |
| 20 | HHC-2 r4 (CPE6M) done (5.10). Decided 22 December: go on to HHC-3 with CPE4R; HHC-1 r5 not run for now | done |
| 21 | HHC-3 r1 done and compared (5.11). Decide: accept 6.3% hourglass energy for HHC-3 (recommended), limit it to 12.6% strain, or rerun; then the RHC at T = 1.2 | Dinendra / Lomazzi |
| 18 | When the material card arrives: update the material in the run scripts and rerun | Dinendra / Claude |
| 16 | Check the local strains (LE max) at the slot corners in r4's last frame against the coupon test range | Dinendra / Claude |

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
