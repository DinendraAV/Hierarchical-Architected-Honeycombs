# -*- coding: utf-8 -*-
# ---------------------------------------------------------------------------
# HHC1_planestrain_tie_r2.py - plane-strain quasi-static compression of the HHC-1 patch (run 2).
# Abaqus/CAE 2020 (Python 2.7).  Run:  File > Run Script, in an empty database (File > New Model Database).
#
# CHANGE FROM r1 (only this): SLOT_FILLET = 0.05 mm on every slot corner (r1: 0.0, sharp corners).
#   r1 stopped at 12.3 % strain: negative eigenvalues from increment 231, then excessive distortion at the
#   spoke-ring corners of the inner slots and divergence. The fillet removes the sharp re-entrant corners.
#   Consequences handled below: the slot-edge seed now also picks the fillet arcs, and the face area,
#   density and mass are slightly lower than in r1 (printed by the self-check).
#
# Geometry : build_hhc1_geometry.py (locked: D = 9.801, T = 1.2, pitch 11.001, NX = 5, NY = 7, 1 mm plates,
#            HHC-1 insert fused into all 32 cells, insert scale D/10, web factor 1.2), with SLOT_FILLET = 0.05.
# Analysis : IDENTICAL to the RHC baseline PS_v5_C30_tie_t161_ctrl_12 (build_planestrain_closed.py with
#            PLATEN_LINK = 'TIE', STEP_TYPE = 'DYNAMIC_QS'): same material, section, element type, platens,
#            tie, self-contact, step, increments, travel, speed and output requests.
#            The three lines that were added BY HAND to the baseline .inp are written by this script:
#                *Contact Controls, slave=S_HC, master=S_HC, stabilize
#                *Controls, parameters=time incrementation
#                , , , , , , , 15, , ,
# Only difference from the baseline: the MESH (geometry dependent). Global seed MESH_GLOBAL, every slot
# edge seeded at MESH_SLOT_EDGE (the narrowest HHC-1 ligament is the 0.588 mm web; slots are 0.686 mm wide).
#
# Outside Abaqus (plain python) the script runs only the geometry self-check.
# NOT tested inside Abaqus by the author: read the printout, then the data check.
# ---------------------------------------------------------------------------
from __future__ import division, print_function
import math, os, traceback

try:
    from abaqus import *
    from abaqusConstants import *
    import regionToolset
    from part import *
    from material import *
    from section import *
    from assembly import *
    from step import *
    from interaction import *
    from load import *
    from mesh import *
    from job import *
    from sketch import *
    IN_ABAQUS = True
except ImportError:
    IN_ABAQUS = False

# Abaqus' star imports can shadow Python built-ins (sum() failed with "found 'generator'"): restore them.
try:
    import __builtin__ as _bi
except ImportError:
    import builtins as _bi
sum, min, max, abs, all, any = _bi.sum, _bi.min, _bi.max, _bi.abs, _bi.all, _bi.any
round, len, range, sorted, zip, float, int = _bi.round, _bi.len, _bi.range, _bi.sorted, _bi.zip, _bi.float, _bi.int

# ======================= SETTINGS (edit here only) =========================
RUN_NAME   = 'HHC1_planestrain_tie_r2'  # model name and job name (an existing one is never replaced: _2, _3, ...)
PART_NAME  = 'ClosedCore'
SKETCH_NAME = 'coreProfile'

# ---- geometry (locked, = build_hhc1_geometry.py) ----
D        = 9.801                 # hole distance across flats
T        = 1.2                   # wall thickness
NX       = 5                     # holes in the even rows (odd rows have NX-1)
NY       = 7                     # rows, must be odd
PLATE_T  = 1.0                   # mm, closing plate on the top and on the bottom
HOLE_A0   = 5.0                  # HHC-1 hole apothem (unscaled)
RING_C0   = 4.0                  # ring centreline apothem
RING_T0   = 0.5                  # ring wall
PLUG_A0   = 3.0                  # solid plug apothem
SPOKE_W0  = 0.5                  # spoke width
INS_SCALE = D / (2.0 * HOLE_A0)  # 0.9801
WEB_FACTOR = 1.2
SLOT_FILLET = 0.05               # mm, radius on every slot corner (r1: 0.0, sharp)
DEPTH    = 1.0                   # mm, plane strain thickness (forces are per this depth)

# ---- material (= baseline: placeholder TPU, neo-Hookean, rate independent) ----
E_MPA = 67.0
NU    = 0.49
RHO   = 1.22e-9                  # tonne/mm^3

# ---- contact and platens (= baseline) ----
FRICTION = 0.3                   # core self-contact, penalty friction, hard normal
CONTACT_STABILIZE = True         # write *Contact Controls, slave=S_HC, master=S_HC, stabilize (as in the baseline)
CONTROLS_IA = 15                 # write *Controls, parameters=time incrementation with I_A = 15 (as in the baseline)
PLATEN_MARGIN = 5.0              # mm, platen overhang on each side
PLATEN_MESH   = 2.0              # mm
FLIP_PLATEN   = False

# ---- loading (= baseline) ----
SPEED_MM_MIN = 5.0               # mm/min
COMPRESS = 30.0                  # mm of top platen travel (TIE: no gaps)

# ---- mesh (the ONLY setting that differs from the baseline) ----
ELEMENT        = 'CPE4H'
MESH_GLOBAL    = 0.30            # mm, global seed
MESH_SLOT_EDGE = 0.13            # mm, seed on every slot edge

# ---- step (= baseline) ----
INIT_FRAC   = 1.0e-3
MAX_FRAC    = 1.0e-3
MIN_FRAC    = 1.0e-9
MAX_NUM_INC = 20000

# ---- output (= baseline) ----
FIELD_INTERVALS = 100
HIST_INTERVALS  = 400

# ---- job ----
CPUS           = 4
DATACHECK_ONLY = True            # True: data check only. False: full analysis. (only used if SUBMIT = True)
SUBMIT         = False           # False: only write the .inp (run it from the command line)
SAVE_CAE       = True
# ===========================================================================


def run(label, fn):
    try:
        out = fn()
        print('OK    : ' + label)
        return out
    except Exception as e:
        print('FAILED: %s  ->  %s' % (label, str(e)))
        traceback.print_exc()
        raise Exception('STOPPED at: ' + label + '. Send the lines above.')


SPEED = SPEED_MM_MIN / 60.0                      # mm/s
TRAVEL = COMPRESS                                # TIE: GAP_TOP = GAP_BOT = 0
T_STEP = TRAVEL / SPEED                          # 360 s


# ---- 0. pure geometry (no Abaqus calls; identical to build_hhc1_geometry.py) ----------------------------
def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def _norm(a):
    return math.hypot(a[0], a[1])


def _unit(a):
    n = _norm(a)
    return (a[0] / n, a[1] / n)


def _fillet_corner(prev_pt, v, next_pt, r):
    u1 = _unit(_sub(prev_pt, v))
    u2 = _unit(_sub(next_pt, v))
    cos_phi = max(-1.0, min(1.0, u1[0] * u2[0] + u1[1] * u2[1]))
    half = math.acos(cos_phi) / 2.0
    tan_len = r / math.tan(half)
    t1 = (v[0] + u1[0] * tan_len, v[1] + u1[1] * tan_len)
    t2 = (v[0] + u2[0] * tan_len, v[1] + u2[1] * tan_len)
    b = _unit((u1[0] + u2[0], u1[1] + u2[1]))
    dist = r / math.sin(half)
    c = (v[0] + b[0] * dist, v[1] + b[1] * dist)
    d_in = _sub(v, prev_pt)
    d_out = _sub(next_pt, v)
    cross = d_in[0] * d_out[1] - d_in[1] * d_out[0]
    return t1, t2, c, ('CCW' if cross > 0 else 'CW')


def _chain(points, flags, r):
    n = len(points)
    entry, exit_, arcs = [], [], []
    for i in range(n):
        v = points[i]
        if flags[i] and r > 0.0:
            t1, t2, c, d = _fillet_corner(points[i - 1], v, points[(i + 1) % n], r)
            entry.append(t1)
            exit_.append(t2)
            arcs.append((c, t1, t2, d))
        else:
            entry.append(v)
            exit_.append(v)
            arcs.append(None)
    segs = []
    for i in range(n):
        if arcs[i] is not None:
            c, t1, t2, d = arcs[i]
            segs.append(('A', c, t1, t2, d))
        j = (i + 1) % n
        if _norm(_sub(exit_[i], entry[j])) > 1e-9:
            segs.append(('L', exit_[i], entry[j]))
    return segs


def _dedupe(pts, flg=None):
    out_p, out_f = [], []
    for k, p in enumerate(pts):
        f = flg[k] if flg is not None else False
        if out_p and _norm(_sub(p, out_p[-1])) < 1e-9:
            out_f[-1] = out_f[-1] or f
            continue
        out_p.append(p)
        out_f.append(f)
    if len(out_p) > 1 and _norm(_sub(out_p[0], out_p[-1])) < 1e-9:
        out_p.pop()
        out_f.pop()
    return out_p, out_f


def loop_area(segs):
    a = 0.0
    for s in segs:
        if s[0] == 'L':
            (x1, y1), (x2, y2) = s[1], s[2]
            a += 0.5 * (x1 * y2 - x2 * y1)
        else:
            c, p1, p2, dr = s[1], s[2], s[3], s[4]
            rho = _norm(_sub(p1, c))
            a1 = math.atan2(p1[1] - c[1], p1[0] - c[0])
            a2 = math.atan2(p2[1] - c[1], p2[0] - c[0])
            sweep = ((a2 - a1) % (2.0 * math.pi)) if dr == 'CCW' else -((a1 - a2) % (2.0 * math.pi))
            e = a1 + sweep
            integral = rho * (c[0] * (math.sin(e) - math.sin(a1))
                              - c[1] * (math.cos(e) - math.cos(a1))) + rho * rho * sweep
            a += 0.5 * integral
    return a


def _poly_area(poly):
    a = 0.0
    n = len(poly)
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        a += 0.5 * (x1 * y2 - x2 * y1)
    return a


def outer_loop(d, t, nx, ny, plate_t):
    if ny % 2 != 1:
        raise ValueError('NY must be odd so that the first and last rows are both even-type rows')
    pitch = d + t
    big_r = pitch / math.sqrt(3.0)
    row_pitch = 1.5 * big_r
    o = t / 2.0
    delta = o / math.sqrt(3.0)
    width = nx * pitch + t
    height = (ny - 1) * row_pitch
    left = [(0.0, -plate_t)]
    for j in range(0, ny - 1, 2):
        cy = j * row_pitch
        left += [(0.0, cy + big_r / 2.0 + delta),
                 (pitch / 2.0, cy + big_r + delta),
                 (pitch / 2.0, cy + 2.0 * big_r - delta),
                 (0.0, cy + 2.5 * big_r - delta)]
    left.append((0.0, height + plate_t))
    right = [(width - x, y) for (x, y) in left]
    pts = [(0.0, -plate_t), (width, -plate_t)]
    for p in right[1:]:
        pts.append(p)
    for p in list(reversed(left))[:-1]:
        pts.append(p)
    out_p, out_f = _dedupe(pts)
    return _chain(out_p, [False] * len(out_p), 0.0), width, height


def cell_centres(d, t, nx, ny):
    pitch = d + t
    big_r = pitch / math.sqrt(3.0)
    row_pitch = 1.5 * big_r
    o = t / 2.0
    even_x = [pitch / 2.0 + o + i * pitch for i in range(nx)]
    odd_x = [pitch + o + i * pitch for i in range(nx - 1)]
    out = []
    for j in range(ny):
        for cx in (even_x if j % 2 == 0 else odd_x):
            out.append((cx, j * row_pitch, j))
    return out


def slot_ranges(s, web_factor):
    t_ring = RING_T0 * web_factor * s
    w = SPOKE_W0 * web_factor * s
    a_c = RING_C0 * s
    inner = (PLUG_A0 * s, a_c - t_ring / 2.0)
    outer = (a_c + t_ring / 2.0, HOLE_A0 * s)
    return inner, outer, w


def _clip_halfplane(poly, keep):
    out = []
    n = len(poly)
    for i in range(n):
        a, b = poly[i], poly[(i + 1) % n]
        fa, fb = keep(a), keep(b)
        if fa >= 0.0:
            out.append(a)
        if (fa >= 0.0) != (fb >= 0.0):
            tt = fa / (fa - fb)
            out.append((a[0] + tt * (b[0] - a[0]), a[1] + tt * (b[1] - a[1])))
    return out


def _check_fillets(poly, r, label):
    """Every edge must be at least as long as the two tangent lengths that fall on it (from build_hhc1_geometry.py)."""
    if r <= 0.0:
        return
    n = len(poly)
    tl = []
    for i in range(n):
        u1 = _unit(_sub(poly[i - 1], poly[i]))
        u2 = _unit(_sub(poly[(i + 1) % n], poly[i]))
        cosp = max(-1.0, min(1.0, u1[0] * u2[0] + u1[1] * u2[1]))
        tl.append(r / math.tan(math.acos(cosp) / 2.0))
    for i in range(n):
        j = (i + 1) % n
        if _norm(_sub(poly[j], poly[i])) < tl[i] + tl[j] - 1e-9:
            raise Exception('slot fillet R = %g does not fit on an edge of %s' % (r, label))


def build_voids(cells, s, web_factor, r):
    (iu1, iu2), (ou1, ou2), w = slot_ranges(s, web_factor)
    s3 = math.sqrt(3.0)
    voids = []
    for cx, cy, row in cells:
        for phi in (0, 60, 120, 180, 240, 300):
            cph, sph = math.cos(math.radians(phi)), math.sin(math.radians(phi))
            for (u1, u2) in ((iu1, iu2), (ou1, ou2)):
                v1 = (u1 - w) / s3
                v2 = (u2 - w) / s3
                loc = [(u1, -v1), (u2, -v2), (u2, v2), (u1, v1)]
                poly = [(cx + u * cph - v * sph, cy + u * sph + v * cph) for (u, v) in loc]
                if row == 0:
                    poly = _clip_halfplane(poly, lambda p: p[1] - cy)
                elif row == NY - 1:
                    poly = _clip_halfplane(poly, lambda p: cy - p[1])
                poly, _f = _dedupe(poly)
                if len(poly) < 3 or abs(_poly_area(poly)) < 1e-9:
                    continue
                _check_fillets(poly, r, 'slot (cell %.3f, %.3f, phi %d)' % (cx, cy, phi))
                voids.append(_chain(poly, [True] * len(poly), r))
    return voids


def expected_area(loops):
    return abs(loop_area(loops[0])) - sum(abs(loop_area(l)) for l in loops[1:])


def self_check():
    outer, width, height = outer_loop(D, T, NX, NY, PLATE_T)
    cells = cell_centres(D, T, NX, NY)
    voids = build_voids(cells, INS_SCALE, WEB_FACTOR, SLOT_FILLET)
    loops = [outer] + voids
    n_full = len([c for c in cells if 0 < c[2] < NY - 1])
    n_half = len(cells) - n_full
    if len(voids) != 12 * n_full + 8 * n_half:
        raise Exception('unexpected number of slot loops: %d' % len(voids))
    a_face = expected_area(loops)
    print('      HHC-1: D=%.4f T=%.4f, %d cells (%d full + %d half), %d slot loops'
          % (D, T, len(cells), n_full, n_half, len(voids)))
    print('      patch %.4f x %.4f mm; face area %.4f mm^2; rho lattice %.4f; rho with plates %.4f'
          % (width, height + 2 * PLATE_T, a_face, (a_face - 2.0 * PLATE_T * width) / (width * height),
             a_face / (width * (height + 2.0 * PLATE_T))))
    return loops, width, height


LOOPS, W_TRANS, H_LAT = run('HHC-1 geometry self-check', self_check)
Y_LO = -PLATE_T
Y_HI = H_LAT + PLATE_T
cen_t = 0.5 * W_TRANS
# a point in the middle of every slot edge, straight line or fillet arc (for the slot-edge seed)
SLOT_EDGE_MIDS = []
for _loop in LOOPS[1:]:
    for _s in _loop:
        if _s[0] == 'L':
            SLOT_EDGE_MIDS.append((0.5 * (_s[1][0] + _s[2][0]), 0.5 * (_s[1][1] + _s[2][1]), 0.0))
        else:
            _c, _p1, _p2, _dr = _s[1], _s[2], _s[3], _s[4]
            _rr = _norm(_sub(_p1, _c))
            _a1 = math.atan2(_p1[1] - _c[1], _p1[0] - _c[0])
            _a2 = math.atan2(_p2[1] - _c[1], _p2[0] - _c[0])
            _sw = ((_a2 - _a1) % (2.0 * math.pi)) if _dr == 'CCW' else -((_a1 - _a2) % (2.0 * math.pi))
            _am = _a1 + 0.5 * _sw
            SLOT_EDGE_MIDS.append((_c[0] + _rr * math.cos(_am), _c[1] + _rr * math.sin(_am), 0.0))
print('      slot edges to seed (lines + fillet arcs): %d' % len(SLOT_EDGE_MIDS))
MASS_EXPECTED = expected_area(LOOPS) * DEPTH * RHO

if not IN_ABAQUS:
    print('Not in Abaqus: geometry self-check only.')
    raise SystemExit(0)


# ---- 1. new empty model ---------------------------------------------------------------------------
MODEL_NAME = RUN_NAME


def b_model():
    global MODEL_NAME
    k = 1
    while MODEL_NAME in mdb.models.keys() or os.path.exists(os.path.join(os.getcwd(), MODEL_NAME + '.cae')):
        k += 1
        MODEL_NAME = '%s_%d' % (RUN_NAME, k)
    if MODEL_NAME != RUN_NAME:
        print("      '%s' already exists; the new model is called '%s'" % (RUN_NAME, MODEL_NAME))
    mdb.Model(name=MODEL_NAME)
run('new empty model', b_model)
m = mdb.models[MODEL_NAME]


# ---- 2. geometry: one part, one face ----------------------------------------------------------------
def b_geometry():
    global p
    sk = m.ConstrainedSketch(name=SKETCH_NAME, sheetSize=200.0)
    for loop in LOOPS:
        for s in loop:
            if s[0] == 'L':
                sk.Line(point1=s[1], point2=s[2])
            else:
                sk.ArcByCenterEnds(center=s[1], point1=s[2], point2=s[3],
                                   direction=(COUNTERCLOCKWISE if s[4] == 'CCW' else CLOCKWISE))
    p = m.Part(name=PART_NAME, dimensionality=TWO_D_PLANAR, type=DEFORMABLE_BODY)
    p.BaseShell(sketch=sk)
    xs = [v.pointOn[0][0] for v in p.vertices]
    ys = [v.pointOn[0][1] for v in p.vertices]
    area = p.getArea(p.faces)
    print('      faces in part         : %d' % len(p.faces))
    print('      bounding box x        : %.4f to %.4f  (target 0 to %.4f)' % (min(xs), max(xs), W_TRANS))
    print('      bounding box y        : %.4f to %.4f  (target %.4f to %.4f)' % (min(ys), max(ys), Y_LO, Y_HI))
    print('      Abaqus face area      : %.4f mm^2  (script %.4f)' % (area, expected_area(LOOPS)))
    if len(p.faces) != 1:
        raise Exception('the part has %d faces instead of 1' % len(p.faces))
    if abs(area - expected_area(LOOPS)) > 1.0e-3 * expected_area(LOOPS):
        raise Exception('Abaqus area differs from the script area by more than 0.1 %')
run('HHC-1 closed core geometry (lattice + plates + fused inserts, one face)', b_geometry)


# ---- 3. material and section (= baseline) -------------------------------------------------------------
def b_material():
    C10 = E_MPA / (4.0 * (1.0 + NU))
    D1 = 6.0 * (1.0 - 2.0 * NU) / E_MPA
    print('      neo-Hooke: C10 = %.4f MPa, D1 = %.6f 1/MPa (E = %g, nu = %g)' % (C10, D1, E_MPA, NU))
    mat = m.Material(name='TPU')
    mat.Density(table=((RHO,),))
    mat.Hyperelastic(materialType=ISOTROPIC, table=((C10, D1),), testData=OFF,
                     type=NEO_HOOKE, volumetricResponse=VOLUMETRIC_DATA)
    m.HomogeneousSolidSection(name='Section-TPU', material='TPU', thickness=DEPTH)
    p.Set(faces=p.faces, name='HC_FACES')
    p.SectionAssignment(region=p.sets['HC_FACES'], sectionName='Section-TPU', offset=0.0,
                        offsetType=MIDDLE_SURFACE, offsetField='',
                        thicknessAssignment=FROM_SECTION)
run('TPU material, plane strain section (depth %g mm)' % DEPTH, b_material)


# ---- 4. mesh (geometry dependent: global seed + slot-edge seed) --------------------------------------
def b_mesh():
    p.setElementType(regions=(p.faces,), elemTypes=(
        ElemType(elemCode=CPE4H, elemLibrary=STANDARD),
        ElemType(elemCode=CPE3H, elemLibrary=STANDARD)))
    p.seedPart(size=MESH_GLOBAL, deviationFactor=0.1, minSizeFactor=0.1)
    n_found = 0
    CH = 100
    for i in range(0, len(SLOT_EDGE_MIDS), CH):
        chunk = SLOT_EDGE_MIDS[i:i + CH]
        ed = p.edges.findAt(*[(mp,) for mp in chunk])
        n_found += len(ed)
        p.seedEdgeBySize(edges=ed, size=MESH_SLOT_EDGE, deviationFactor=0.1, minSizeFactor=0.1,
                         constraint=FINER)
    print('      slot edges seeded at %.3f mm: %d of %d' % (MESH_SLOT_EDGE, n_found, len(SLOT_EDGE_MIDS)))
    if n_found != len(SLOT_EDGE_MIDS):
        raise Exception('not every slot edge was found for seeding')
    p.setMeshControls(regions=p.faces, elemShape=QUAD, technique=FREE, algorithm=MEDIAL_AXIS)
    p.generateMesh()
    unmeshed = None
    try:
        unmeshed = p.getUnmeshedRegions()
    except AttributeError:
        pass
    if unmeshed:
        print('      quad-only medial-axis mesh failed, retrying quad-dominated')
        p.setMeshControls(regions=p.faces, elemShape=QUAD_DOMINATED, technique=FREE)
        p.generateMesh()
        unmeshed = p.getUnmeshedRegions()
        if unmeshed:
            raise Exception('part has unmeshed regions')
    n_tri = len([e for e in p.elements if len(e.connectivity) == 3])
    print('      closed core: %d elements (%d triangles), %d nodes; global %.3f mm, slot edges %.3f mm, %s'
          % (len(p.elements), n_tri, len(p.nodes), MESH_GLOBAL, MESH_SLOT_EDGE, ELEMENT))
    if n_tri:
        print('      WARNING: %d triangular elements (CPE3H)' % n_tri)
    try:
        q = p.verifyMeshQuality(criterion=ANALYSIS_CHECKS, regions=(p.faces,))
        print('      analysis checks: %s' % str(q))
    except Exception as e:
        print('      (mesh verify skipped: %s)' % str(e))
run('mesh, %s plane strain' % ELEMENT, b_mesh)


# ---- 5. platens (= baseline) -----------------------------------------------------------------------
PLANE_TOP = Y_HI
PLANE_BOT = Y_LO
T0 = -PLATEN_MARGIN
T1 = W_TRANS + PLATEN_MARGIN


def wire_ends(plane, normal_sign):
    sgn = -normal_sign if FLIP_PLATEN else normal_sign
    n = (0.0, float(sgn))
    tang = (n[1], -n[0])
    a_pt, b_pt = (T0, plane), (T1, plane)
    d = (b_pt[0] - a_pt[0], b_pt[1] - a_pt[1])
    if d[0] * tang[0] + d[1] * tang[1] < 0.0:
        a_pt, b_pt = b_pt, a_pt
    return a_pt, b_pt


def make_platen(name, plane, normal_sign):
    p1, p2 = wire_ends(plane, normal_sign)
    s = m.ConstrainedSketch(name='__profile__', sheetSize=200.0)
    s.Line(point1=p1, point2=p2)
    pp = m.Part(name=name, dimensionality=TWO_D_PLANAR, type=DISCRETE_RIGID_SURFACE)
    pp.BaseWire(sketch=s)
    del m.sketches['__profile__']
    pp.seedPart(size=PLATEN_MESH, deviationFactor=0.1, minSizeFactor=0.1)
    pp.generateMesh()
    print('      %s: wire from (%.3f, %.3f) to (%.3f, %.3f), %d elements'
          % (name, p1[0], p1[1], p2[0], p2[1], len(pp.elements)))


def b_platens():
    make_platen('Platen-Top', PLANE_TOP, -1)
    make_platen('Platen-Bot', PLANE_BOT, +1)
run('platen parts (discrete rigid wires)', b_platens)


# ---- 6. assembly, reference points, rigid bodies, surfaces (= baseline, TIE) -------------------------
a = m.rootAssembly


def b_assembly():
    a.DatumCsysByDefault(CARTESIAN)
    a.Instance(name='HC-1', part=p, dependent=ON)
    for name, plane, tag in (('Platen-Top', PLANE_TOP, 'TOP'), ('Platen-Bot', PLANE_BOT, 'BOT')):
        a.Instance(name=name, part=m.parts[name], dependent=ON)
        rpf = a.ReferencePoint(point=(cen_t, plane, 0.0))
        rp = a.referencePoints[rpf.id]
        a.Set(referencePoints=(rp,), name='RP_' + tag)
        m.RigidBody(name='RB-' + tag, refPointRegion=regionToolset.Region(referencePoints=(rp,)),
                    bodyRegion=regionToolset.Region(edges=a.instances[name].edges))
    a.Surface(side1Edges=a.instances['HC-1'].edges, name='S_HC')
    a.Surface(side1Edges=a.instances['Platen-Top'].edges, name='S_PTOP')
    a.Surface(side1Edges=a.instances['Platen-Bot'].edges, name='S_PBOT')
    for sname, plane in (('S_PLATE_TOP', Y_HI), ('S_PLATE_BOT', Y_LO)):
        ed = a.instances['HC-1'].edges.findAt(((cen_t, plane, 0.0),))
        if len(ed) != 1:
            raise Exception('could not find the plate outer edge at y = %.4f (found %d)' % (plane, len(ed)))
        a.Surface(side1Edges=ed, name=sname)
    print('      top platen at y = %.4f, bottom platen at y = %.4f (no gaps, TIE)' % (PLANE_TOP, PLANE_BOT))
run('assembly, platens as rigid bodies, surfaces', b_assembly)


# ---- 7. step (= baseline) ----------------------------------------------------------------------------
def b_step():
    m.ImplicitDynamicsStep(name='Step-1', previous='Initial', timePeriod=T_STEP,
                           application=QUASI_STATIC, nlgeom=ON, amplitude=RAMP,
                           maxNumInc=MAX_NUM_INC, initialInc=T_STEP * INIT_FRAC,
                           minInc=T_STEP * MIN_FRAC, maxInc=T_STEP * MAX_FRAC)
run('implicit dynamic quasi-static step %.1f s, nlgeom on' % T_STEP, b_step)


# ---- 8. boundary conditions (= baseline) ---------------------------------------------------------------
def b_bc():
    m.DisplacementBC(name='BC-Bot', createStepName='Initial', region=a.sets['RP_BOT'],
                     u1=SET, u2=SET, ur3=SET, amplitude=UNSET, distributionType=UNIFORM,
                     fieldName='', localCsys=None)
    m.DisplacementBC(name='BC-Top', createStepName='Initial', region=a.sets['RP_TOP'],
                     u1=SET, u2=SET, ur3=SET, amplitude=UNSET, distributionType=UNIFORM,
                     fieldName='', localCsys=None)
    m.boundaryConditions['BC-Top'].setValuesInStep(stepName='Step-1', u2=-TRAVEL)
    print('      top platen: U2 = %g mm over %.2f s (%g mm/min), U1 and UR3 fixed' % (-TRAVEL, T_STEP, SPEED_MM_MIN))
run('boundary conditions', b_bc)


# ---- 9. contact and tie (= baseline) ---------------------------------------------------------------------
def b_contact():
    prop = m.ContactProperty('IntProp-1')
    prop.TangentialBehavior(formulation=PENALTY, directionality=ISOTROPIC, slipRateDependency=OFF,
        pressureDependency=OFF, temperatureDependency=OFF, dependencies=0,
        table=((FRICTION,),), shearStressLimit=None, maximumElasticSlip=FRACTION,
        fraction=0.005, elasticSlipStiffness=None)
    prop.NormalBehavior(pressureOverclosure=HARD, allowSeparation=ON,
                        constraintEnforcementMethod=DEFAULT)
    m.SelfContactStd(name='Int-Self', createStepName='Initial', surface=a.surfaces['S_HC'],
                     interactionProperty='IntProp-1', thickness=ON)
    for tag, sname, pname in (('TOP', 'S_PTOP', 'S_PLATE_TOP'), ('BOT', 'S_PBOT', 'S_PLATE_BOT')):
        m.Tie(name='Tie-' + tag, master=a.surfaces[sname], slave=a.surfaces[pname],
              adjust=OFF, positionToleranceMethod=COMPUTED, tieRotations=OFF, thickness=ON)
run('contact: self-contact friction %g; platens tied to the plates' % FRICTION, b_contact)


# ---- 10. output requests (= baseline) -------------------------------------------------------------------
def b_output():
    m.fieldOutputRequests['F-Output-1'].setValues(variables=('U', 'RF'),
                                                  numIntervals=FIELD_INTERVALS, timeMarks=OFF)
    m.FieldOutputRequest(name='F-Output-HC', createStepName='Step-1',
                         region=a.instances['HC-1'].sets['HC_FACES'], variables=('S', 'LE'),
                         numIntervals=FIELD_INTERVALS, timeMarks=OFF,
                         sectionPoints=DEFAULT, rebar=EXCLUDE)
    m.historyOutputRequests['H-Output-1'].setValues(
        variables=('ALLAE', 'ALLIE', 'ALLKE', 'ALLSD', 'ALLWK', 'ALLFD', 'ETOTAL'),
        numIntervals=HIST_INTERVALS, timeMarks=OFF)
    for tag in ('TOP', 'BOT'):
        m.HistoryOutputRequest(name='H-Output-' + tag, createStepName='Step-1',
            region=a.sets['RP_' + tag], variables=('U1', 'U2', 'RF1', 'RF2'),
            numIntervals=HIST_INTERVALS, timeMarks=OFF, sectionPoints=DEFAULT, rebar=EXCLUDE)
run('output requests', b_output)


# ---- 11. the baseline's hand-added .inp lines, written into the keywords ----------------------------------
def b_keywords():
    lines = []
    if CONTACT_STABILIZE:
        lines.append('*Contact Controls, slave=S_HC, master=S_HC, stabilize')
    if CONTROLS_IA is not None:
        lines.append('*Controls, parameters=time incrementation')
        lines.append(', , , , , , , %d, , ,' % CONTROLS_IA)
    if not lines:
        return
    kb = m.keywordBlock
    kb.synchVersions(storeNodesAndElements=False)
    pos = None
    for i, blk in enumerate(kb.sieBlocks):
        if any(ln.strip().lower().startswith('*dynamic') for ln in blk.splitlines()):
            pos = i
            break
    if pos is None:
        raise Exception('the *Dynamic block of Step-1 was not found in the keywords')
    kb.insert(pos, '\n'.join(lines))
    for ln in lines:
        print('      added after *Dynamic: %s' % ln)
run('stabilization and time-incrementation lines (as in the baseline .inp)', b_keywords)


# ---- 12. job ------------------------------------------------------------------------------------------------
mass_t = None
try:
    mass_t = a.getMassProperties(regions=(a.instances['HC-1'],))['mass']
except Exception as e:
    print('      (mass properties not available: %s)' % str(e))

jname = RUN_NAME
_k = 1
while jname in mdb.jobs.keys() or os.path.exists(os.path.join(os.getcwd(), jname + '.odb')) \
        or os.path.exists(os.path.join(os.getcwd(), jname + '.inp')):
    _k += 1
    jname = '%s_%d' % (RUN_NAME, _k)


def b_job():
    j = mdb.Job(name=jname, model=MODEL_NAME, description='', type=ANALYSIS,
                memory=90, memoryUnits=PERCENTAGE, numCpus=CPUS, numDomains=CPUS,
                multiprocessingMode=DEFAULT, resultsFormat=ODB,
                echoPrint=OFF, modelPrint=OFF, contactPrint=OFF, historyPrint=OFF)
    j.writeInput(consistencyChecking=OFF)
    inp = os.path.join(os.getcwd(), jname + '.inp')
    f = open(inp)
    try:
        txt = f.read().lower()
    finally:
        f.close()
    for key in ('*contact controls, slave=s_hc, master=s_hc, stabilize',
                '*controls, parameters=time incrementation', '*tie, name=tie-top', '*dynamic'):
        print('      .inp contains "%s": %s' % (key, key in txt))
    print('      wrote %s.inp in %s' % (jname, os.getcwd()))
    if SAVE_CAE:
        mdb.saveAs(pathName=os.path.join(os.getcwd(), MODEL_NAME))
        print('      saved %s.cae' % MODEL_NAME)
    if SUBMIT:
        j.submit(consistencyChecking=OFF, datacheckJob=DATACHECK_ONLY)
        j.waitForCompletion()
run('job %s' % jname, b_job)

print('')
print('==================== SUMMARY ====================')
print('job / model        : %s / %s' % (jname, MODEL_NAME))
print('procedure          : Abaqus/Standard implicit dynamic, quasi-static, nlgeom ON, ramp (= baseline)')
print('element / mesh     : %s; global %.3f mm, slot edges %.3f mm' % (ELEMENT, MESH_GLOBAL, MESH_SLOT_EDGE))
print('lattice height H   : %.4f mm;  total height %.4f mm;  width W %.4f mm;  depth %g mm'
      % (H_LAT, Y_HI - Y_LO, W_TRANS, DEPTH))
if mass_t is not None:
    print('mass (core+plates) : %.7e tonne  (expected %.7e)' % (mass_t, MASS_EXPECTED))
print('platen travel      : %.3f mm at %g mm/min, step time %.1f s, nominal strain %.1f %% of H'
      % (TRAVEL, SPEED_MM_MIN, T_STEP, 100.0 * TRAVEL / H_LAT))
print('EXTRACTION         : extract_results.py with H = %.4f, W = %.4f, GAP_TOP = 0.0, MASS_T = %.7E'
      % (H_LAT, W_TRANS, mass_t if mass_t is not None else MASS_EXPECTED))
print('RUN                : abaqus job=%s cpus=%d interactive   (in %s)' % (jname, CPUS, os.getcwd()))
