# -*- coding: utf-8 -*-
# ---------------------------------------------------------------------------
# build_hhc3_geometry.py - GEOMETRY ONLY (no material, step, contact or mesh).
# HHC-3 patch = the RHC patch of build_planestrain_closed.py (same D, T, NX, NY, 1 mm plates, same outline)
# with an HHC-3 web insert fused into EVERY cell, as ONE face / ONE part. Abaqus/CAE 2020 (Python 2.7).
#
# Run in Abaqus:  File > Run Script...   (builds model HHC3_GEOMETRY, part ClosedCore, sketch coreProfile)
# Run outside Abaqus (plain python, no abaqus module): runs the geometry self-check and, if matplotlib is
# installed, writes hhc3_geometry_preview.png. NOT tested inside Abaqus by the author: read the printout.
#
# Design (locked, same choices as build_hhc1_geometry.py / build_hhc2_geometry.py):
#   - Host: RHC patch, pointy-top hexagonal cells, load axis Y, origin at the bottom-left of the lattice,
#     plates of PLATE_T below y = 0 and above y = H_LAT (same outline as build_planestrain_closed.py).
#   - Insert = HHC-3 insert (measured on FLEX_H3.stp, reproduced by this rule to 0.002 % of its area),
#     unit hole apothem 5.0, three nested levels:
#       core 0.75 | gap 0.5 | ring 3 (centreline 1.5, wall 0.5) | gap 0.75 | ring 2 (centreline 2.75) |
#       gap 0.75 | ring 1 (centreline 4.0) | gap 0.75 | hole wall 5.0,
#       joined by 6 radial spokes of width 0.5 along the vertex diagonals (they reach the hole corners).
#   - Insert scaled by INS_SCALE = D / 10 so its outer profile equals the RHC hole (across flats D).
#   - Webs (all three ring walls and the spoke width) thickened by WEB_FACTOR about their centrelines; the
#     core and the hole fit are unchanged.
#   - Matrix and inserts are fused: the only voids left are the SLOTS (24 per full cell; 16 per plate-side
#     half cell, clipped at the lattice base / top). Slot corners are SHARP (SLOT_FILLET = 0.0, as in the
#     STEP files); a radius can be set, it is then reduced slot by slot only where it does not fit.
#   - The 0.5 mm matrix hole fillets of the old RHC disappear inside the fused spokes (checked), so the
#     RHC hole loops are not used; the outer loop is the baseline outer loop (plates, zigzag edges).
# Expected for the default settings (D = 9.801, T = 1.2, pitch 11.001): patch 56.2050 x 59.1629 mm,
#   32 cells (22 full + 10 half), 688 void loops, ONE face, face area about 1991.7 mm^2,
#   rho(lattice, no plates) about 0.585 and 0.599 with the plates. Insert scale 0.9801, web 0.588 mm.
# ---------------------------------------------------------------------------
from __future__ import division, print_function
import math, os, sys, traceback

try:
    from abaqus import *
    from abaqusConstants import *
    from part import *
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
MODEL_NAME = 'HHC3_GEOMETRY'     # new model; an existing model/.cae of that name is never replaced (_2, _3, ...)
PART_NAME  = 'ClosedCore'        # same part name as build_planestrain_closed.py
SKETCH_NAME = 'coreProfile'      # same sketch name as build_planestrain_closed.py

# RHC host: D and T must equal those of the RHC baseline run (D = 9.801, T = 1.2, pitch 11.001)
D        = 9.801                 # hole distance across flats
T        = 1.2                   # wall thickness
NX       = 5                     # holes in the even rows (odd rows have NX-1)
NY       = 7                     # rows, must be odd
PLATE_T  = 1.0                   # mm, closing plate on the top and on the bottom

# HHC-3 insert (unscaled values as measured, mm) and the locked tweaks
HOLE_A0   = 5.0                  # hole apothem (hole 10.0 across flats)
RINGS0    = ((1.5, 0.5), (2.75, 0.5), (4.0, 0.5))   # (centreline apothem, wall) of ring 3 (inner) ... ring 1 (outer)
CORE_A0   = 0.75                 # solid core apothem
SPOKE_W0  = 0.5                  # spoke width
INS_SCALE = D / (2.0 * HOLE_A0)  # 0.9801 (D = 9.801): insert outer profile = RHC hole
WEB_FACTOR = 1.2                 # ring wall and spoke width x1.2 (locked)
SLOT_FILLET = 0.0                # mm, radius on every slot corner. 0.0 = sharp corners (as in the STEP files).
                                 # (0.15 was the earlier choice; the slots then look like rounded bars); reduced per slot only where it does not fit
MIN_SLOT_AREA = 0.0              # mm^2: slots smaller than this are left SOLID (0.0 = keep every slot, as in the
                                 # locked drawing; 0.1 would fill the 20 tiny plate-side slivers, 668 loops left)

MAKE_3D_COPY = False             # True: also extrude a 3D part (DEPTH) for STEP export
DEPTH        = 1.0
SAVE_CAE     = True              # IN Abaqus: save the database in the work directory
PREVIEW_PNG  = True              # outside Abaqus: write hhc3_geometry_preview.png (needs matplotlib)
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


# ---- 0. pure geometry (no Abaqus calls) -----------------------------------------------------------
# loop format = list of segments, as in build_planestrain_closed.py:
#   ('L', p1, p2)   or   ('A', centre, p1, p2, 'CCW'|'CW')
def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def _norm(a):
    return math.hypot(a[0], a[1])


def _unit(a):
    n = _norm(a)
    return (a[0] / n, a[1] / n)


def _fillet_corner(prev_pt, v, next_pt, r):
    """(tangent point on the previous edge, tangent point on the next edge, arc centre, 'CCW' or 'CW')."""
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
    """Closed chain of points; flags[i] True = fillet vertex i."""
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
    """Signed area by Green's theorem (CCW positive)."""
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


def outer_loop(d, t, nx, ny, plate_t):
    """Outer loop of build_planestrain_closed.py (plates included, sharp corners, zigzag side edges)."""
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
    """[(cx, cy, row)] of all NX*ceil(NY/2) + (NX-1)*floor(NY/2) cells of the RHC patch."""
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
    """Radial (apothem) ranges (u1, u2) of the slot rings, from the core outwards, all scaled by s, and the web
    width. returns ([gap 1 (core) ... gap 4 (outer)], web_w)"""
    w = SPOKE_W0 * web_factor * s
    faces = [(c - t0 * web_factor / 2.0, c + t0 * web_factor / 2.0) for (c, t0) in RINGS0]
    edges = [CORE_A0] + [x for pair in faces for x in pair] + [HOLE_A0]
    n = len(RINGS0) + 1
    ranges = [(edges[2 * i] * s, edges[2 * i + 1] * s) for i in range(n)]
    return ranges, w


def _clip_halfplane(poly, keep):
    """Sutherland-Hodgman against one half-plane. keep(p) returns a signed value, >= 0 = inside."""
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


def _max_fillet(poly):
    """Largest radius that fits at every corner of a convex polygon: each edge must be at least as long as the
    two tangent lengths (r / tan(half angle)) that fall on it."""
    n = len(poly)
    c = []
    for i in range(n):
        u1 = _unit(_sub(poly[i - 1], poly[i]))
        u2 = _unit(_sub(poly[(i + 1) % n], poly[i]))
        cosp = max(-1.0, min(1.0, u1[0] * u2[0] + u1[1] * u2[1]))
        th = math.acos(cosp)
        c.append(1.0 / math.tan(th / 2.0) if th < math.pi - 1e-6 else 0.0)
    r = 1e9
    for i in range(n):
        j = (i + 1) % n
        d = c[i] + c[j]
        if d > 1e-9:
            r = min(r, _norm(_sub(poly[j], poly[i])) / d)
    return r


def build_voids(cells, height, s, web_factor, r):
    """Slot loops (filleted at every corner). One loop per slot; slots of the plate-side cells are clipped
    at y = 0 (bottom row) / y = height (top row) and the part that lies in the plate side is dropped."""
    ranges, w = slot_ranges(s, web_factor)
    s3 = math.sqrt(3.0)
    voids = []
    info = {'full_cells': 0, 'half_cells': 0, 'full_slots': 0, 'clipped_slots': 0, 'reduced': 0,
            'dropped': 0, 'min_r': r}
    for cx, cy, row in cells:
        n_before = len(voids)
        for phi in (0, 60, 120, 180, 240, 300):
            cph, sph = math.cos(math.radians(phi)), math.sin(math.radians(phi))
            for (u1, u2) in ranges:
                v1 = (u1 - w) / s3
                v2 = (u2 - w) / s3
                loc = [(u1, -v1), (u2, -v2), (u2, v2), (u1, v1)]           # CCW, local (u along the flat normal)
                poly = [(cx + u * cph - v * sph, cy + u * sph + v * cph) for (u, v) in loc]
                full = True
                if row == 0:
                    poly = _clip_halfplane(poly, lambda p: p[1] - cy)
                    full = False
                elif row == NY - 1:
                    poly = _clip_halfplane(poly, lambda p: cy - p[1])
                    full = False
                # a slot touched by the clip line counts as clipped only if the polygon actually changed
                poly, _f = _dedupe(poly)
                if len(poly) < 3:
                    continue
                if abs(_poly_area(poly)) < 1e-9:
                    continue
                if not full:
                    full = abs(abs(_poly_area(poly)) - abs(_poly_area(
                        [(cx + u * cph - v * sph, cy + u * sph + v * cph) for (u, v) in loc]))) < 1e-9
                if abs(_poly_area(poly)) < MIN_SLOT_AREA:
                    info['dropped'] += 1
                    continue
                r_slot = min(r, 0.999 * _max_fillet(poly)) if r > 0.0 else 0.0
                if SLOT_FILLET > 0.0 and r_slot < 1e-4:
                    raise Exception('no fillet fits on a slot (cell %.3f, %.3f, phi %d)' % (cx, cy, phi))
                if r_slot < r - 1e-9:
                    info['reduced'] += 1
                    info['min_r'] = min(info['min_r'], r_slot)
                voids.append(_chain(poly, [True] * len(poly), r_slot))
                info['full_slots' if full else 'clipped_slots'] += 1
        if row in (0, NY - 1):
            info['half_cells'] += 1
        else:
            info['full_cells'] += 1
    return voids, info


def _poly_area(poly):
    a = 0.0
    n = len(poly)
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        a += 0.5 * (x1 * y2 - x2 * y1)
    return a


def build_loops_hhc3():
    outer, width, height = outer_loop(D, T, NX, NY, PLATE_T)
    cells = cell_centres(D, T, NX, NY)
    voids, info = build_voids(cells, height, INS_SCALE, WEB_FACTOR, SLOT_FILLET)
    return [outer] + voids, width, height, info, cells


def expected_area(loops):
    return abs(loop_area(loops[0])) - sum(abs(loop_area(l)) for l in loops[1:])


def sample_loop(segs, n=24):
    pts = []
    for sg in segs:
        if sg[0] == 'L':
            pts.append(sg[1])
        else:
            c, p1, p2, dr = sg[1], sg[2], sg[3], sg[4]
            rho = _norm(_sub(p1, c))
            a1 = math.atan2(p1[1] - c[1], p1[0] - c[0])
            a2 = math.atan2(p2[1] - c[1], p2[0] - c[0])
            sw = ((a2 - a1) % (2.0 * math.pi)) if dr == 'CCW' else -((a1 - a2) % (2.0 * math.pi))
            for k in range(n + 1):
                a = a1 + sw * k / float(n)
                pts.append((c[0] + rho * math.cos(a), c[1] + rho * math.sin(a)))
    return pts


# ---- 1. self-check (works with and without Abaqus) -----------------------------------------------------------
def self_check():
    loops, width, height, info, cells = build_loops_hhc3()
    a_out = abs(loop_area(loops[0]))
    a_voids = sum(abs(loop_area(l)) for l in loops[1:])
    a_face = a_out - a_voids
    a_plates = 2.0 * PLATE_T * width
    n_full = len([c for c in cells if 0 < c[2] < NY - 1])
    n_half = len(cells) - n_full
    print('      HHC-3 geometry: D=%.4f T=%.4f NX=%d NY=%d plates %.2f mm' % (D, T, NX, NY, PLATE_T))
    rg, wv = slot_ranges(INS_SCALE, WEB_FACTOR)
    print('      insert scale %.5f ; web factor %.2f -> web (ring walls, spoke width) %.4f mm'
          % (INS_SCALE, WEB_FACTOR, wv))
    print('      slot widths (core gap ... outer gap): %s mm' % ' / '.join('%.4f' % (b - a) for (a, b) in rg))
    print('      patch %.4f x %.4f mm (lattice %.4f + 2 x %.2f plates)' % (width, height + 2 * PLATE_T, height, PLATE_T))
    print('      cells: %d full + %d plate-side half = %d' % (n_full, n_half, len(cells)))
    print('      slots: %d full + %d clipped = %d void loops (expected %d)'
          % (info['full_slots'], info['clipped_slots'], len(loops) - 1, 24 * n_full + 16 * n_half))
    print('      fillet: %d slots below R = %.3f mm (smallest R %.4f mm) ; %d slots dropped (MIN_SLOT_AREA = %g)'
          % (info['reduced'], SLOT_FILLET, info['min_r'], info['dropped'], MIN_SLOT_AREA))
    print('      face area %.4f mm^2 ; rho lattice (no plates) %.4f ; rho with plates %.4f'
          % (a_face, (a_face - a_plates) / (width * height), a_face / (width * (height + 2 * PLATE_T))))
    if info['dropped'] == 0 and len(loops) - 1 != 24 * n_full + 16 * n_half:
        raise Exception('unexpected number of slot loops')
    try:
        from shapely.geometry import Polygon
        from shapely.ops import unary_union
        out_p = Polygon(sample_loop(loops[0]))
        vs = [Polygon(sample_loop(l)) for l in loops[1:]]
        ov = sum(v.area for v in vs) - unary_union(vs).area
        inside = all(out_p.buffer(1e-9).contains(v) for v in vs)
        print('      shapely check: all slots inside the outline: %s ; slot overlap area %.2e mm^2' % (inside, ov))
        if not inside or ov > 1e-6:
            raise Exception('slots overlap each other or leave the outline')
    except ImportError:
        print('      (shapely not installed: containment/overlap check skipped)')
    return loops, width, height


# ---- 2. Abaqus part -----------------------------------------------------------------------------------------
def build_in_abaqus(loops, width, height):
    global MODEL_NAME
    base = MODEL_NAME
    k = 1
    while MODEL_NAME in mdb.models.keys() or os.path.exists(os.path.join(os.getcwd(), MODEL_NAME + '.cae')):
        k += 1
        MODEL_NAME = '%s_%d' % (base, k)
    if MODEL_NAME != base:
        print("      '%s' already exists; the new model is called '%s'" % (base, MODEL_NAME))
    m = mdb.Model(name=MODEL_NAME)
    sk = m.ConstrainedSketch(name=SKETCH_NAME, sheetSize=200.0)
    n_line = n_arc = 0
    for loop in loops:
        for sg in loop:
            if sg[0] == 'L':
                sk.Line(point1=sg[1], point2=sg[2])
                n_line += 1
            else:
                sk.ArcByCenterEnds(center=sg[1], point1=sg[2], point2=sg[3],
                                   direction=(COUNTERCLOCKWISE if sg[4] == 'CCW' else CLOCKWISE))
                n_arc += 1
    p = m.Part(name=PART_NAME, dimensionality=TWO_D_PLANAR, type=DEFORMABLE_BODY)
    p.BaseShell(sketch=sk)
    xs = [v.pointOn[0][0] for v in p.vertices]
    ys = [v.pointOn[0][1] for v in p.vertices]
    area = p.getArea(p.faces)
    print('      void loops            : %d' % (len(loops) - 1))
    print('      sketch lines / arcs   : %d / %d' % (n_line, n_arc))
    print('      faces in part         : %d' % len(p.faces))
    print('      bounding box x        : %.4f to %.4f  (target 0 to %.4f)' % (min(xs), max(xs), width))
    print('      bounding box y        : %.4f to %.4f  (target %.4f to %.4f)'
          % (min(ys), max(ys), -PLATE_T, height + PLATE_T))
    print('      Abaqus face area      : %.4f mm^2' % area)
    print('      script area           : %.4f mm^2' % expected_area(loops))
    if len(p.faces) != 1:
        raise Exception('the part has %d faces instead of 1: the sketch loops are not closed or intersect' % len(p.faces))
    if abs(area - expected_area(loops)) > 1.0e-3 * expected_area(loops):
        raise Exception('Abaqus area differs from the script area by more than 0.1 %')
    if MAKE_3D_COPY:
        try:
            p3 = m.Part(name=PART_NAME + '_3D', dimensionality=THREE_D, type=DEFORMABLE_BODY)
            p3.BaseSolidExtrude(sketch=sk, depth=DEPTH)
            print('      %s_3D: solid extruded %g mm, %d cell(s)' % (PART_NAME, DEPTH, len(p3.cells)))
        except Exception as e:
            print('      (3D copy was not created: %s)' % str(e))
    if SAVE_CAE:
        mdb.saveAs(pathName=os.path.join(os.getcwd(), MODEL_NAME + '.cae'))
        print('      saved %s.cae in %s' % (MODEL_NAME, os.getcwd()))


def preview(loops, width, height):
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        from matplotlib.path import Path
        from matplotlib.patches import PathPatch
    except ImportError:
        print('      (matplotlib not installed: no preview)')
        return
    verts, codes = [], []
    for k, l in enumerate(loops):
        pts = sample_loop(l)
        if k > 0 and loop_area(l) > 0:        # voids clockwise, outer counter-clockwise
            pts = pts[::-1]
        if k == 0 and loop_area(l) < 0:
            pts = pts[::-1]
        verts += pts + [pts[0]]
        codes += [Path.MOVETO] + [Path.LINETO] * (len(pts) - 1) + [Path.CLOSEPOLY]
    fig, ax = plt.subplots(figsize=(8, 8.5))
    ax.add_patch(PathPatch(Path(verts, codes), fc='#4f6d8f', ec='#14202e', lw=0.4))
    ax.set_xlim(-2, width + 2)
    ax.set_ylim(-PLATE_T - 2, height + PLATE_T + 2)
    ax.set_aspect('equal')
    ax.set_title('HHC-3 patch, one face (webs x%.1f, slot fillet R=%.2f)' % (WEB_FACTOR, SLOT_FILLET))
    fig.savefig('hhc3_geometry_preview.png', dpi=130)
    print('      wrote hhc3_geometry_preview.png')


LOOPS, W_TRANS, H_LAT = run('HHC-3 geometry self-check', self_check)
if IN_ABAQUS:
    run('HHC-3 part (lattice + plates + fused inserts, one face)', lambda: build_in_abaqus(LOOPS, W_TRANS, H_LAT))
elif PREVIEW_PNG:
    preview(LOOPS, W_TRANS, H_LAT)
