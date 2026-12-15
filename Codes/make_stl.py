# make_stl.py - extrude the locked 2D specimen geometries to 3D and write binary STL files (mm).
# The 2D loops come from the project's own scripts, so the STLs match the simulated geometry exactly.
# Usage: python3 make_stl.py CODES_DIR OUT_DIR DEPTH_MM
import math, os, sys, io, contextlib
import numpy as np
import trimesh
from shapely.geometry import Polygon
from shapely.validation import explain_validity

codes, out, depth = sys.argv[1], sys.argv[2], float(sys.argv[3])
ARC_STEP = math.radians(3.0)          # fillet arcs: one chord per 3 degrees (chord error < 0.0004 mm at R = 0.5)


def seg_points(segs):
    """Polyline of a loop of ('L', p1, p2) and ('A', centre, p1, p2, 'CCW'/'CW') segments."""
    pts = []
    for s in segs:
        if s[0] == 'L':
            pts.append(tuple(s[1]))
        else:
            c, p1, p2, dr = s[1], s[2], s[3], s[4]
            r = math.hypot(p1[0] - c[0], p1[1] - c[1])
            a1 = math.atan2(p1[1] - c[1], p1[0] - c[0])
            a2 = math.atan2(p2[1] - c[1], p2[0] - c[0])
            sw = ((a2 - a1) % (2 * math.pi)) if dr == 'CCW' else -((a1 - a2) % (2 * math.pi))
            n = max(2, int(math.ceil(abs(sw) / ARC_STEP)))
            pts += [(c[0] + r * math.cos(a1 + sw * k / n), c[1] + r * math.sin(a1 + sw * k / n)) for k in range(n)]
    clean = [pts[0]]
    for p in pts[1:]:
        if math.hypot(p[0] - clean[-1][0], p[1] - clean[-1][1]) > 1e-7:
            clean.append(p)
    if math.hypot(clean[0][0] - clean[-1][0], clean[0][1] - clean[-1][1]) < 1e-7:
        clean.pop()
    return clean


def rhc_loops():
    src = open(os.path.join(codes, 'build_planestrain_closed.py')).read().split('\n')
    a = next(i for i, l in enumerate(src) if l.startswith('def _sub'))
    b = next(i for i, l in enumerate(src) if l.startswith("if PLATEN_LINK not in"))
    ns = {'math': math}
    exec('\n'.join(src[a:b]), ns)
    loops, w, h = ns['build_loops'](9.393, 1.608, 0.5, 5, 7, 1.0, False)
    return loops, ns['expected_area'](loops)


def hhc_loops(n):
    path = os.path.join(codes, 'Geometry_codes', 'build_hhc%d_geometry.py' % n)
    ns = {'__name__': 'hhc', '__file__': path}
    cwd = os.getcwd(); os.chdir(out)            # its preview PNG, if any, lands in out/
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            exec(compile(open(path).read(), path, 'exec'), ns)
    except SystemExit:
        pass
    finally:
        os.chdir(cwd)
    return ns['LOOPS'], ns['expected_area'](ns['LOOPS'])


specs = [('RHC_baseline_T1p608', rhc_loops), ('HHC1', lambda: hhc_loops(1)),
         ('HHC2', lambda: hhc_loops(2)), ('HHC3', lambda: hhc_loops(3))]
for name, fn in specs:
    loops, a_exact = fn()
    outer = seg_points(loops[0])
    holes = [seg_points(l) for l in loops[1:]]
    poly = Polygon(outer, holes)
    if not poly.is_valid:
        raise SystemExit('%s: invalid polygon: %s' % (name, explain_validity(poly)))
    mesh = trimesh.creation.extrude_polygon(poly, height=depth, engine='earcut')
    fname = '%s_extruded_%gmm.stl' % (name, depth)
    mesh.export(os.path.join(out, fname))
    lo, hi = mesh.bounds
    print('%-22s %7d faces  watertight %-5s  volume %10.1f mm3 (area x depth %10.1f, %+.3f %%)  '
          'bounds x %.3f-%.3f y %.3f-%.3f z %.1f-%.1f  holes %d  %s'
          % (name, len(mesh.faces), mesh.is_watertight, mesh.volume, a_exact * depth,
             100 * (mesh.volume / (a_exact * depth) - 1), lo[0], hi[0], lo[1], hi[1], lo[2], hi[2],
             len(holes), fname))
