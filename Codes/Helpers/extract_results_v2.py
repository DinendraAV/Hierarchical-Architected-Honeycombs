# -*- coding: utf-8 -*-
"""
extract_results_v2.py - run-agnostic extraction of a plane-strain compression run from its .odb.
Abaqus Python 2.7 (Abaqus 2020). Works for Abaqus/Standard and Abaqus/Explicit, open or closed core,
with or without platen gaps, and for runs whose history output is missing (a killed Explicit job).

Run, from the folder holding the .odb:
    abaqus python extract_results_v2.py JOB.odb
    abaqus python extract_results_v2.py JOB.odb --plate 0          (open core: no closing plates)
Options (all optional):
    --plate T     closing-plate thickness in mm (default 1.0; 0 for an open core)
    --step NAME   step name (default Step-1)
    --hc NAME     specimen instance (default HC-1, else the instance with the most nodes)
    --axis N      load axis, 1 or 2 (default 2)
    --sta PATH    Explicit .sta file (default JOB.sta beside the .odb, if present)

Writes:
    JOB_results.csv   one row per output point (history, or field frames if the history is missing)
    JOB_lateral.csv   effective Poisson ratio per field frame
    JOB_sta.csv       Explicit only, when a .sta is found: kinetic and total energy per .sta line
Every CSV starts with '#' lines listing what was used (solver, data source, heights, width, gaps,
mass, how the lattice strain was obtained), so a plot can always be traced back.

Conventions:
    specimen strain  = platen compression / specimen height (lattice + both plates). Primary.
    lattice strain   = change in distance between the two plate-lattice interfaces / lattice height,
                       measured from the interface nodes in every field frame (exact). If no interface
                       nodes or no field U exist, it is the specimen compression / lattice height,
                       flagged 'rescaled' (assumes rigid plates).
    stress           = platen force / (width x depth).
    work             = integral of platen force over compression (equals internal energy in a
                       quasi-static run; the stand-in when ALLIE is missing).
    mass             = element areas x density x depth from the .odb (no Explicit mass-scaling mass).
"""
from __future__ import print_function, division
import sys
import os
import math
from odbAccess import openOdb

try:
    import numpy as np
except ImportError:
    np = None

BAD = 1.0e20
TOL = 1.0e-4
ENERGIES = ('ALLIE', 'ALLKE', 'ALLAE', 'ALLSD', 'ALLDC', 'ALLVD', 'ALLFD', 'ALLWK', 'ETOTAL')
RATIOS = ('ALLKE', 'ALLAE', 'ALLSD', 'ALLDC', 'ALLVD')
STRAIN_LEVELS = (0.05, 0.10, 0.20, 0.30)


# ------------------------------------------------------------------ small utilities
def args():
    a = sys.argv[1:]
    if not a or a[0].startswith('-'):
        raise SystemExit('usage: abaqus python extract_results_v2.py JOB.odb [--plate T] [--step S] '
                         '[--hc NAME] [--axis N] [--sta PATH]')
    opt = {'odb': a[0], 'plate': 1.0, 'step': 'Step-1', 'hc': 'HC-1', 'axis': 2, 'sta': None}
    i = 1
    while i < len(a):
        k = a[i].lstrip('-')
        if k not in opt or i + 1 >= len(a):
            raise SystemExit('unknown or incomplete option: %s' % a[i])
        v = a[i + 1]
        opt[k] = float(v) if k == 'plate' else (int(v) if k == 'axis' else v)
        i += 2
    return opt


def interp(xs, ys, x):
    """Linear interpolation of ys(xs) at x; NaN outside the range."""
    if not xs or x < xs[0] - 1e-12 or x > xs[-1] + 1e-12:
        return float('nan')
    lo, hi = 0, len(xs) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if xs[mid] <= x:
            lo = mid
        else:
            hi = mid
    d = xs[hi] - xs[lo]
    f = (x - xs[lo]) / d if d != 0.0 else 0.0
    return ys[lo] + f * (ys[hi] - ys[lo])


def ok(v):
    return v == v and abs(v) < BAD


def fmt(v):
    return 'nan' if v != v else '%.8g' % v


def first_node(nset):
    """The first node of an assembly-level node set (sets of reference points)."""
    n = nset.nodes
    if len(n) and hasattr(n[0], 'coordinates'):
        return n[0]
    return n[0][0]


def field_values(frame, var, region):
    """(labels, data) of a field output on a region, using bulk data when numpy is available."""
    fo = frame.fieldOutputs[var].getSubset(region=region)
    labels, data = [], []
    if np is not None:
        for b in fo.bulkDataBlocks:
            labels.append(np.asarray(b.nodeLabels))
            data.append(np.asarray(b.data, dtype=float))
        if labels:
            return np.concatenate(labels), np.concatenate(data)
        return np.zeros(0, int), np.zeros((0, 2))
    for v in fo.values:
        labels.append(v.nodeLabel)
        data.append(tuple(v.data))
    return labels, data


def mean_of(labels, data, wanted, comp):
    if np is not None:
        m = (np.isin if hasattr(np, 'isin') else np.in1d)(labels, wanted)
        return float(data[m, comp].mean()) if m.any() else float('nan')
    w = set(wanted)
    vals = [d[comp] for l, d in zip(labels, data) if l in w]
    return sum(vals) / len(vals) if vals else float('nan')


# ------------------------------------------------------------------ main
def main():
    o = args()
    odb_path = o['odb']
    job = os.path.splitext(os.path.basename(odb_path))[0]
    folder = os.path.dirname(os.path.abspath(odb_path))
    prefix = os.path.join(folder, job)
    ax = o['axis']
    k = ax - 1                       # load component index
    lat = 1 - k                      # transverse component index
    odb = openOdb(path=odb_path, readOnly=True)
    step = odb.steps[o['step']]
    try:
        code = str(odb.jobData.analysisCode)
    except Exception:
        code = 'unknown'
    explicit = 'EXPLICIT' in code.upper()
    solver = 'Abaqus/Explicit' if explicit else ('Abaqus/Standard' if 'STANDARD' in code.upper() else code)

    # --- specimen instance and its geometry
    insts = odb.rootAssembly.instances
    if o['hc'] in insts.keys():
        inst = insts[o['hc']]
    else:
        inst = max([insts[n] for n in insts.keys()], key=lambda i: len(i.nodes))
    xy = dict((n.label, (n.coordinates[0], n.coordinates[1])) for n in inst.nodes)
    cl = [c[k] for c in xy.values()]
    ct = [c[lat] for c in xy.values()]
    lo, hi = min(cl), max(cl)
    tmin, tmax = min(ct), max(ct)
    W = tmax - tmin
    H_spec = hi - lo
    plate = float(o['plate'])
    H_lat = H_spec - 2.0 * plate

    # --- depth, density and mass from the section assigned to the specimen
    depth, rho, mass_g, mass_note = 1.0, float('nan'), float('nan'), ''
    try:
        sec = odb.sections[inst.sectionAssignments[0].sectionName]
        if getattr(sec, 'thickness', None):
            depth = float(sec.thickness)
        rho = float(odb.materials[sec.material].density.table[0][0])
        area = 0.0
        for e in inst.elements:
            c = [xy[n] for n in e.connectivity[:4] if n in xy]
            if len(e.connectivity) in (6, 8):        # quadratic: corner nodes only
                c = [xy[n] for n in e.connectivity[:len(e.connectivity) // 2]]
            area += 0.5 * abs(sum(c[i][0] * c[(i + 1) % len(c)][1] - c[(i + 1) % len(c)][0] * c[i][1]
                                  for i in range(len(c))))
        mass_g = area * depth * rho * 1.0e6          # tonne -> g
        mass_note = 'element areas x density x depth'
    except Exception as ex:
        mass_note = 'not computed (%s)' % ex

    # --- platen reference points: RP_TOP / RP_BOT sets, else the two history nodes with U and RF
    sets = odb.rootAssembly.nodeSets
    rp = {}
    for name in ('RP_TOP', 'RP_BOT'):
        if name in sets.keys():
            n = first_node(sets[name])
            rp[name] = (n.label, n.coordinates[k], sets[name])
    hist_regions = {}
    for key in step.historyRegions.keys():
        reg = step.historyRegions[key]
        names = list(reg.historyOutputs.keys())
        if ('U%d' % ax) in names and ('RF%d' % ax) in names and key.startswith('Node'):
            try:
                hist_regions[int(key.split('.')[-1])] = reg
            except ValueError:
                pass

    # --- force and displacement: history first, field frames if the history is missing
    def hist_series(reg, name):
        d = reg.historyOutputs[name].data
        return [float(p[0]) for p in d], [float(p[1]) for p in d]

    source = None
    t, u_top, f_top, f_bot = [], [], [], []
    if len(hist_regions) >= 2:
        cands = []
        for lab, reg in hist_regions.items():
            tt, uu = hist_series(reg, 'U%d' % ax)
            cands.append((abs(uu[-1]), lab, reg))
        cands.sort(key=lambda c: -c[0])
        top_lab, top_reg = cands[0][1], cands[0][2]
        bot_reg = cands[1][2]
        tt, uu = hist_series(top_reg, 'U%d' % ax)
        if len(tt) >= 3:
            source = 'history'
            t, u_top = tt, uu
            f_top = hist_series(top_reg, 'RF%d' % ax)[1]
            tb, fb = hist_series(bot_reg, 'RF%d' % ax)
            f_bot = [interp(tb, fb, x) for x in t]
            if 'RP_TOP' not in rp:
                rp['RP_TOP'] = (top_lab, float('nan'), None)
    frames = [fr for fr in step.frames if 'U' in fr.fieldOutputs.keys()]
    if source is None:
        if 'RP_TOP' not in rp or 'RP_BOT' not in rp or rp['RP_TOP'][2] is None:
            raise SystemExit('history output is missing and the RP_TOP / RP_BOT node sets were not found')
        source = 'field frames'
        top_set, bot_set = rp['RP_TOP'][2], rp['RP_BOT'][2]
        a = [abs(field_values(frames[-1], 'U', s)[1][0][k]) for s in (top_set, bot_set)]
        if a[1] > a[0]:
            top_set, bot_set = bot_set, top_set
        for fr in frames:
            if 'RF' not in fr.fieldOutputs.keys():
                continue
            t.append(fr.frameValue)
            u_top.append(float(field_values(fr, 'U', top_set)[1][0][k]))
            f_top.append(float(field_values(fr, 'RF', top_set)[1][0][k]))
            f_bot.append(float(field_values(fr, 'RF', bot_set)[1][0][k]))

    # --- gaps between platens and specimen
    gap_top = gap_bot = 0.0
    if 'RP_TOP' in rp and rp['RP_TOP'][1] == rp['RP_TOP'][1]:
        y_top = rp['RP_TOP'][1]
        gap_top = max(0.0, (y_top - hi) if y_top > lo else (lo - y_top))
    if 'RP_BOT' in rp:
        y_bot = rp['RP_BOT'][1]
        gap_bot = max(0.0, (lo - y_bot) if y_bot < hi else (y_bot - hi))
    gap = gap_top + gap_bot

    # --- drop garbage points (e.g. the last history point of a diverged implicit increment)
    keep = [i for i in range(len(t)) if ok(u_top[i]) and ok(f_top[i]) and (f_bot[i] != f_bot[i] or ok(f_bot[i]))]
    dropped = len(t) - len(keep)
    t = [t[i] for i in keep]
    u_top = [u_top[i] for i in keep]
    f_top = [f_top[i] for i in keep]
    f_bot = [f_bot[i] for i in keep]
    sgn = -1.0 if (u_top and u_top[-1] < 0.0) else 1.0      # compression positive

    # --- lattice strain from the plate-lattice interface nodes in every field frame
    lat_method = 'equal to specimen strain (no plates)' if plate == 0.0 else 'rescaled (rigid plates assumed)'
    lat_t, lat_d = [], []
    if plate > 0.0 and frames:
        i_bot = [l for l, c in xy.items() if abs(c[k] - (lo + plate)) < TOL]
        i_top = [l for l, c in xy.items() if abs(c[k] - (hi - plate)) < TOL]
        if i_bot and i_top:
            if np is not None:
                i_bot, i_top = np.array(i_bot), np.array(i_top)
            for fr in frames:
                labs, dat = field_values(fr, 'U', inst)
                d = (mean_of(labs, dat, i_top, k) - mean_of(labs, dat, i_bot, k)) * sgn
                lat_t.append(fr.frameValue)
                lat_d.append(-d if d < 0 else d)
            lat_method = 'measured at the plate-lattice interfaces (%d + %d nodes, %d frames)' % (
                len(i_bot), len(i_top), len(lat_t))

    # --- energies (whole model), interpolated to the output times
    en = {}
    for key in step.historyRegions.keys():
        if key.startswith('Assembly'):
            reg = step.historyRegions[key]
            for name in ENERGIES:
                if name in reg.historyOutputs.keys():
                    xs, ys = hist_series(reg, name)
                    good = [(x, y) for x, y in zip(xs, ys) if ok(y)]
                    if len(good) >= 3:
                        en[name] = ([g[0] for g in good], [g[1] for g in good])
            break
    names = [n for n in ENERGIES if n in en]

    # --- table
    rows, cum, e_at = [], 0.0, {}
    for i in range(len(t)):
        comp = max(0.0, sgn * u_top[i] - gap)
        eps = comp / H_spec
        ft = abs(f_top[i])
        if i:
            prev = cum
            cum += 0.5 * (ft + rows[-1]['force_N']) * (comp - rows[-1]['compression_mm'])
            e0 = rows[-1]['strain_specimen']
            for lv in STRAIN_LEVELS:
                if lv not in e_at and eps >= lv > e0:
                    e_at[lv] = prev + (lv - e0) / (eps - e0) * (cum - prev)
        if lat_t:
            dl = interp(lat_t, lat_d, t[i])
            eps_l = dl / H_lat if dl == dl else float('nan')
        else:
            eps_l = comp / H_lat
        r = {'time_s': t[i], 'U_top_mm': u_top[i], 'compression_mm': comp, 'strain_specimen': eps,
             'strain_lattice': eps_l, 'plate_shortening_mm': (comp - eps_l * H_lat) if eps_l == eps_l else float('nan'),
             'RF_top_N': f_top[i], 'RF_bot_N': f_bot[i], 'force_N': ft,
             'stress_MPa': ft / (W * depth), 'work_mJ': cum,
             'work_per_volume_MJ_m3': cum / (W * H_spec * depth),
             'work_per_mass_J_g': cum / mass_g / 1000.0 if mass_g == mass_g else float('nan')}
        for n in names:
            r[n + '_mJ'] = interp(en[n][0], en[n][1], t[i])
        ie = r.get('ALLIE_mJ', float('nan'))
        for n in RATIOS:
            if n in en:
                r[n + '_over_IE'] = r[n + '_mJ'] / ie if ie == ie and ie > 0 else float('nan')
        rows.append(r)
    cols = (['time_s', 'U_top_mm', 'compression_mm', 'strain_specimen', 'strain_lattice', 'plate_shortening_mm',
             'RF_top_N', 'RF_bot_N', 'force_N', 'stress_MPa', 'work_mJ', 'work_per_volume_MJ_m3', 'work_per_mass_J_g']
            + [n + '_mJ' for n in names] + [n + '_over_IE' for n in RATIOS if n in en])

    head = [('job', job), ('solver', solver), ('data_source', source),
            ('specimen_height_mm', '%.6g' % H_spec), ('lattice_height_mm', '%.6g' % H_lat),
            ('plate_mm', '%.6g' % plate), ('width_mm', '%.6g' % W), ('depth_mm', '%.6g' % depth),
            ('gap_top_mm', '%.6g' % gap_top), ('gap_bot_mm', '%.6g' % gap_bot),
            ('mass_g', fmt(mass_g)), ('mass_method', mass_note), ('density_t_mm3', fmt(rho)),
            ('lattice_strain', lat_method), ('dropped_points', str(dropped)),
            ('energies', ' '.join(names) if names else 'none (history missing)')]

    def write(path, columns, data, extra=()):
        f = open(path, 'w')
        for kk, vv in list(head) + list(extra):
            f.write('# %s: %s\n' % (kk, vv))
        f.write(','.join(columns) + '\n')
        for r in data:
            f.write(','.join(fmt(r.get(c, float('nan'))) for c in columns) + '\n')
        f.close()

    write(prefix + '_results.csv', cols, rows)

    # --- lateral strain (effective Poisson ratio) from the specimen edge nodes, per frame
    left = [l for l, c in xy.items() if abs(c[lat] - tmin) < TOL]
    right = [l for l, c in xy.items() if abs(c[lat] - tmax) < TOL]
    lrows = []
    if left and right:
        if np is not None:
            left, right = np.array(left), np.array(right)
        rt = [r['time_s'] for r in rows]
        rc = [r['compression_mm'] for r in rows]
        for fr in frames:
            labs, dat = field_values(fr, 'U', inst)
            ex = (mean_of(labs, dat, right, lat) - mean_of(labs, dat, left, lat)) / W
            ey = interp(rt, rc, fr.frameValue) / H_spec
            lrows.append({'time_s': fr.frameValue, 'strain_specimen': ey, 'strain_transverse': ex,
                          'poisson_ratio_eff': ex / ey if ey == ey and ey > 1.0e-4 else float('nan')})
    write(prefix + '_lateral.csv', ['time_s', 'strain_specimen', 'strain_transverse', 'poisson_ratio_eff'], lrows)

    # --- Explicit .sta: kinetic and total energy at every status line
    sta_path = o['sta'] or (prefix + '.sta')
    srows = []
    if explicit and os.path.exists(sta_path):
        rt = [r['time_s'] for r in rows]
        rc = [r['compression_mm'] for r in rows]
        rw = [r['work_mJ'] for r in rows]
        for ln in open(sta_path):
            p = ln.split()
            if len(p) == 9 and p[0].isdigit() and 'E' in p[1].upper():
                try:
                    ts, ke, et, dt = float(p[1]), float(p[6]), float(p[7]), float(p[4])
                except ValueError:
                    continue
                c = interp(rt, rc, ts)
                w = interp(rt, rw, ts)
                srows.append({'time_s': ts, 'stable_increment_s': dt, 'compression_mm': c,
                              'strain_specimen': c / H_spec if c == c else float('nan'),
                              'ALLKE_mJ': ke, 'ETOTAL_mJ': et, 'work_mJ': w,
                              'KE_over_work': ke / w if w == w and w > 0 else float('nan')})
        write(prefix + '_sta.csv', ['time_s', 'stable_increment_s', 'compression_mm', 'strain_specimen',
                                    'ALLKE_mJ', 'ETOTAL_mJ', 'work_mJ', 'KE_over_work'], srows,
              extra=[('sta_file', os.path.basename(sta_path))])

    # --- summary
    print('')
    print('==================== SUMMARY: %s ====================' % job)
    print('solver / data source  : %s / %s (%d points, %d dropped)' % (solver, source, len(rows), dropped))
    print('specimen / lattice H  : %.4f / %.4f mm (plates %.3f mm); width %.4f mm; depth %.3g mm'
          % (H_spec, H_lat, plate, W, depth))
    print('gaps top / bottom     : %.4f / %.4f mm' % (gap_top, gap_bot))
    print('mass                  : %s g (%s)' % (fmt(mass_g), mass_note))
    print('lattice strain        : %s' % lat_method)
    if rows:
        last = rows[-1]
        print('end strain            : %.2f %% specimen, %s %% lattice'
              % (100 * last['strain_specimen'], fmt(100 * last['strain_lattice'])))
        fmax = max(r['force_N'] for r in rows)
        print('peak force            : %.4g N per %.3g mm depth (%.4f MPa)' % (fmax, depth, fmax / (W * depth)))
        bal = [abs(abs(r['RF_top_N']) - abs(r['RF_bot_N'])) for r in rows if r['RF_bot_N'] == r['RF_bot_N']]
        if bal:
            print('platen force balance  : max ||RF_top| - |RF_bot|| = %.3g N' % max(bal))
    for n in RATIOS:
        vals = [r[n + '_over_IE'] for r in rows if (n + '_over_IE') in r and r[n + '_over_IE'] == r[n + '_over_IE']
                and r['strain_specimen'] > 0.005]
        if vals:
            print('max %-6s / ALLIE after 0.5 %% strain: %.4g' % (n, max(vals)))
    if srows:
        v = [r['KE_over_work'] for r in srows if r['KE_over_work'] == r['KE_over_work'] and r['strain_specimen'] > 0.005]
        if v:
            print('max ALLKE / work (.sta) after 0.5 %% strain: %.4g' % max(v))
    for lv in STRAIN_LEVELS:
        if lv in e_at:
            print('work to %4.0f %% specimen strain: %.3f mJ (%s J/g)'
                  % (100 * lv, e_at[lv], fmt(e_at[lv] / mass_g / 1000.0) if mass_g == mass_g else 'nan'))
    print('wrote %s_results.csv, %s_lateral.csv%s'
          % (job, job, (', %s_sta.csv' % job) if srows else ''))
    odb.close()


main()
