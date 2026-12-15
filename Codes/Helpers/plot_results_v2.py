# -*- coding: utf-8 -*-
"""
plot_results_v2.py - plot the CSV files written by extract_results_v2.py, for one run or several overlaid.
Ordinary Python 3 with matplotlib (not Abaqus Python).

Run, from the folder holding the CSVs:
    python plot_results_v2.py JOB
    python plot_results_v2.py JOB_A JOB_B [JOB_C ...] [--strain lattice] [--out NAME]
JOB is the job name (the CSVs are JOB_results.csv, JOB_lateral.csv, JOB_sta.csv).

Options:
    --strain specimen | lattice   strain used on the strain axes (default specimen)
    --out NAME                    file-name prefix (default: the job name, or compare_JOB_A_vs_JOB_B)

Writes NAME_force_displacement.png, NAME_stress_strain.png, NAME_energies.png,
NAME_energy_ratios.png and, where a lateral CSV has values, NAME_lateral.png.
Each curve is labelled with its job name and data source; runs whose history output was missing
(field frames) use external work in place of internal energy, and say so in the legend.
"""
import csv
import math
import os
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

RATIO_STYLE = {'ALLKE': ('ALLKE / ALLIE', '-'), 'ALLAE': ('ALLAE / ALLIE', '--'),
               'ALLSD': ('ALLSD / ALLIE', ':'), 'ALLDC': ('ALLDC / ALLIE', '-.'),
               'ALLVD': ('ALLVD / ALLIE', (0, (1, 1)))}
MARKERS = ('o', 's', '^', 'D', 'v', 'P')


def load(path):
    """(metadata dict, columns dict of float lists) or (None, None) if the file is missing."""
    if not os.path.exists(path):
        return None, None
    meta, lines = {}, []
    with open(path) as f:
        for ln in f:
            if ln.startswith('#'):
                k, _, v = ln[1:].partition(':')
                meta[k.strip()] = v.strip()
            else:
                lines.append(ln)
    rd = csv.DictReader(lines)
    cols = dict((k, []) for k in rd.fieldnames)
    for row in rd:
        for k in rd.fieldnames:
            try:
                cols[k].append(float(row[k]))
            except (TypeError, ValueError):
                cols[k].append(float('nan'))
    return meta, cols


def finite(xs, ys):
    pts = [(x, y) for x, y in zip(xs, ys) if x == x and y == y and not math.isinf(x) and not math.isinf(y)]
    return [p[0] for p in pts], [p[1] for p in pts]


def main():
    a = sys.argv[1:]
    jobs, strain, out = [], 'specimen', None
    i = 0
    while i < len(a):
        if a[i] == '--strain':
            strain = a[i + 1]; i += 2
        elif a[i] == '--out':
            out = a[i + 1]; i += 2
        else:
            jobs.append(a[i][:-12] if a[i].endswith('_results.csv') else a[i]); i += 1
    if not jobs or strain not in ('specimen', 'lattice'):
        raise SystemExit('usage: python plot_results_v2.py JOB [JOB ...] [--strain specimen|lattice] [--out NAME]')
    out = out or (jobs[0] if len(jobs) == 1 else 'compare_' + '_vs_'.join(os.path.basename(j) for j in jobs))
    scol = 'strain_' + strain
    colors = plt.rcParams['axes.prop_cycle'].by_key()['color']

    runs = []
    for n, j in enumerate(jobs):
        meta, res = load(j + '_results.csv')
        if res is None:
            raise SystemExit('missing %s_results.csv (run extract_results_v2.py first)' % j)
        runs.append({'job': os.path.basename(j), 'meta': meta, 'res': res,
                     'lat': load(j + '_lateral.csv')[1], 'sta': load(j + '_sta.csv')[1],
                     'c': colors[n % len(colors)], 'm': MARKERS[n % len(MARKERS)]})
        print('%s: %s, %s, %d points; lattice strain %s' % (
            runs[-1]['job'], meta.get('solver'), meta.get('data_source'), len(res['time_s']), meta.get('lattice_strain')))

    def label(r):
        return '%s (%s)' % (r['job'], r['meta'].get('data_source', '?'))

    # 1. force against compression, specimen strain on the top axis when all runs share a height
    fig, ax = plt.subplots(figsize=(6, 4.4))
    for r in runs:
        x, y = finite(r['res']['compression_mm'], r['res']['force_N'])
        ax.plot(x, y, color=r['c'], marker=r['m'], ms=2.5, lw=1.4, label=label(r))
    ax.set_xlabel('Platen compression (mm)')
    ax.set_ylabel('Platen force (N per %s mm depth)' % runs[0]['meta'].get('depth_mm', '1'))
    hs = set(r['meta'].get('specimen_height_mm') for r in runs)
    if len(hs) == 1:
        h = float(hs.pop())
        top = ax.secondary_xaxis('top', functions=(lambda d: 100.0 * d / h, lambda e: e * h / 100.0))
        top.set_xlabel('Specimen strain (%)')
    ax.set_xlim(left=0); ax.set_ylim(bottom=0)
    ax.grid(alpha=0.3); ax.legend(frameon=False)
    fig.tight_layout(); fig.savefig(out + '_force_displacement.png', dpi=200); plt.close(fig)

    # 2. stress against strain
    fig, ax = plt.subplots(figsize=(6, 4.4))
    for r in runs:
        x, y = finite([100.0 * e for e in r['res'][scol]], r['res']['stress_MPa'])
        ax.plot(x, y, color=r['c'], marker=r['m'], ms=2.5, lw=1.4, label=label(r))
    ax.set_xlabel('%s strain (%%)' % strain.capitalize()); ax.set_ylabel('Nominal stress (MPa)')
    ax.set_xlim(left=0); ax.set_ylim(bottom=0)
    ax.grid(alpha=0.3); ax.legend(frameon=False)
    fig.tight_layout(); fig.savefig(out + '_stress_strain.png', dpi=200); plt.close(fig)

    # 3. energies: internal energy (or external work where it is missing) and kinetic energy, log scale
    fig, ax = plt.subplots(figsize=(6, 4.4))
    for r in runs:
        res = r['res']
        e = [100.0 * v for v in res[scol]]
        if 'ALLIE_mJ' in res:
            ax.plot(*finite(e, res['ALLIE_mJ']), color=r['c'], lw=1.6, label=r['job'] + ': ALLIE')
            if 'ALLKE_mJ' in res:
                ax.plot(*finite(e, res['ALLKE_mJ']), color=r['c'], lw=1.0, ls='--', label=r['job'] + ': ALLKE')
        else:
            ax.plot(*finite(e, res['work_mJ']), color=r['c'], lw=1.6,
                    label=r['job'] + ': external work (ALLIE missing)')
            if r['sta']:
                s = r['sta']
                # .sta strain is specimen strain; convert to lattice by the run's own ratio when asked
                f = 1.0
                if strain == 'lattice':
                    f = float(r['meta']['specimen_height_mm']) / float(r['meta']['lattice_height_mm'])
                ax.plot(*finite([100.0 * f * v for v in s['strain_specimen']], s['ALLKE_mJ']),
                        color=r['c'], lw=0.8, ls='--', label=r['job'] + ': ALLKE (.sta)')
    ax.set_yscale('log')
    ax.set_xlabel('%s strain (%%)' % strain.capitalize()); ax.set_ylabel('Energy (mJ)')
    ax.set_xlim(left=0); ax.grid(alpha=0.3, which='both'); ax.legend(frameon=False, fontsize=8)
    fig.tight_layout(); fig.savefig(out + '_energies.png', dpi=200); plt.close(fig)

    # 4. energy ratios against the 5 % gate, log scale, from 0.5 % strain on
    fig, ax = plt.subplots(figsize=(6, 4.4))
    for r in runs:
        res = r['res']
        e = [100.0 * v for v in res[scol]]
        for n, (lab, ls) in RATIO_STYLE.items():
            col = n + '_over_IE'
            if col in res:
                x, y = finite(e, res[col])
                pts = [(a, b) for a, b in zip(x, y) if a > 0.5 and b > 0]
                if pts:
                    ax.plot([p[0] for p in pts], [p[1] for p in pts], color=r['c'], ls=ls, lw=1.2,
                            label='%s: %s' % (r['job'], lab))
        if 'ALLIE_mJ' not in res and r['sta']:
            s = r['sta']
            f = 1.0
            if strain == 'lattice':
                f = float(r['meta']['specimen_height_mm']) / float(r['meta']['lattice_height_mm'])
            pts = [(100.0 * f * a, b) for a, b in zip(s['strain_specimen'], s['KE_over_work'])
                   if a == a and b == b and 100.0 * a > 0.5 and b > 0]
            if pts:
                ax.plot([p[0] for p in pts], [p[1] for p in pts], color=r['c'], lw=1.0,
                        label='%s: ALLKE / external work (.sta)' % r['job'])
    ax.axhline(0.05, color='k', ls='--', lw=0.8)
    ax.text(0.01, 0.05, ' 5 % limit', transform=ax.get_yaxis_transform(), va='bottom', fontsize=8)
    ax.set_yscale('log')
    ax.set_xlabel('%s strain (%%)' % strain.capitalize()); ax.set_ylabel('Energy ratio')
    ax.set_xlim(left=0); ax.grid(alpha=0.3, which='both'); ax.legend(frameon=False, fontsize=8)
    fig.tight_layout(); fig.savefig(out + '_energy_ratios.png', dpi=200); plt.close(fig)

    # 5. effective Poisson ratio
    lat = [r for r in runs if r['lat'] and any(v == v for v in r['lat'].get('poisson_ratio_eff', []))]
    if lat:
        fig, ax = plt.subplots(figsize=(6, 4.4))
        for r in lat:
            x, y = finite([100.0 * v for v in r['lat']['strain_specimen']], r['lat']['poisson_ratio_eff'])
            ax.plot(x, y, color=r['c'], marker=r['m'], ms=2.5, lw=1.4, label=r['job'])
        ax.set_xlabel('Specimen strain (%)'); ax.set_ylabel('Effective Poisson ratio')
        ax.set_xlim(left=0); ax.grid(alpha=0.3); ax.legend(frameon=False)
        fig.tight_layout(); fig.savefig(out + '_lateral.png', dpi=200); plt.close(fig)
    print('plots written with prefix', out)


main()
