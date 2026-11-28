#!/usr/bin/env python
"""replay.py -- re-run the computer-assisted parts of the proof in a work folder and compare with the shipped outputs.

    python tools/replay.py lowcells    certificate 1: the 18 low cells, part 1 (cells (0,0), (1/2,+-1/2), (1,0)) with exact
                                       rational thresholds, its two controls that must NOT certify, the Rayleigh-Ritz
                                       lower counts and Lemma S                         (about 6 minutes, under 1 GB)
    python tools/replay.py blind       certificate 2: the blind second implementation (Riccati index certificate plus
                                       Lehmann-Maehly enclosures)                            (about 5 minutes, under 1 GB)
    python tools/replay.py tail        the tail: all 81 cells with j <= 4 and the closed-form constants for j >= 4
                                       (9 to 13 minutes, about 4 GB)
    python tools/replay.py all         the three in turn
Options: --work DIR (default ./work; the target subfolder must not exist).
         --pickles  use the shipped pickle files (*.pkl) as they are. Default: every *.pkl is deleted from the work
                    copy and the ones the programs read are rebuilt there from their plain-text JSON form
                    (code/*/json/, see tools/pkljson.py); no shipped pickle is loaded.
         --with-s2s2-control   (target blind) also re-run the S^2 x S^2 control of the blind seat. It reads symbolic
                    data that has no JSON form, so this option loads one shipped pickle
                    (cells/tri2_j0_qNone_m0.pkl). Default: the control is not re-run; its shipped result file
                    results/blind/s2s2_control.json is used when BL.json is assembled, and the replay says so.
                    The control touches no claim about the Page metric.

What it does. The programs in code/ are copied, unchanged, into WORK in the folder layout the lab used (the programs
write their outputs next to themselves or into ../results). Each step runs `python <script> <args>` there; console
output goes to WORK/_out/. The produced result files are then compared with the shipped ones:
  - every verdict, count, exact threshold, cover size (number of leaves) and jump inertia must be EQUAL;
  - numbers that come out of floating-point linear algebra (jump eigenvalues shown for information, float minima,
    Ritz values, the last digits of an outward-rounded enclosure) must agree to a stated tolerance, because they can
    depend on the linear-algebra library and the thread count. No such number enters a proof step: the proof steps are
    the ball-arithmetic verdicts.
Last line: `[replay] <target>: PASS` (or the list of failures). Exit code 0 on success.
Needs Python 3.11 with python-flint, sympy, numpy, scipy and mpmath (versions used: code/README.md).
"""
import json
import os
import shutil
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FAIL = []


def note(ok, what):
    print('  %s  %s' % ('ok  ' if ok else 'FAIL', what), flush=True)
    if not ok:
        FAIL.append(what)


def close(a, b, tol):
    return abs(float(a) - float(b)) <= tol * max(1.0, abs(float(a)), abs(float(b)))


def run(cwd, args, logname, outdir):
    t = time.time()
    with open(os.path.join(outdir, logname), 'w', encoding='utf-8') as fh:
        rc = subprocess.call([sys.executable, '-u'] + args, cwd=cwd, stdout=fh, stderr=subprocess.STDOUT)
    print('  ran %-58s rc=%d  %.0fs' % (' '.join(args)[:58], rc, time.time() - t), flush=True)
    return rc


USE_PICKLES = [False]
S2S2 = [False]
# kept only with --with-s2s2-control: exact symbolic data (sympy matrices) of the S^2 x S^2 control of the blind seat,
# which has no plain-text form here. It is read by the control only, never by a Page certificate.
KEEP_PICKLES = set()


def copy_tree(src, dst):
    shutil.copytree(os.path.join(ROOT, src), dst)
    if USE_PICKLES[0]:
        return
    # no shipped pickle is loaded: delete them all from the work copy, rebuild from JSON the ones that have a JSON form
    sys.path.insert(0, os.path.join(ROOT, 'tools'))
    import pkljson
    n = 0
    for d, _, fs in os.walk(dst):
        for f in fs:
            if f.endswith('.pkl') and f not in KEEP_PICKLES:
                os.remove(os.path.join(d, f))
    for d, _, fs in os.walk(dst):
        if os.path.basename(d) == 'json':
            for f in fs:
                if f.endswith('.json'):
                    pkljson.build(os.path.join(d, f), os.path.join(os.path.dirname(d), f[:-5] + '.pkl'))
                    n += 1
    if n:
        kept = sorted(f for d, _, fs in os.walk(dst) for f in fs if f in KEEP_PICKLES)
        print('  rebuilt %d data file(s) from JSON; shipped pickles kept: %s' % (n, ', '.join(kept) if kept else 'none'), flush=True)


def jload(p):
    with open(p, encoding='utf-8') as fh:
        return json.load(fh)


# ---------------------------------------------------------------------------------------------------- lowcells
LOW = [  # (stored certificate, exact threshold, must certify?, certified count)
    ('S_0.5_0.5_0.3.pkl', '3/10', True, 0),
    ('S_0.5_-0.5_0.3.pkl', '3/10', True, 0),
    ('S_1_0_0.1.pkl', '1/10', True, 0),
    ('S_0_0_-1.65.pkl', '-33/20', True, 0),
    ('S_0_0_-0.35.pkl', '-7/20', True, 1),
    ('S_0_0_0.pkl', '0/1', True, 2),
    ('S_0.5_0.5_0.3.pkl', '1/2', False, None),   # control: threshold above the true lowest eigenvalue 0.4577
    ('S_1_0_0.1.pkl', '1/4', False, None),       # control: threshold above the true lowest eigenvalue 0.2009
]


def lowcells(work, out):
    w = os.path.join(work, 'v11_proof', 'seat')
    copy_tree('code/lowcells', w)
    exp = os.path.join(ROOT, 'certificates', 'lowcells')
    for pkl, thr, must, cnt in LOW:
        rc = run(w, ['cert_exact.py', pkl, thr], 'cert_%s_%s.log' % (pkl[:-4], thr.replace('/', '_')), out)
        tag = '_exact_%s_%s_cert.json' % tuple(thr.split('/'))
        name = pkl.replace('.pkl', tag)
        p, e = jload(os.path.join(w, name)), jload(os.path.join(exp, name))
        note(rc == 0 and p['ok'] is must, '%s at %s: certified = %s (expected %s)' % (pkl, thr, p['ok'], must))
        if must:
            note(p['count_le'] == cnt == e['count_le'], '%s at %s: at most %s eigenvalues <= threshold' % (pkl, thr, p['count_le']))
        for k in ('j', 'q', 'mu0_exact', 'mu0_ball', 'ok', 'count_le'):
            if p[k] != e[k]:
                note(False, '%s: field %s differs from the shipped file' % (name, k))
        same = [(a['end'], a['lo'], a['hi'], a['ok'], a['leaves']) for a in p['pieces']] == \
               [(a['end'], a['lo'], a['hi'], a['ok'], a['leaves']) for a in e['pieces']]
        note(same, '%s: cover (pieces, leaves, verdicts) equals the shipped one' % name)
        jp = [(a['c'], a['k'], a['ok']) for a in p['jumps']] == [(a['c'], a['k'], a['ok']) for a in e['jumps']]
        je = all(close(x, y, 1e-6) for a, b in zip(p['jumps'], e['jumps']) for x, y in zip(a['eig'], b['eig']))
        note(jp and je, '%s: jump inertias equal; float jump eigenvalues agree to 1e-6' % name)
    rc = run(w, ['rr_exact.py'], 'rr_exact.log', out)
    p, e = jload(os.path.join(w, 'rr_exact.json')), jload(os.path.join(exp, 'rr_exact.json'))
    got = [(k, t['b'], t['certified_at_least'], t['ok']) for k in ('nvec1', 'nvec2') for t in p[k]['tests']]
    want = [(k, t['b'], t['certified_at_least'], t['ok']) for k in ('nvec1', 'nvec2') for t in e[k]['tests']]
    note(rc == 0 and got == want, 'Rayleigh-Ritz: %s' % got)
    note(got == [('nvec1', '-13/8', 1, True), ('nvec1', '-163/100', None, False), ('nvec2', '-11/100', 2, True),
                 ('nvec2', '-1/10', 2, True)], 'Rayleigh-Ritz: at least 1 below -13/8, at least 2 below -11/100; the -163/100 control does not certify')
    rc = run(w, ['rq_x.py'], 'rq_x.log', out)
    drop = lambda s: [l.rstrip() for l in s.splitlines() if l.strip() and not l.startswith('memcap:')]
    got = drop(open(os.path.join(out, 'rq_x.log'), encoding='utf-8').read())
    want = drop(open(os.path.join(exp, 'rq_x.log'), encoding='utf-8').read())
    note(rc == 0 and got == want, 'Lemma S (rq_x.py): output equals the shipped log line for line')
    note(any(l.startswith('certified RQ(x) < 2 : True') for l in got), 'Lemma S: RQ(x) < 2 certified')


# ------------------------------------------------------------------------------------------------------- blind
BL = [
    ['c00_tracefree', 'cells/prep_u1_j0_q0_m0_Page.pkl', '18', '2.0', '3.0', '-1.65', '-1.64'],
    ['c00_scalar', 'cells/prep_u1_j0_q0_m0_s_Page.pkl', '18', '2.5', '4.0'],
    ['c_half_plus', 'cells/prep_u1_j1_2_q1_2_m1_2_Page.pkl', '18', '0.9', '1.05', '0.4', '0.43'],
    ['c_half_minus', 'cells/prep_u1_j1_2_qm1_2_m1_2_Page.pkl', '18', '0.9', '1.05', '0.4', '0.43'],
    ['c_10', 'cells/prep_u1_j1_q0_m1_Page.pkl', '18', '1.0', '1.6', '0.15', '0.18'],
]


def overlap(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def blind(work, out):
    w = os.path.join(work, 'v10_blindcert', 'seat')
    copy_tree('code/blind', w)
    os.makedirs(os.path.join(work, 'v10_blindcert', 'results'))
    exp = os.path.join(ROOT, 'results', 'blind')
    for a in BL:
        rc = run(w, ['cert_cell.py'] + a, 'cert_cell_%s.log' % a[0], out)
        f = 'cell_%s.json' % a[0]
        p, e = jload(os.path.join(work, 'v10_blindcert', 'results', f)), jload(os.path.join(exp, f))
        rp, re_ = p['riccati'], e['riccati']
        note(rc == 0 and rp['verified'] is True and rp['r'] == re_['r'] and rp['fails'] == [] and rp['panels'] == re_['panels'],
             '%s: Riccati index certificate verified, %s (r = %d, %d panels)' % (a[0], p['index_bound'], rp['r'], rp['panels']))
        if 'riccati_crosscheck' in e:
            cp, ce = p['riccati_crosscheck'], e['riccati_crosscheck']
            note(cp['verified'] is True and cp['r'] == ce['r'] == 0, '%s: cross-check certificate with r = 0 verified' % a[0])
        for NN in e['lehmann']:
            for i, (x, y) in enumerate(zip(p['lehmann'][NN].get('enclosures', []), e['lehmann'][NN].get('enclosures', []))):
                note(overlap(x[:2], y[:2]) and close(x[0], y[0], 1e-12) and close(x[1], y[1], 1e-12),
                     '%s N=%s eigenvalue %d: enclosure [%r, %r] agrees with the shipped one to 1e-12' % (a[0], NN, i + 1, x[0], x[1]))
    if S2S2[0]:
        rc = run(w, ['s2s2_run.py', 'cert', '1.0', '1.5'], 's2s2_run.log', out)
    else:
        rc = 0
        shutil.copy(os.path.join(exp, 's2s2_control.json'), os.path.join(work, 'v10_blindcert', 'results', 's2s2_control.json'))
        print('  S^2 x S^2 control not re-run (opt in with --with-s2s2-control); its shipped result file is used for the assembly', flush=True)
    p = jload(os.path.join(work, 'v10_blindcert', 'results', 's2s2_control.json'))
    note(rc == 0 and p['exact_eigenfunction'] in (True, 'True') and p['riccati']['verified'] in (True, 'True') and
         p['enclosure'] == [-2.0, -2.0], 'S^2 x S^2 control%s: exactly one negative eigenvalue, enclosed at -2' % ('' if S2S2[0] else ' (shipped file, not re-run)'))
    rc = run(w, ['make_json.py'], 'make_json.log', out)
    p, e = jload(os.path.join(work, 'v10_blindcert', 'results', 'BL.json')), jload(os.path.join(exp, 'BL.json'))
    note(rc == 0 and p['c00_tracefree_count'] == e['c00_tracefree_count'] == 2, 'cell (0,0): exactly 2 negative trace-free eigenvalues')
    for i, nm in enumerate(('TT mode', 'gauge mode')):
        x, y = p['c00_enclosures'][i], e['c00_enclosures'][i]
        note(overlap(x, y) and close(x[0], y[0], 1e-12) and close(x[1], y[1], 1e-12),
             '%s enclosure [%r, %r] (shipped [%r, %r])' % (nm, x[0], x[1], y[0], y[1]))
    x = p['c00_enclosures'][0]
    note(-33 / 20 < x[0] and x[1] < -13 / 8, 'TT mode enclosure lies inside (-33/20, -13/8), the window of certificate 1')
    for k in ('c_half_plus', 'c_half_minus', 'c_10'):
        note(p[k]['count'] == e[k]['count'] == 0 and close(p[k]['lower_bound'], e[k]['lower_bound'], 1e-12) and p[k]['lower_bound'] > 0,
             '%s: no eigenvalue <= 0, lowest >= %r' % (k, p[k]['lower_bound']))
    note(p['s2s2_count'] == 1, 'S^2 x S^2 count 1')


# -------------------------------------------------------------------------------------------------------- tail
def tail(work, out):
    w = os.path.join(work, 'v8_tail', 'seat')
    copy_tree('code/tail', w)
    os.makedirs(os.path.join(work, 'v8_tail', 'results'))
    copy_tree('results/allsectors', os.path.join(work, 'v5_allsectors', 'results'))
    rc = run(w, ['cert.py'], 'cert.log', out)
    p, e = jload(os.path.join(w, 'cert_out.json')), jload(os.path.join(ROOT, 'certificates', 'tail', 'cert_out.json'))
    note(rc == 0 and len(p['cells']) == len(e['cells']) == 81, 'tail: 81 cells with j <= 4 processed')
    bad = [(a['j'], a['q']) for a, b in zip(p['cells'], e['cells'])
           if (a['j'], a['q']) != (b['j'], b['q']) or (a['f_tt'] is None) != (b['f_tt'] is None) or
           (a['f_tt'] is not None and not close(a['f_tt'], b['f_tt'], 1e-6))]
    note(not bad, 'tail: every certified cell bound agrees with the shipped one to 1e-6 %s' % (bad[:4] or ''))
    neg = sorted((a['j'], a['q']) for a in p['cells'] if a['f_tt'] is None or a['f_tt'] <= 0)
    note(neg == [(0.0, 0.0), (0.5, -0.5), (0.5, 0.5), (1.0, 0.0)],
         'tail: the certified bound is positive in every cell with j <= 4 except (0,0), (1/2,+-1/2), (1,0)')
    for k in ('beta', 'sigma23', 'p', 'alpha', 'c0_upper', 'alpha_lower'):
        note(close(p['tail'][k], e['tail'][k], 1e-9), 'tail constant %s = %.9f' % (k, p['tail'][k]))
    note(p['tail']['J_an'] == e['tail']['J_an'] == 4.0, 'tail: closed form positive from j = 4 on')
    rc = run(w, ['make_T.py'], 'make_T.log', out)
    p, e = jload(os.path.join(work, 'v8_tail', 'results', 'T.json')), jload(os.path.join(ROOT, 'results', 'tail', 'T.json'))
    note(rc == 0 and (p['J0'], p['J_S'], p['null_caught']) == (e['J0'], e['J_S'], e['null_caught']), 'T.json: J0, J_S and the null flag equal the shipped ones')


TARGETS = {'lowcells': lowcells, 'blind': blind, 'tail': tail}


def main(argv):
    work = os.path.join(ROOT, 'work')
    if '--with-s2s2-control' in argv:
        S2S2[0] = True
        KEEP_PICKLES.add('tri2_j0_qNone_m0.pkl')
        argv = [a for a in argv if a != '--with-s2s2-control']
    if '--pickles' in argv:
        USE_PICKLES[0] = True
        argv = [a for a in argv if a != '--pickles']
    if '--work' in argv:
        i = argv.index('--work')
        work = os.path.abspath(argv[i + 1])
        argv = argv[:i] + argv[i + 2:]
    if len(argv) != 1 or argv[0] not in list(TARGETS) + ['all']:
        sys.exit(__doc__)
    names = list(TARGETS) if argv[0] == 'all' else [argv[0]]
    rc = 0
    for n in names:
        del FAIL[:]
        sub = os.path.join(work, n)
        if os.path.exists(sub):
            sys.exit('replay: %s already exists; remove it or pass --work' % sub)
        out = os.path.join(sub, '_out')
        os.makedirs(out)
        print('[replay] %s (work folder %s)' % (n, n), flush=True)
        TARGETS[n](sub, out)
        if FAIL:
            rc = 1
            print('[replay] %s: %d FAILURE(S)' % (n, len(FAIL)))
            for f in FAIL:
                print('   - ' + f)
        else:
            print('[replay] %s: PASS' % n)
    return rc


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
