#!/usr/bin/env python
"""check_numbers.py -- every number that README.md and paper.md print for the main theorem, the master equation and
the saturation map, re-derived from the shipped result files and compared with the text.

For each row: the value is read (or computed with exact fractions / outward rounding) from a result file, and the
script asserts (a) that it supports the statement and (b) that the printed form appears in README.md and/or paper.md.
A bound must be printed rounded the safe way (a lower bound down, an upper bound up, an interval outward).
Run from anywhere:  python tools/check_numbers.py     (last line: `check_numbers: ALL OK (N rows)`; exit 0)
"""
import json
import os
import sys
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_EVEN
from fractions import Fraction

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
README = open(os.path.join(ROOT, 'README.md'), encoding='utf-8').read()
PAPER = open(os.path.join(ROOT, 'paper.md'), encoding='utf-8').read()
ROWS, BAD = [], []


def jl(rel):
    with open(os.path.join(ROOT, rel), encoding='utf-8') as fh:
        return json.load(fh)


def q(x, n, mode):
    return format(Decimal(repr(x)).quantize(Decimal(1).scaleb(-n), rounding=mode), 'f')


def row(what, printed, source, ok, where=('paper',)):
    texts = {'paper': PAPER, 'readme': README}
    found = all(printed in texts[w] for w in where)
    ROWS.append((what, printed, source, 'ok' if (ok and found) else ('NOT IN TEXT' if ok else 'MISMATCH')))
    if not (ok and found):
        BAD.append(what)


# ---- certificate 1 --------------------------------------------------------------------------------------------
def cert(name, thr, count, leaves=None):
    d = jl('certificates/lowcells/' + name)
    ok = d['ok'] is True and Fraction(d['mu0_exact']) == Fraction(thr) and d['count_le'] == count
    lv = [p['leaves'] for p in d['pieces']]
    return ok, lv


ok, lv = cert('S_0.5_0.5_0.3_exact_3_10_cert.json', '3/10', 0)
row('L1 (+): none <= 3/10; leaves', '284 + 284 leaves', 'certificates/lowcells/S_0.5_0.5_0.3_exact_3_10_cert.json', ok and lv == [284, 284])
ok, lv = cert('S_0.5_-0.5_0.3_exact_3_10_cert.json', '3/10', 0)
row('L1 (-): none <= 3/10', r'\tfrac3{10}', 'certificates/lowcells/S_0.5_-0.5_0.3_exact_3_10_cert.json', ok and lv == [284, 284])
ok, lv = cert('S_1_0_0.1_exact_1_10_cert.json', '1/10', 0)
row('L2: none <= 1/10; leaves', '388 + 388 leaves', 'certificates/lowcells/S_1_0_0.1_exact_1_10_cert.json', ok and lv == [388, 388])
ok, lv = cert('S_0_0_-1.65_exact_-33_20_cert.json', '-33/20', 0)
row('ctrl-a: N(<= -33/20) = 0; leaves', '1561 + 1561 leaves', 'certificates/lowcells/S_0_0_-1.65_exact_-33_20_cert.json', ok and lv == [1561, 1561])
ok, lv = cert('S_0_0_-0.35_exact_-7_20_cert.json', '-7/20', 1)
row('ctrl-b: N(<= -7/20) <= 1; leaves', '3994 + 3994 leaves', 'certificates/lowcells/S_0_0_-0.35_exact_-7_20_cert.json', ok and lv == [3994, 3994])
ok, lv = cert('S_0_0_0_exact_0_1_cert.json', '0', 2)
d = jl('certificates/lowcells/S_0_0_0_exact_0_1_cert.json')
row('ctrl-c: N(<= 0) <= 2; 4 pieces, two restart jumps', '4 pieces; two restart jumps', 'certificates/lowcells/S_0_0_0_exact_0_1_cert.json',
    ok and len(lv) == 4 and [j['k'] for j in d['jumps']] == [1, 1, 0])
for name in ('S_0.5_0.5_0.3_exact_1_2_cert.json', 'S_1_0_0.1_exact_1_4_cert.json'):
    row('control %s must not certify' % name, 'NOT certified', 'certificates/lowcells/' + name, jl('certificates/lowcells/' + name)['ok'] is False)
rr = jl('certificates/lowcells/rr_exact.json')
t = {x['b']: x for k in ('nvec1', 'nvec2') for x in rr[k]['tests']}
row('RR-1: N(< -13/8) >= 1', r'N(<-\tfrac{13}8)\ge1', 'certificates/lowcells/rr_exact.json', t['-13/8']['ok'] and t['-13/8']['certified_at_least'] == 1)
row('RR-2: N(< -11/100) >= 2', r'N(<-\tfrac{11}{100})\ge2', 'certificates/lowcells/rr_exact.json',
    t['-11/100']['ok'] and t['-11/100']['certified_at_least'] == 2 and t['-1/10']['ok'])
row('RR control at -163/100 not certified', r'-\tfrac{163}{100}', 'certificates/lowcells/rr_exact.json', t['-163/100']['ok'] is False)
row('RR: 8000 pieces', '8000 pieces', 'certificates/lowcells/rr_exact.json', rr['nvec1']['npieces'] == 8000)
log = open(os.path.join(ROOT, 'certificates/lowcells/rq_x.log'), encoding='utf-8').read()
lo, hi = [float(v) for v in log.split('RQ(x) in [')[1].split(']')[0].split(',')]
row('Lemma S: RQ(x) lower bound (rounded down)', q(lo, 9, ROUND_FLOOR), 'certificates/lowcells/rq_x.log', 'certified RQ(x) < 2 : True' in log and q(lo, 9, ROUND_FLOOR) == '1.883019097')
row('Lemma S: RQ(x) upper bound (rounded up)', q(hi, 9, ROUND_CEILING), 'certificates/lowcells/rq_x.log', q(hi, 9, ROUND_CEILING) == '1.883019253')

# ---- certificate 2 --------------------------------------------------------------------------------------------
bl = jl('results/blind/BL.json')
e = bl['c00_enclosures']
row('tight TT enclosure', '-1.6299009178729902,\\,-1.6299009178729897', 'results/blind/BL.json c00_enclosures[0]',
    e[0] == [-1.6299009178729902, -1.6299009178729897] and bl['c00_tracefree_count'] == 2 and -33 / 20 < e[0][0] and e[0][1] < -13 / 8,
    where=('paper', 'readme'))
row('gauge enclosure', '-0.116996273994213,\\,-0.11699627399421297', 'results/blind/BL.json c00_enclosures[1]', e[1] == [-0.116996273994213, -0.11699627399421297])
row('(1/2,+-1/2) lowest >=', '0.4577063946911597', 'results/blind/BL.json', bl['c_half_plus']['lower_bound'] == bl['c_half_minus']['lower_bound'] == 0.4577063946911597
    and bl['c_half_plus']['count'] == 0)
row('(1,0) lowest >=', '0.20086620987239137', 'results/blind/BL.json', bl['c_10']['lower_bound'] == 0.20086620987239137 and bl['c_10']['count'] == 0)
row('S2xS2 control: 1 negative at -2', 'exactly 1 negative eigenvalue, enclosed at $`-2`$', 'results/blind/BL.json', bl['s2s2_count'] == 1 and
    bl['s2s2_enclosure'][0] <= -2 <= bl['s2s2_enclosure'][1])
sc = jl('results/blind/cell_c00_scalar.json')
row('scalar lambda_1 enclosure (cell json)', '1.88300372600578701(3)', 'results/blind/cell_c00_scalar.json',
    sc['lehmann']['18']['enclosures'][1][2].startswith('[1.88300372600578701 +/- 2.9') and sc['riccati']['mu'] == 2.5)
z = sc['lehmann']['18']['enclosures'][0]
row('scalar zero mode enclosure (outward)', '[-2.3\\times10^{-25},\\,3.4\\times10^{-27}]', 'results/blind/cell_c00_scalar.json',
    -2.3e-25 <= z[0] <= 0 <= z[1] <= 3.4e-27)
tfc = jl('results/blind/cell_c00_tracefree.json')['lehmann']['18']['enclosures'][0]
row('release re-run: balls of the negative mode', '-1.6299009178729902', 'results/blind/cell_c00_tracefree.json',
    tfc[2] == '[-1.62990091787298998 +/- 3.54e-18]' and tfc[3] == '[-1.62990091787298998 +/- 4.09e-18]' and tfc[0] == e[0][0] and tfc[1] == e[0][1]
    and bl == jl('results/blind/lab-run/BL.json'))
# Li-Sun / Liu normalisation: L_g eigenvalue = (3/2) mu0/Lambda at Ric = 3 g
v = 1.5 * (e[0][0] + e[0][1]) / 2
row('eigenvalue in the Li-Sun normalisation (nearest)', q(v, 7, ROUND_HALF_EVEN), 'results/blind/BL.json (x 3/2)', q(v, 7, ROUND_HALF_EVEN) == '-2.4448514')

# ---- tail ------------------------------------------------------------------------------------------------------
T = jl('certificates/tail/cert_out.json')
four = {(0.0, 0.0), (0.5, 0.5), (0.5, -0.5), (1.0, 0.0)}
low14 = [x['f_tt'] for x in T['cells'] if x['j'] <= 1.0 and (x['j'], x['q']) not in four]
row('14 low cells: smallest certified bound (rounded down)', q(min(low14), 4, ROUND_FLOOR), 'certificates/tail/cert_out.json', len(low14) == 14 and min(low14) > 0)
mins = [min(x['f_tt'] for x in T['cells'] if x['j'] == j) for j in (1.5, 2.0, 2.5, 3.0, 3.5)]
txt = ', '.join(q(m, 4, ROUND_FLOOR) for m in mins[:4]) + ' and ' + q(mins[4], 4, ROUND_FLOOR)
row('minima over q for j = 3/2..7/2 (rounded down)', txt, 'certificates/tail/cert_out.json', all(m > 0 for m in mins))
row('alpha lower bound (rounded down)', q(T['tail']['alpha_lower'], 9, ROUND_FLOOR), 'certificates/tail/cert_out.json tail.alpha_lower', True)
row('c0 upper bound (rounded up)', q(T['tail']['c0_upper'], 9, ROUND_CEILING), 'certificates/tail/cert_out.json tail.c0_upper', True)
f4 = T['tail']['alpha_lower'] * 20 - T['tail']['c0_upper']
row('f(4) > 0 (value rounded down)', q(f4, 3, ROUND_FLOOR), 'certificates/tail/cert_out.json', f4 > 0 and T['tail']['J_an'] == 4.0)
neg = sorted((x['j'], x['q']) for x in T['cells'] if x['f_tt'] <= 0)
below4 = [x for x in T['cells'] if x['j'] < 4.0]
row('boxes left by the closed form (spin below 4)', 'leaves 68', 'certificates/tail/cert_out.json', len(below4) == 68, where=('readme',))
row('boxes emptied by computer (all of those but cell (0,0))', '67 of them', 'certificates/tail/cert_out.json + certificates/lowcells',
    len(below4) - 1 == 67 and sum(1 for x in below4 if x['f_tt'] > 0) == 64, where=('readme',))
row('the same two counts in the paper', 'leaves 68 boxes', 'certificates/tail/cert_out.json', len(below4) == 68)
row('cells where the tail bound is not positive', 'All 81 cells', 'certificates/tail/cert_out.json', len(T['cells']) == 81 and neg == sorted(four))

# ---- master equation ---------------------------------------------------------------------------------------------
R = jl('results/master/run_M.json')
S = jl('referees/code/master/spec_R.json')
nu = None
logS = open(os.path.join(ROOT, 'certificates/lowcells/rq_x.log'), encoding='utf-8').read()
a, b = logS.split('nu in (')[1].split(')')[0].split(',')
nu = float((Fraction(a.strip()) + Fraction(b.strip())) / 2)
Sfac = 3 * (1 + nu * nu)
for key, lam, mu in (('PRINTED', '-6.441420275798', '-1.989279'), ('PRINTED_Dfix', '-6.000970412012', '-1.853257'),
                     ('PRINTED_Ffix', '-5.747354784568', '-1.774934'), ('PRINTED_Ffix_Dfix', '-5.277728869595', '-1.629901')):
    x = Decimal(R[key]['even_mp']['30'][0])
    okv = R[key]['even_mp']['25'][0] == R[key]['even_mp']['30'][0]
    row('master equation %s: lambda~0 (nearest)' % key, lam, 'results/master/run_M.json', okv and format(x.quantize(Decimal('1e-12'), rounding=ROUND_HALF_EVEN), 'f') == lam)
    row('master equation %s: mu0/Lambda (nearest)' % key, mu, 'results/master/run_M.json / S = 3(1+nu^2)', q(float(x) / Sfac, 6, ROUND_HALF_EVEN) == mu)
ref = {k: S[k]['N48'][0][0] for k in ('printed',)}
row('referee solver reproduces the printed value', '-6.44142027579817', 'referees/code/master/spec_R.json', abs(ref['printed'] - float(R['PRINTED']['even_mp']['30'][0])) < 1e-10)
row('exponent 2.948 at x = 0 for the printed F', '2.948', 'results/master/run_M.json', R['PRINTED']['exp_x0'][1].startswith('2.948') and R['OURS_y']['exp_x0'] == ['0.0', '3.0'])

# ---- saturation ---------------------------------------------------------------------------------------------------
Lv = jl('results/saturation/level_result.json')['objects']
Sp = jl('results/saturation/span_result.json')['objects']
want = {'S4': (105, 105), 'S5': (729, 729), 'CP2': (70, 70), 'S2xS2': (90, 30), 'S2xS3': (315, 135), 'S3xS3': (1102, 540)}
for k, (dim, rk) in want.items():
    o = Sp[k]
    r = o['combined_run0']['rank_H_and_T'] if 'combined_run0' in o else o['H_run0']['rank']
    row('saturation %s: level %d, span %d' % (k, dim, rk), '| %d | %d |' % (dim, rk), 'results/saturation/level_result.json, span_result.json',
        Lv[k]['dim_TT_level'] == dim and r == rk and o['H_run0']['rank'] == o['H_run1']['rank'])
V = jl('results/saturation/verdict_sat.json')
row('saturation sealed scorer: only N1 failed', 'scored FAILED', 'results/saturation/verdict_sat.json',
    V['all_items_hold'] is False and [k for k, v in V['items'].items() if v != 'HOLD'] == ['N1'])
P = jl('results/saturation/posthoc_kahler2.json')
row('post hoc 90 (unsealed; the blind 60 is in referees/BLIND-SAT-1.md)', '90 of 90', 'results/saturation/posthoc_kahler2.json ranks',
    P['label'].startswith('POST HOC') and P['ranks']['all'] == 90 and P['ranks']['H'] == 30 and P['ranks']['H + T_oo'] == 60, where=('readme',))

# ---- Lean file: the constants it uses are the printed ones ---------------------------------------------------
LEANF = open(os.path.join(ROOT, 'lean', 'PageArith.lean'), encoding='utf-8').read()
row('Lean tail constants equal the printed certified bounds', '0.535788318', 'lean/PageArith.lean',
    '0.535788318 ≤ a' in LEANF and 'c ≤ 8.698550677' in LEANF and q(T['tail']['alpha_lower'], 9, ROUND_FLOOR) == '0.535788318'
    and q(T['tail']['c0_upper'], 9, ROUND_CEILING) == '8.698550677')
row('Lean nu bracket equals the bracket printed by rq_x.py', '0.28170155', 'lean/PageArith.lean, certificates/lowcells/rq_x.log',
    '5634031 / 20000000' in LEANF and '7042539 / 25000000' in LEANF and 'nu in (5634031/20000000, 7042539/25000000)' in logS
    and Fraction(5634031, 20000000) == Fraction('0.28170155') and Fraction(7042539, 25000000) == Fraction('0.28170156'))
row('Lean tight window equals the certified enclosure', '-1.6299009178729902', 'lean/PageArith.lean, results/blind/BL.json',
    '-1.6299009178729902' in LEANF and '-1.6299009178729897' in LEANF and e[0] == [-1.6299009178729902, -1.6299009178729897])
row('Lean RQ bounds equal the printed ones', '1.883019097', 'lean/PageArith.lean', '1.883019097' in LEANF and '1.883019253' in LEANF)
row('Lean check ids cited in the paper', 'a194e46997', 'paper.md Section 4.5', '578bbc3442' in PAPER, where=('paper', 'readme'))
w = max(len(r[0]) for r in ROWS)
for what, printed, source, status in ROWS:
    print('%-4s %-*s  %-48s  %s' % (status if status == 'ok' else 'BAD ', w, what, printed[:48], source))
    if status != 'ok':
        print('     -> ' + status)
print('check_numbers: %s (%d rows)' % ('ALL OK' if not BAD else '%d PROBLEM(S)' % len(BAD), len(ROWS)))
sys.exit(1 if BAD else 0)
