"""verdict_sat.py - sealed scorer for BAR-SAT. Reads controls_level.json, controls_span.json, level_result.json,
span_result.json in this folder and prints HOLDS / FAILED per item exactly as sealed. Every comparator below is printed
in BAR-SAT.md. Writes verdict_sat.json. No tolerance anywhere: all comparisons are of exact integers or booleans."""
import json, os, sys, hashlib

HERE = os.path.dirname(os.path.abspath(__file__))
L = lambda f: json.load(open(os.path.join(HERE, f)))

LEVEL = {'S4': 105, 'S5': 729, 'CP2': 70, 'S2xS2': 90, 'S2xS3': 315, 'S3xS3': 1102}
PIECES = {'S4': [(105, 1)], 'S5': [(729, 1)], 'CP2': [(35, 1), (35, 1)], 'S2xS2': [(15, 3), (15, 3)],
          'S2xS3': [(45, 2), (45, 2), (45, 3)], 'S3xS3': [(25, 1)] * 2 + [(128, 1)] * 4 + [(135, 1)] * 4}
RANK_H = {'S4': 105, 'S5': 729, 'CP2': 70, 'S2xS2': 30, 'S2xS3': 135, 'S3xS3': 540}
RANK_T = {'S4': 105, 'CP2': 70, 'S2xS2': 30}           # Killing triples (n = 4), and the same for H and T together
RANK_SINGLE = {'S4': 105, 'S5': 729, 'CP2': 70, 'S2xS2': 15, 'S2xS3': 45, 'S3xS3': 270}
SATURATED = {'S4': True, 'S5': True, 'CP2': True, 'S2xS2': False, 'S2xS3': False, 'S3xS3': False}
NEW = {'S4': False, 'S5': False, 'CP2': True, 'S2xS2': True, 'S2xS3': True, 'S3xS3': True}
OBJ = ['S4', 'S5', 'CP2', 'S2xS2', 'S2xS3', 'S3xS3']
LAMS = ['Lambda=1', 'Lambda=3/7']


def main():
    cl, cs, lv, sr = L('controls_level.json'), L('controls_span.json'), L('level_result.json'), L('span_result.json')
    items, notes = {}, {}

    # ---- controls
    items['C-L'] = bool(cl['controls_all'])
    ok = True
    for name in ['S3'] + OBJ:
        for lam in LAMS:
            c = cs['checks'][name][lam]
            ok &= c['H_nonzero_all'] and c['trace_zero_all'] and c['div_zero_all'] and c['casimir_2nLambda_all']
            ok &= (c['null_casimir_(2n-1)Lambda'] is False)
            if 'def_vs_(0.1)_all' in c:
                ok &= c['def_vs_(0.1)_all']
    toy = cs['toy_S3_ranks']
    ok &= toy['H_run0']['rank'] == 10 and toy['H_run1']['rank'] == 10
    items['C-S'] = bool(ok)
    items['C-D'] = all(lv['objects'][o]['dim_TT_level'] == LEVEL[o] for o in ('S4', 'CP2', 'S2xS2'))

    # ---- nulls (each must FAIL its check while the honest check passes: strict catches)
    n1 = True
    for name in OBJ:
        for lam in LAMS:
            nn = cs['checks'][name][lam]['null_noncommuting']
            n1 &= (nn['tuple_commutes'] is False) and (nn['null_casimir_2nLambda'] is False)
            n1 &= cs['checks'][name][lam]['casimir_2nLambda_all']
    items['N1'] = bool(n1)
    sq = cs['squashed_S2xS2']
    items['N2'] = all(sq[lam]['null_casimir_8Lambda1'] is False for lam in LAMS) and \
        all(cs['checks']['S2xS2'][lam]['casimir_2nLambda_all'] for lam in LAMS)
    n3 = True
    for name in ('S4', 'CP2', 'S2xS2'):
        for lam in LAMS:
            n3 &= cs['checks'][name][lam]['triples']['passing_signs'] == [-1]
    items['N3'] = bool(n3)
    s22 = sr['objects']['S2xS2']
    items['N4'] = (s22['H_single_generator_l=1']['rank'] == 15) and (s22['H_run0']['rank'] == 30)
    n5 = True
    for o in OBJ:
        adj = lv['objects'][o]['adjacent']
        r = sr['objects'][o]['H_run0']['rank']
        for side in ('below', 'above'):
            n5 &= (side in adj) and (adj[side]['dim'] != r)
    items['N5'] = bool(n5)

    # ---- predictions
    def P(o):
        e = lv['objects'][o]
        s = sr['objects'][o]
        good = e['dim_TT_level'] == LEVEL[o]
        good &= sorted((p['dim'], p['m_TT']) for p in e['pieces']) == sorted(PIECES[o])
        good &= s['H_run0']['rank'] == RANK_H[o] and s['H_run1']['rank'] == RANK_H[o]
        for run in ('H_run0', 'H_run1'):
            good &= s[run]['fields'] > LEVEL[o] and s[run]['columns'] > LEVEL[o]
        good &= s['H_single_generator_l=1']['rank'] == RANK_SINGLE[o]
        if o in RANK_T:
            for run in (0, 1):
                good &= s['T_run%d' % run]['rank'] == RANK_T[o]
                good &= s['combined_run%d' % run]['rank_H_and_T'] == RANK_T[o]
        good &= ((s['H_run0']['rank'] == e['dim_TT_level']) == SATURATED[o])
        notes[o] = 'level %d, H rank %d/%d, single %d%s' % (
            e['dim_TT_level'], s['H_run0']['rank'], s['H_run1']['rank'], s['H_single_generator_l=1']['rank'],
            (', T %d, H+T %d' % (s['T_run0']['rank'], s['combined_run0']['rank_H_and_T'])) if o in RANK_T else '')
        return bool(good)

    for i, o in enumerate(OBJ, 1):
        items['P%d' % i] = P(o)
    items['P7'] = all(sq[lam]['eig_H(K1)_is_6/q1+2/q2'] and sq[lam]['eig_H(K2)_is_2/q1+6/q2'] and
                      sq[lam]['div_zero_all'] and sq[lam]['trace_zero_all'] for lam in LAMS)

    # instrument hashes: the result files must name the hashes of the scripts as they are now
    hl = hashlib.sha256(open(os.path.join(HERE, 'level_dim.py'), 'rb').read()).hexdigest()
    hs = hashlib.sha256(open(os.path.join(HERE, 'span_rank.py'), 'rb').read()).hexdigest()
    items['INSTR'] = (cl['instrument_sha256'] == hl == lv['instrument_sha256']) and \
                     (cs['instrument_sha256'] == hs == sr['instrument_sha256'])

    label = {'C-L': 'control: level engine vs closed S^n formula + toy', 'C-S': 'control: span engine exact checks + toy S^3',
             'C-D': 'control: levels vs data in hand (105, 70, 90)', 'N1': 'null: non-commuting tuple fails the eigen-check',
             'N2': 'null: squashed S^2xS^2 fails 8 Lambda', 'N3': 'null: wrong Killing-bracket sign fails; sign -1 passes',
             'N4': 'null: dropped generator on S^2xS^2 gives 15 < 30', 'N5': 'null: adjacent TT levels have a different dimension',
             'P1': 'S^4 (not new content)', 'P2': 'S^5 (not new content)', 'P3': 'CP^2 (NEW)', 'P4': 'S^2xS^2 (NEW): deficit 30 of 90',
             'P5': 'S^2xS^3 (NEW): deficit 135 of 315', 'P6': 'S^3xS^3 (NEW): deficit 540 of 1102',
             'P7': 'squashed S^2xS^2 eigenvalues 6/q1+2/q2, 2/q1+6/q2 (NEW)', 'INSTR': 'result files carry the current instrument hashes'}
    for k, v in items.items():
        extra = ''
        if k.startswith('P') and k != 'P7':
            extra = '   [' + notes[OBJ[int(k[1:]) - 1]] + ']'
        print('%-6s %-7s %s%s' % (k, 'HOLDS' if v else 'FAILED', label[k], extra))
    allok = all(items.values())
    print('OVERALL', 'HOLD' if allok else 'FAILED')
    json.dump({'items': {k: ('HOLD' if v else 'FAILED') for k, v in items.items()}, 'notes': notes,
               'all_items_hold': bool(allok)}, open(os.path.join(HERE, 'verdict_sat.json'), 'w'), indent=1)
    return 0 if allok else 1


if __name__ == '__main__':
    sys.exit(main())
