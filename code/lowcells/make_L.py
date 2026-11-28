# BAR-L seat: assemble results/L.json from the certified outputs (cert_run *_cert.json, rr_00.json, s2_result.json).
import json, os
H = os.path.dirname(os.path.abspath(__file__))
R = lambda f: json.load(open(os.path.join(H, f)))

c165 = R('S_0_0_-1.65_cert.json'); c035 = R('S_0_0_-0.35_cert.json'); c000 = R('S_0_0_0_cert.json')
cL1p = R('S_0.5_0.5_0.3_cert.json'); cL1m = R('S_0.5_-0.5_0.3_cert.json'); cL2 = R('S_1_0_0.1_cert.json')
rr = R('rr_00.json'); s2 = R('s2_result.json')
for c in (c165, c035, c000, cL1p, cL1m, cL2):
    assert c['ok'], c
assert s2['ok'] and s2['exact_m2'] and s2['admissible']
# RR lower counts
b1 = max(t['b'] for t in rr['one']['tests'] if t['ok'])      # loosest certified is fine; take the tightest:
b1 = min(t['b'] for t in rr['one']['tests'] if t['ok'])
b2 = min(t['b'] for t in rr['two']['tests'] if t['ok'])
# counts:  N(<= -1.65) = 0 ; N(< b1) >= 1 ; N(<= -0.35) <= 1 ; N(< b2) >= 2 ; N(<= 0) <= 2
assert c165['count_le'] == 0 and c035['count_le'] == 1 and c000['count_le'] == 2
assert b1 < -0.35 and b2 < 0
enc1 = [c165['mu0'], b1]; enc2 = [c035['mu0'], b2]
L = {
    "ctrl_00_tracefree": {"count": 2, "enclosures": [[str(enc1[0]), str(enc1[1])], [str(enc2[0]), str(enc2[1])]]},
    "null_s2s2": {"count": 1, "enclosure": ["-2.0", "-2.0"]},
    "L1": {"count": 0, "method": "two-sided matrix Riccati (Picone) certificate, Arb interval Cholesky of G/w on a cover of each half "
           "+ jump matrix at chi=pi/2; cells (1/2,+1/2) and (1/2,-1/2) both certified, no trace-free eigenvalue <= floor",
           "floor": min(cL1p['mu0'], cL1m['mu0'])},
    "L2": {"count": 0, "method": "two-sided matrix Riccati (Picone) certificate, Arb interval Cholesky of G/w on a cover of each half "
           "+ jump matrix at chi=pi/2; cell (1,0), no trace-free eigenvalue <= floor",
           "floor": cL2['mu0']},
    "L3": {"count": 1, "enclosure": [str(enc1[0]), str(enc1[1])]},
}
L["assumptions"] = json.load(open(os.path.join(H, 'assumptions.json')))
L["notes"] = ("Counts are of L = Delta_L - 2 Lambda (Lambda = 1) on trace-free tensors of the cell, from the Riccati certificate "
              "(upper bounds: N(<= mu0) <= sum of negative directions of the jump matrices) and rigorous Rayleigh-Ritz "
              "(lower bounds) in the same cell operator. (0,0): N(<=-1.65)=0, N(<%g)>=1, N(<=-0.35)<=1, N(<%g)>=2, N(<=0)<=2. "
              "The second (0,0) eigenvalue is the gauge mode Hess_0 u_1 (lambda_1 - 2, BAR-C); L3 drops it via the TT/gauge "
              "splitting. S2xS2 j=0: N(<=1)<=1 by the same certifier, eigenvalue -2 exact (constant frame vector, symbolic check). "
              "See RESULT-L.md." % (b1, b2))
json.dump(L, open(os.path.join(H, '..', 'results', 'L.json'), 'w'), indent=1)
print(json.dumps(L, indent=1)[:3000])
