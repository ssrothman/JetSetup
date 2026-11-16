"""Checks the MET correction modules on MiniAOD (output of validateMET_cfg.py).
Usage: python3 checkMET.py config.yaml miniaod.root met.root [--isData] [--noJER]
 1. Closure: metType1Stored (Type-1 from the production JEC factors stored in the jets) vs the default p4 of
    slimmedMETsPuppi (production Type-1); the Raw and Type1 levels of every output MET vs the input's.
 2. Independent recomputation (FWLite + correctionlib, not the module code) of the V4 Type-1 MET (no JER; run the cfg
    with jer=0 for MC) and of the XY-corrected MET, compared with metType1 and metXY.
 3. Size of the V4 vs production Type-1 difference and of the XY shift."""
import sys

import correctionlib
import numpy as np
import yaml
from DataFormats.FWLite import Events, Handle

args = [a for a in sys.argv[1:] if not a.startswith('--')]
isData = '--isData' in sys.argv
cfg = yaml.safe_load(open(args[0]))
reco, inputs = cfg['selection']['reco'], cfg['inputs']
m = reco['metCorrections']
t, xy = m['type1'], m['xy']
cs = correctionlib.CorrectionSet.from_file(t['correctionFile'])
l1 = cs[t['l1DataKey' if isData else 'l1McKey']]
full = cs.compound[t['dataKey' if isData else 'mcKey']]
xyc = correctionlib.CorrectionSet.from_file(xy['correctionFile'])['met_xy_corrections']
v = reco['vertex']

metH, jetH, rhoH, pvH, muH = (Handle('std::vector<pat::MET>'), Handle('std::vector<pat::Jet>'), Handle('double'),
                              Handle('std::vector<reco::Vertex>'), Handle('std::vector<pat::Muon>'))
modH = {n: Handle('std::vector<pat::MET>') for n in ('metType1Stored', 'metType1', 'metXY')}
mod = {}
for ev in Events(args[2]):
    a = ev.eventAuxiliary()
    key = (a.run(), a.luminosityBlock(), a.event())
    mod[key] = {}
    for n, h in modH.items():
        ev.getByLabel(n, h)
        o = h.product()[0]
        mod[key][n] = (o.px(), o.py(), o.uncorPx(), o.uncorPy(), o.corPx(1), o.corPy(1))

rows = []
for ev in Events(args[1]):
    a = ev.eventAuxiliary()
    key = (a.run(), a.luminosityBlock(), a.event())
    ev.getByLabel(inputs['met'], metH)
    ev.getByLabel(t['jets'], jetH)
    ev.getByLabel(t['rho'], rhoH)
    ev.getByLabel(inputs['vertices'], pvH)
    ev.getByLabel(inputs['muons'], muH)
    muonCands = {(p.id().id(), p.key()) for mu in muH.product() if mu.isGlobalMuon() or mu.isStandAloneMuon()
                 for p in (mu.sourceCandidatePtr(i) for i in range(mu.numberOfSourceCandidatePtrs()))}
    met = metH.product()[0]
    rho = rhoH.product()[0]
    dx = dy = 0.0
    for j in jetH.product():
        raw = j.correctedP4(0)
        px, py, pz, e = raw.px(), raw.py(), raw.pz(), raw.energy()
        for d in j.daughterPtrVector():
            if d.isGlobalMuon() or d.isStandAloneMuon() or (d.id().id(), d.key()) in muonCands:
                p = d.p4()
                px, py, pz, e = px - p.px(), py - p.py(), pz - p.pz(), e - p.energy()
        pt = np.hypot(px, py)
        if pt <= 0:
            continue
        eta = np.arcsinh(pz / pt)
        x = {'JetA': j.jetArea(), 'JetEta': eta, 'JetPt': pt, 'Rho': rho, 'run': float(a.run())}
        c1 = l1.evaluate(*[x[i.name] for i in l1.inputs])
        c = full.evaluate(*[x[i.name] for i in full.inputs])
        em = j.chargedEmEnergyFraction() + j.neutralEmEnergyFraction() if j.isPFJet() else 0.0
        if pt * c > t['ptMin'] and abs(eta) < t['absEtaMax'] and em < t['emFractionMax']:
            phi = np.arctan2(py, px)
            dx += pt * (c - c1) * np.cos(phi)
            dy += pt * (c - c1) * np.sin(phi)
    t1x, t1y = met.uncorPx() - dx, met.uncorPy() - dy
    npv = sum(1 for p in pvH.product() if not p.isFake() and p.ndof() > v['ndofMin'] and abs(p.z()) < v['absZMax']
              and p.position().Rho() < v['rhoMax'])
    pt, phi = np.hypot(t1x, t1y), np.arctan2(t1y, t1x)
    f = lambda w: xyc.evaluate(w, xy['metType'], xy['epoch'], 'DATA' if isData else 'MC', xy['variation'], pt, phi, float(npv))
    xyx, xyy = f('pt') * np.cos(f('phi')), f('pt') * np.sin(f('phi'))
    mo = mod[key]
    rows.append((met.px(), met.py(), met.uncorPx(), met.uncorPy(), met.corPx(1), met.corPy(1), t1x, t1y, xyx, xyy,
                 *mo['metType1Stored'][:2], *mo['metType1'][:2], *mo['metXY'][:2],
                 *mo['metType1'][2:], *mo['metXY'][2:]))
r = np.array(rows)
n = len(r)
ok = True


def report(name, d, tol, allowedFraction=0.0):
    global ok
    d = np.abs(d)
    nBad = int((d >= tol).sum())
    good = nBad <= allowedFraction * len(d)
    ok &= good
    print('%s %-62s max |d| %.3g GeV, %d beyond tol %g (n=%d)' % ('PASS' if good else 'FAIL', name, d.max(), nBad, tol, n))


prodx, prody = r[:, 0], r[:, 1]
report("closure: stored-JEC Type-1 px vs slimmedMETsPuppi (<= 1 event in 500 beyond tol)", r[:, 10] - prodx, 0.05, 0.002)
report("closure: stored-JEC Type-1 py vs slimmedMETsPuppi (<= 1 event in 500 beyond tol)", r[:, 11] - prody, 0.05, 0.002)
report('metType1 px vs independent recomputation', r[:, 12] - r[:, 6], 1e-3)
report('metType1 py vs independent recomputation', r[:, 13] - r[:, 7], 1e-3)
report('metXY px vs independent recomputation', r[:, 14] - r[:, 8], 1e-3)
report('metXY py vs independent recomputation', r[:, 15] - r[:, 9], 1e-3)
# pat::MET packs the stored shifts (relative precision ~1e-3), so the tolerance grows with the MET.
scale = np.concatenate([np.hypot(r[:, 2], r[:, 3]), np.hypot(r[:, 2], r[:, 3])])
report('Raw level of metType1 vs input raw (packed shifts, rel 2e-3)',
       (np.concatenate([r[:, 16] - r[:, 2], r[:, 17] - r[:, 3]])) / (0.05 + 2e-3 * scale), 1.0)
scale = np.concatenate([np.hypot(r[:, 4], r[:, 5]), np.hypot(r[:, 4], r[:, 5])])
report('Type1 level of metXY vs input Type1 (packed shifts, rel 2e-3)',
       (np.concatenate([r[:, 22] - r[:, 4], r[:, 23] - r[:, 5]])) / (0.05 + 2e-3 * scale), 1.0)
d = np.hypot(r[:, 12] - prodx, r[:, 13] - prody)
print('V4 vs production Type-1: median |dMET| %.3f GeV, 99%% %.2f, max %.2f; XY shift: median %.3f GeV, max %.2f' %
      (np.median(d), np.percentile(d, 99), d.max(), np.median(np.hypot(r[:, 14] - r[:, 12], r[:, 15] - r[:, 13])),
       np.hypot(r[:, 14] - r[:, 12], r[:, 15] - r[:, 13]).max()))
sys.exit(0 if ok else 1)
