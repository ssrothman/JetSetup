"""Compares the muon subtraction of the Type-1 MET module with the central NanoAOD muonSubtrFactor
(Jet_muonSubtrFactor and CorrT1METJet_muonSubtrFactor = 1 - muon-subtracted raw pt / raw pt). Nano stores the factor with
6 bits of precision (steps of 1/128 at 0.5-1), so the comparison tolerance is 1e-2.
Usage: python3 checkMuonSubtraction.py miniaod.root nano.root
The MiniAOD file and the NANO file must contain the same events (matched on run, lumi, event). Per MiniAOD slimmedJetsPuppi
jet, matched to the Nano jet by direction (dR < 0.01) and raw pt (within 2%: Nano stores rawFactor coarsely), the factor is recomputed with two rules for the muon daughters:
  flags     packed isGlobalMuon or isStandAloneMuon (the CMSSW module's own rule on MiniAOD)
  +muons    flags, or the source candidate of a slimmedMuons muon with isGlobalMuon or isStandAloneMuon (PATMETType1Producer)."""
import sys

import numpy as np
import uproot
from DataFormats.FWLite import Events, Handle

nano = uproot.open(sys.argv[2])['Events']
cols = ['run', 'luminosityBlock', 'event', 'Jet_pt', 'Jet_eta', 'Jet_phi', 'Jet_rawFactor', 'Jet_muonSubtrFactor',
        'CorrT1METJet_rawPt', 'CorrT1METJet_eta', 'CorrT1METJet_phi', 'CorrT1METJet_muonSubtrFactor']
a = nano.arrays(cols, library='np')
index = {(int(r), int(l), int(e)): i for i, (r, l, e) in enumerate(zip(a['run'], a['luminosityBlock'], a['event']))}

jetH, muH = Handle('std::vector<pat::Jet>'), Handle('std::vector<pat::Muon>')
rows = []   # (isMuonJet, nanoFactor, flagsFactor, muonsFactor, rawPt)
nEvents = nMissing = nUnmatched = 0
unmatched = []
for ev in Events(sys.argv[1]):
    au = ev.eventAuxiliary()
    key = (au.run(), au.luminosityBlock(), au.event())
    if key not in index:
        nMissing += 1
        continue
    nEvents += 1
    i = index[key]
    ev.getByLabel('slimmedJetsPuppi', jetH)
    ev.getByLabel('slimmedMuons', muH)
    cands = {(mu.sourceCandidatePtr(k).id().id(), mu.sourceCandidatePtr(k).key()) for mu in muH.product()
             if mu.isGlobalMuon() or mu.isStandAloneMuon() for k in range(mu.numberOfSourceCandidatePtrs())}
    nanoRaw = np.concatenate([a['Jet_pt'][i] * (1 - a['Jet_rawFactor'][i]), a['CorrT1METJet_rawPt'][i]])
    nanoEta = np.concatenate([a['Jet_eta'][i], a['CorrT1METJet_eta'][i]])
    nanoPhi = np.concatenate([a['Jet_phi'][i], a['CorrT1METJet_phi'][i]])
    nanoF = np.concatenate([a['Jet_muonSubtrFactor'][i], a['CorrT1METJet_muonSubtrFactor'][i]])
    for j in jetH.product():
        raw = j.correctedP4(0)
        d = np.hypot(nanoEta - raw.eta(), (nanoPhi - raw.phi() + np.pi) % (2 * np.pi) - np.pi)
        k = np.argmin(d) if len(d) else -1
        if k < 0 or d[k] > 0.01 or abs(nanoRaw[k] / raw.pt() - 1) > 2e-2:
            nUnmatched += 1
            unmatched.append(raw.pt())
            continue
        res = []
        for useMuons in (False, True):
            px, py = raw.px(), raw.py()
            hasMu = False
            for dd in j.daughterPtrVector():
                if dd.isGlobalMuon() or dd.isStandAloneMuon() or (useMuons and (dd.id().id(), dd.key()) in cands):
                    p = dd.p4()
                    px, py = px - p.px(), py - p.py()
                    hasMu = True
            res.append((1 - np.hypot(px, py) / raw.pt(), hasMu))
        anyMu = any(abs(dd.pdgId()) == 13 for dd in j.daughterPtrVector())
        rows.append((anyMu, nanoF[k], res[0][0], res[1][0], raw.pt()))
r = np.array(rows, dtype=float)
print('events matched %d (not in NANO %d); jets matched %d, unmatched %d' % (nEvents, nMissing, len(r), nUnmatched))
TOL = 1e-2
for name, col in (('flags', 2), ('+muons', 3)):
    d = np.abs(r[:, col] - r[:, 1])
    mu = r[:, 0] == 1
    print('%-7s all jets: max |d| %.2e, %d beyond %g | jets with a pdgId 13 daughter (%d): %d beyond (max %.2e)' %
          (name, d.max(), (d > TOL).sum(), TOL, mu.sum(), (d[mu] > TOL).sum(), d[mu].max() if mu.any() else 0))
extra = np.abs(r[:, 3] - r[:, 2]) > 1e-6          # jets where the +muons rule subtracts more than the flags rule
bad = np.abs(r[:, 3] - r[:, 1]) > TOL
print('jets where +muons subtracts more than flags: %d; of the %d jets where +muons disagrees with Nano, %d are those' %
      (extra.sum(), bad.sum(), (bad & extra).sum()))
print('flags rule vs Nano on the jets where the rules differ: max |d| %.2e (Nano does not subtract them)' %
      (np.abs(r[extra, 2] - r[extra, 1]).max() if extra.any() else 0))
print('columns of the jets where the rules differ: isMuonJet, nano, flags, +muons, raw pt'); print(np.round(r[extra], 3))
