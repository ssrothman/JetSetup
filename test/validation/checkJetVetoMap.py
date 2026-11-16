"""Recomputes the JME jet veto map event flag from MiniAOD with FWLite and correctionlib (AK4 PUPPI jets, JEC from the
raw momentum, JME jet ID, map) and compares it event by event with Selection_jetVetoMap of a NANO written for every
event (EventSelection/test/validation/validateSelection_cfg.py).

Usage: python3 checkJetVetoMap.py config.yaml miniaod.root nano.root [--isData] [--mutate]
--mutate lowers the jet pt threshold by 5 GeV in the recomputation; the check must then fail.
"""
import sys

import correctionlib
import numpy as np
import uproot
import yaml
from DataFormats.FWLite import Events, Handle

args = [a for a in sys.argv[1:] if not a.startswith('--')]
isData, mutate = '--isData' in sys.argv, '--mutate' in sys.argv
v = yaml.safe_load(open(args[0]))['selection']['reco']['jetVetoMap']
jec = correctionlib.CorrectionSet.from_file(v['jec']['correctionFile']).compound[v['jec']['dataKey' if isData else 'mcKey']]
jid = correctionlib.CorrectionSet.from_file(v['jetId']['correctionFile'])[v['jetId']['type'] + '_TightLeptonVeto']
vmap = correctionlib.CorrectionSet.from_file(v['correctionFile'])[v['key']]
ptMin = v['ptMin'] - (5 if mutate else 0)

jets, rho = Handle('std::vector<pat::Jet>'), Handle('double')
ours = {}
nJets = nVetoed = 0
for ev in Events(args[1]):
    ev.getByLabel(v['src'], jets)
    ev.getByLabel(v['rho'], rho)
    a = ev.eventAuxiliary()
    passed = True
    for j in jets.product():
        raw = j.correctedP4('Uncorrected')
        x = {'JetA': j.jetArea(), 'JetEta': raw.eta(), 'JetPt': raw.pt(), 'Rho': rho.product()[0], 'run': a.run()}
        pt = raw.pt() * jec.evaluate(*[x[i.name] for i in jec.inputs])
        f = {'eta': j.eta(), 'chHEF': j.chargedHadronEnergyFraction(), 'neHEF': j.neutralHadronEnergyFraction(),
             'chEmEF': j.chargedEmEnergyFraction(), 'neEmEF': j.neutralEmEnergyFraction(),
             'muEF': j.muonEnergyFraction(), 'chMultiplicity': j.chargedMultiplicity(),
             'neMultiplicity': j.neutralMultiplicity()}
        f['multiplicity'] = f['chMultiplicity'] + f['neMultiplicity']
        if pt <= ptMin or jid.evaluate(*[f[i.name] for i in jid.inputs]) < 0.5:
            continue
        if f['chEmEF'] + f['neEmEF'] >= v['emFractionMax']:
            continue
        nJets += 1
        if vmap.evaluate(v['mapType'], j.eta(), j.phi()) != 0:
            nVetoed += 1
            passed = False
    ours[(a.run(), a.luminosityBlock(), a.event())] = passed

t = uproot.open(args[2])['Events'].arrays(['run', 'luminosityBlock', 'event', 'Selection_jetVetoMap'], library='np')
theirs = {(int(r), int(l), int(e)): bool(f) for r, l, e, f in
          zip(t['run'], t['luminosityBlock'], t['event'], t['Selection_jetVetoMap'])}
common = ours.keys() & theirs.keys()
bad = sum(ours[k] != theirs[k] for k in common)
nFail = sum(not ours[k] for k in common)
ok = len(common) == len(ours) == len(theirs) and bad == 0 and nFail > 0
print('%s: %d events (%d in NANO), %d selected jets, %d in vetoed bins, %d events vetoed, %d mismatches'
      % ('PASS' if ok else 'FAIL', len(ours), len(theirs), nJets, nVetoed, nFail, bad))
sys.exit(0 if ok else 1)
