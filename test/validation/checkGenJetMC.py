"""Checks the boson association of EECGenJetMCTableProducer (GenJet_boson*, nBosonDaughters) against a recomputation
from the NANO GenPart table, which keeps the W/Z/H bosons and their daughters.

Usage: python3 -I checkGenJetMC.py nano.root [--mutate]
GenPart is stored with reduced float precision, so pt and Delta R are compared with tolerances, and a daughter or boson
within 1e-3 of the radius is not counted as a mismatch. --mutate recomputes with radius 0.6 instead of 0.8; the checks
must then fail.
"""
import sys

import awkward as ak
import numpy as np
import uproot

R = 0.6 if '--mutate' in sys.argv else 0.8
EDGE = 1e-3
LAST_COPY = 1 << 13
a = uproot.open(sys.argv[1])['Events'].arrays(filter_name=['GenJet_*', 'GenPart_*', 'nGenJet'], library='ak')


def dR(e1, p1, e2, p2):
    return np.hypot(e1 - e2, np.remainder(p1 - p2 + np.pi, 2 * np.pi) - np.pi)


nJets = nAssoc = badId = badPt = badDR = badDau = 0
for ev in a:
    pdg, mom = np.asarray(ev.GenPart_pdgId), np.asarray(ev.GenPart_genPartIdxMother)
    eta, phi, pt = np.asarray(ev.GenPart_eta), np.asarray(ev.GenPart_phi), np.asarray(ev.GenPart_pt)
    last = (np.asarray(ev.GenPart_statusFlags) & LAST_COPY) != 0
    qg = (np.abs(pdg) <= 6) | (pdg == 21)
    bosons = [i for i in np.nonzero(np.isin(np.abs(pdg), [23, 24, 25]) & last)[0] if np.any(qg & (mom == i))]
    for k in range(len(ev.GenJet_pt)):
        nJets += 1
        je, jp = ev.GenJet_eta[k], ev.GenJet_phi[k]
        d = {i: dR(je, jp, eta[i], phi[i]) for i in bosons}
        near = {i: v for i, v in d.items() if v < R}
        if any(abs(v - R) < EDGE for v in d.values()):
            continue
        best = min(near, key=near.get) if near else None
        if best is None:
            badId += ev.GenJet_bosonPdgId[k] != 0
            continue
        nAssoc += 1
        badId += ev.GenJet_bosonPdgId[k] != pdg[best]
        badPt += abs(ev.GenJet_bosonPt[k] / pt[best] - 1) > 0.01
        badDR += abs(ev.GenJet_bosonDR[k] - near[best]) > 0.01
        dd = dR(je, jp, eta[(mom == best) & qg], phi[(mom == best) & qg])
        if np.any(abs(dd - R) < EDGE):
            continue
        badDau += ev.GenJet_nBosonDaughters[k] != int(np.sum(dd < R))
ok = nAssoc > 20 and badId == badPt == badDR == badDau == 0
print('%s: %d gen jets, %d associated with a boson; mismatches: pdgId %d, pt %d, dR %d, nBosonDaughters %d'
      % ('PASS' if ok else 'FAIL', nJets, nAssoc, badId, badPt, badDR, badDau))
sys.exit(0 if ok else 1)
