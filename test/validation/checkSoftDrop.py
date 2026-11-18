"""Compares jetsetup::softDropSubjets (production parameters) with the MiniAOD SoftDropPuppi subjets of slimmedJetsAK8.

Per jet with daughters: subjet count, constituent sets (packedPFCandidates keys), raw subjet four-momenta, and the
soft-drop mass recomputed from our raw subjets times each matched MiniAOD subjet's own JEC factor vs
groomedMass('SoftDropPuppi').

    cmsenv; python3 checkSoftDrop.py MINIAOD.root [maxEvents]
"""
import math
import sys
from collections import Counter

import ROOT
from DataFormats.FWLite import Events, Handle

ROOT.gSystem.Load('libSRothmanJetSetup.so')
ROOT.gInterpreter.Declare('#include "SRothman/JetSetup/interface/Axes.h"')


def eecJet(jet):
    j = ROOT.srothman.EECJet()
    for c in jet.daughterPtrVector():
        w = c.puppiWeight()
        if w * c.p() == 0:  # as jetsetup::appendConstituent
            continue
        p = ROOT.srothman.EECParticle()
        p.px, p.py, p.pz, p.E = w * c.px(), w * c.py(), w * c.pz(), w * c.energy()
        p.srcIdx = c.key()
        p.puppiWeight = w
        j.constituents.push_back(p)
    return j


def mass(px, py, pz, E):
    return math.sqrt(max(E * E - px * px - py * py - pz * pz, 0.0))


def main(path, maxEvents):
    h = Handle('std::vector<pat::Jet>')
    stats = Counter()
    worstP, worstM, worstD = 0.0, 0.0, 0.0
    for iev, ev in enumerate(Events(path)):
        if iev == maxEvents:
            break
        ev.getByLabel('slimmedJetsAK8', h)
        for jet in h.product():
            if jet.numberOfDaughters() == 0:
                continue
            stats['jets'] += 1
            ours = list(ROOT.jetsetup.softDropSubjets(eecJet(jet), 0.0, 0.1, 0.8))
            mini = [s.get() for s in jet.subjets('SoftDropPuppi')]
            stats['n %d/%d' % (len(ours), len(mini))] += 1
            if not mini:
                raw = jet.correctedP4('Uncorrected')
                outside = raw.pt() <= 100 or abs(raw.Rapidity()) >= 2.4  # ak8PFJetsPuppiConstituents cut
                stats['MiniAOD none, %s the SD input cut' % ('outside' if outside else 'INSIDE')] += 1
                continue
            if len(ours) != len(mini):
                continue
            # Match by constituent sets; a mismatch is a clustering difference.
            miniSets = [frozenset(d.key() for d in s.daughterPtrVector()) for s in mini]
            pairs = []
            for o in ours:
                k = frozenset(o.srcIdx)
                if k not in miniSets:
                    break
                pairs.append((o, mini[miniSets.index(k)]))
            if len(pairs) != len(ours):
                stats['constituent sets differ'] += 1
                zs = [min(a.pt(), b.pt()) / (a.pt() + b.pt()) for a, b in [mini] if len(mini) == 2]
                zo = [min(math.hypot(a.px, a.py), math.hypot(b.px, b.py)) / (math.hypot(a.px, a.py) + math.hypot(b.px, b.py))
                      for a, b in [ours] if len(ours) == 2]
                print('differing sets: z(MiniAOD) %s z(ours) %s' % (['%.4f' % z for z in zs], ['%.4f' % z for z in zo]))
                continue
            stats['constituent sets equal'] += 1
            sum4 = [0.0] * 4
            for o, m in pairs:
                # The MiniAOD subjet rebuilt from its own packed daughters: equal to ours iff the clustering agrees.
                d4 = [0.0] * 4
                for d in m.daughterPtrVector():
                    w = d.puppiWeight()
                    for i, v in enumerate((d.px(), d.py(), d.pz(), d.energy())):
                        d4[i] += w * v
                worstD = max(worstD, max(abs(a - b) for a, b in zip(d4, (o.px, o.py, o.pz, o.E))) / o.E)
                raw = m.correctedP4('Uncorrected')
                worstP = max(worstP, abs(math.hypot(o.px, o.py) / raw.pt() - 1))
                f = m.pt() / raw.pt()
                for i, v in enumerate((o.px, o.py, o.pz, o.E)):
                    sum4[i] += f * v
            msd = jet.groomedMass('SoftDropPuppi')
            if msd > 1:
                worstM = max(worstM, abs(mass(*sum4) / msd - 1))
    for k, v in sorted(stats.items()):
        print('%-28s %d' % (k, v))
    print('max |ours - sum of MiniAOD subjet packed daughters| / E  %.2e' % worstD)
    print('max |raw subjet pt / MiniAOD - 1|      %.2e' % worstP)
    print('max |msd (MiniAOD JEC) / MiniAOD - 1|  %.2e  (msd > 1 GeV)' % worstM)


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else -1)
