#!/usr/bin/env python3
"""Checks that the reco all-particle event tables (RecoEvtAllJet<ch>Constituents) exclude exactly the channel's selected
leptons: their packed PF candidates (muon: sourceCandidatePtrs; electron: associatedPackedPFCandidates), the FSR photon
of a dressed lepton, and for electrons a lostTracks entry (the CTF track); nothing else.

    python3 checkLeptonExclusion.py --nano NANO --miniaod MINIAOD [--max-events N]     (inside cmsenv)

Per channel and selected lepton: the MiniAOD lepton is the same-charge one nearest in dR (< 0.5) to the stored dressed
lepton. Removed = candidates with |eta| < 2.4 and pt > 0 (packedPFCandidates, then lostTracks: the srcIdx order) that are
not in the table. Failures: a lepton candidate kept; a removed candidate that is neither a lepton candidate, nor one
photon per dressed lepton within dR 0.5, nor (electron channel) a candidate matching the electron's CTF track.
Exit code 1 on any failure.
"""
import argparse
import math
import sys

import uproot
from DataFormats.FWLite import Events, Handle

ABS_ETA_MAX = 2.4
CHANNELS = {'Zmumu': 13, 'Zee': 11}


def dR(a, b):
    dphi = (a[1] - b[1] + math.pi) % (2 * math.pi) - math.pi
    return math.hypot(a[0] - b[0], dphi)


def leptonKeys(lep, flavour, pf):
    """Keys in packedPFCandidates (a muon's PF candidate can be a charged hadron); a pointer elsewhere is recognised by
    differing kinematics."""
    if flavour == 11:
        return {r.key() for r in lep.associatedPackedPFCandidates()}
    out = set()
    for i in range(lep.numberOfSourceCandidatePtrs()):
        p = lep.sourceCandidatePtr(i)
        if p.isNonnull() and p.isAvailable() and p.key() < pf.size() and pf[p.key()].pt() == p.pt() and pf[p.key()].phi() == p.phi():
            out.add(p.key())
    return out


def ctfMatches(lep, cands, removed):
    """Removed candidates with the charge and kinematics (1% in pt, 0.005 in eta and phi) of the electron's CTF track."""
    t = lep.closestCtfTrackRef()
    if t.isNull() or not t.isAvailable():
        return set()
    return {k for k in removed if cands[k].charge() == t.charge() and abs(cands[k].pt() - t.pt()) < 0.01 * t.pt()
            and dR((cands[k].eta(), cands[k].phi()), (t.eta(), t.phi())) < 0.005}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--nano', required=True)
    ap.add_argument('--miniaod', required=True)
    ap.add_argument('--max-events', type=int, default=0)
    args = ap.parse_args()
    t = uproot.open(args.nano)['Events']
    br = ['event']
    for ch in CHANNELS:
        br += ['%sLeptons_%s' % (ch, c) for c in ('pt', 'eta', 'phi', 'charge', 'undressedPt')]
        br += ['nRecoEvtAllJet%s' % ch, 'RecoEvtAllJet%sConstituents_srcIdx' % ch]
    nano = t.arrays(br, library='ak')
    byEvent = {int(e): i for i, e in enumerate(nano['event'])}
    hPF, hLost = Handle('std::vector<pat::PackedCandidate>'), Handle('std::vector<pat::PackedCandidate>')
    hMu, hEl = Handle('std::vector<pat::Muon>'), Handle('std::vector<pat::Electron>')
    stats = dict(events=0, leptons=0, leptonsNoCandidate=0, leptonCandsRemoved=0, photonsRemoved=0, ctfRemoved=0,
                 dressed=0, failures=0)
    for ev in Events(args.miniaod):
        i = byEvent.get(ev.eventAuxiliary().event())
        if i is None:
            continue
        ev.getByLabel('packedPFCandidates', hPF)
        ev.getByLabel('lostTracks', hLost)
        ev.getByLabel('slimmedMuons', hMu)
        ev.getByLabel('slimmedElectrons', hEl)
        pf, lost = hPF.product(), hLost.product()
        cands = [pf[k] for k in range(pf.size())] + [lost[k] for k in range(lost.size())]
        for ch, flavour in CHANNELS.items():
            if nano['nRecoEvtAllJet%s' % ch][i] == 0:
                continue
            stats['events'] += 1
            kept = set(int(x) for x in nano['RecoEvtAllJet%sConstituents_srcIdx' % ch][i])
            removed = {k for k, c in enumerate(cands) if c.pt() > 0 and abs(c.eta()) < ABS_ETA_MAX and k not in kept}
            pool = hMu.product() if flavour == 13 else hEl.product()
            leps = []
            for j in range(len(nano['%sLeptons_pt' % ch][i])):
                d = (float(nano['%sLeptons_eta' % ch][i][j]), float(nano['%sLeptons_phi' % ch][i][j]))
                q = int(nano['%sLeptons_charge' % ch][i][j])
                best = min((l for l in pool if l.charge() == q), key=lambda l: dR((l.eta(), l.phi()), d), default=None)
                if best is None or dR((best.eta(), best.phi()), d) > 0.5:
                    print('event %d %s: lepton %d has no MiniAOD match' % (ev.eventAuxiliary().event(), ch, j))
                    stats['failures'] += 1
                    continue
                dressed = abs(float(nano['%sLeptons_pt' % ch][i][j]) - float(nano['%sLeptons_undressedPt' % ch][i][j])) > 1e-3
                leps.append((best, d, dressed))
            explained = set()
            for lep, d, dressed in leps:
                stats['leptons'] += 1
                stats['dressed'] += dressed
                keys = {k for k in leptonKeys(lep, flavour, pf) if abs(pf[k].eta()) < ABS_ETA_MAX and pf[k].pt() > 0}
                if not keys:
                    stats['leptonsNoCandidate'] += 1
                bad = keys - removed
                if bad:
                    print('event %d %s: lepton candidates kept: %s' % (ev.eventAuxiliary().event(), ch, sorted(bad)))
                    stats['failures'] += 1
                stats['leptonCandsRemoved'] += len(keys & removed)
                explained |= keys
                if flavour == 11:
                    lt = ctfMatches(lep, cands, removed - explained)
                    explained |= lt
                    stats['ctfRemoved'] += len(lt)
            # each removed photon within 0.5 belongs to its nearest lepton; a dressed lepton has exactly one, others none
            owned = [0] * len(leps)
            for k in removed - explained:
                if k >= pf.size() or cands[k].pdgId() != 22 or not leps:
                    continue
                dist = [dR((cands[k].eta(), cands[k].phi()), d) for _, d, _ in leps]
                j = min(range(len(leps)), key=dist.__getitem__)
                if dist[j] < 0.5:
                    owned[j] += 1
                    explained.add(k)
            for (lep, _, dressed), n in zip(leps, owned):
                if n != int(dressed):
                    print('event %d %s: lepton pt %.1f dressed %s, removed photons %d' % (ev.eventAuxiliary().event(), ch, lep.pt(), dressed, n))
                    stats['failures'] += 1
                stats['photonsRemoved'] += n
            extra = removed - explained
            if extra:
                print('event %d %s: unexplained removed candidates %s' % (ev.eventAuxiliary().event(), ch,
                      [(k, cands[k].pdgId(), round(cands[k].pt(), 2)) for k in sorted(extra)]))
                stats['failures'] += 1
        if args.max_events and stats['events'] >= args.max_events:
            break
    print(stats)
    sys.exit(1 if stats['failures'] or not stats['leptons'] else 0)


if __name__ == '__main__':
    main()
