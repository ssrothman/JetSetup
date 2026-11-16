"""Checks the back-to-back selection: the same input run with it enabled (on) and with every channel's backToBack
disabled (off). The expected selection is recomputed from the off NANO.

Usage: python3 -I checkBackToBack.py on_nano.root off_nano.root config.yaml [--mutate]
--mutate recomputes with dPhiMin + 0.1; every check that depends on the cut must then fail.
"""
import math
import sys

import awkward as ak
import numpy as np
import uproot
import yaml

onPath, offPath, cfgPath = sys.argv[1:4]
mutate = '--mutate' in sys.argv
with open(cfgPath) as f:
    sel = yaml.safe_load(f)['selection']
on = uproot.open(onPath)['Events'].arrays(library='ak')
off = uproot.open(offPath)['Events'].arrays(library='ak')
ok = True


def report(name, cond, detail=''):
    global ok
    ok &= bool(cond)
    print(('PASS ' if cond else 'FAIL ') + name + (': ' + detail if detail else ''))


LEVELS = {'reco': ('', 'RecoJet', 'Reco'), 'gen': ('Gen', 'GenJet', 'Gen')}


def expected(ev, level, ch, b2b):
    """Index of the jet selected by the channel in the off event ev, or None."""
    P, jets, _ = LEVELS[level]
    if not ev[P + 'Selection_' + ch + 'Sel'] or len(ev[P + ch + 'Boson_pt']) == 0:
        return None
    vpt, vphi = ev[P + ch + 'Boson_pt'][0], ev[P + ch + 'Boson_phi'][0]
    cand = [i for i in range(len(ev[jets + '_pt'])) if not ev[jets + '_veto' + ch][i]]
    if not cand:
        return None
    i = max(cand, key=lambda k: ev[jets + '_pt'][k])
    pt, phi = ev[jets + '_pt'][i], ev[jets + '_phi'][i]
    dphi = abs(math.remainder(phi - vphi, 2 * math.pi))
    asym = abs(pt - vpt) / (pt + vpt)
    dmin = b2b['dPhiMin'] + (0.1 if mutate else 0)
    return i if dphi > dmin and asym < b2b['asymmetryMax'] else None


offIdx = {e: k for k, e in enumerate(ak.to_list(off.event))}
onIdx = {e: k for k, e in enumerate(ak.to_list(on.event))}
chans = {lev: {ch: c['backToBack'] for ch, c in sel[lev]['channels'].items() if c['backToBack']['enabled']}
         for lev in LEVELS}
# Per off event: {(level, channel): selected jet index}.
sele = {}
for e, k in offIdx.items():
    ev = off[k]
    sele[e] = {(lev, ch): expected(ev, lev, ch, b) for lev in LEVELS for ch, b in chans[lev].items()}
# Channels without backToBack keep their own flag.
def passes(e):
    ev = off[offIdx[e]]
    for lev, (P, _, _) in LEVELS.items():
        for ch in sel[lev]['channels']:
            if ev[P + 'Selection_' + ch] and (ch not in chans[lev] or sele[e][(lev, ch)] is not None):
                return True
    return False


want = {e for e in offIdx if passes(e)}
report('written events', want == set(onIdx), '%d expected, %d written (of %d without back-to-back)'
       % (len(want), len(onIdx), len(offIdx)))
common = sorted(want & set(onIdx))

nFlag = nJet = nEEC = nJets = 0
badFlag = badJet = badEEC = 0
eecTables = sorted({b[:-len('Entries_iJet')] for b in on.fields if b.endswith('Entries_iJet')})
for e in common:
    a, b = on[onIdx[e]], off[offIdx[e]]
    for lev, (P, jets, eecPrefix) in LEVELS.items():
        for ch in chans[lev]:
            nFlag += 1
            hasJet = sele[e][(lev, ch)] is not None
            badFlag += bool(a[P + 'Selection_' + ch + 'B2B']) != hasJet
            badFlag += bool(a[P + 'Selection_' + ch]) != (bool(b[P + 'Selection_' + ch]) and hasJet)
        keep = sorted({i for (l, ch), i in sele[e].items() if l == lev and i is not None})
        nJets += len(keep)
        cols = [c[len(jets) + 1:] for c in on.fields if c.startswith(jets + '_') and not c.startswith(jets + '_b2b')]
        if len(a[jets + '_pt']) != len(keep):
            badJet += 1
            continue
        for kOn, kOff in enumerate(keep):
            nJet += 1
            same = all(a[jets + '_' + c][kOn] == b[jets + '_' + c][kOff] for c in cols)
            flags = all(bool(a[jets + '_b2b' + ch][kOn]) == (sele[e][(lev, ch)] == kOff) for ch in chans[lev])
            badJet += not (same and flags)
        for t in (x for x in eecTables if x.startswith(eecPrefix)):
            coords = [c for c in on.fields if c.startswith(t + 'Entries_') and c != t + 'Entries_iJet']
            for kOn, kOff in enumerate(keep):
                nEEC += 1
                mOn = np.asarray(a[t + 'Entries_iJet']) == kOn
                mOff = np.asarray(b[t + 'Entries_iJet']) == kOff
                badEEC += not all(np.array_equal(np.asarray(a[c])[mOn], np.asarray(b[c])[mOff]) for c in coords)
report('B2B and channel flags', badFlag == 0, '%d mismatches in 2 x %d (event, level, channel)' % (badFlag, nFlag))
report('selected jets', badJet == 0 and nJets > 0, '%d mismatches; %d jets compared column by column' % (badJet, nJet))
report('EEC entries of the selected jets', badEEC == 0 and nEEC > 0,
       '%d mismatches in %d (jet, table) over %s' % (badEEC, nEEC, eecTables))
# Everything that does not describe jets is unchanged for the written events.
jetTables = {'RecoJet', 'GenJet', 'RecoJetConstituents', 'GenJetConstituents'}
jetTables |= {x + s for x in eecTables for s in ('', 'Entries')}
flagCols = {P + 'Selection_' + ch for lev, (P, _, _) in LEVELS.items() for ch in chans[lev]}
other = [c for c in on.fields if c in off.fields and c.split('_')[0].removeprefix('n') not in jetTables
         and c.split('_')[0] not in jetTables and c not in flagCols]
diff = [c for c in other if ak.to_list(on[c][[onIdx[e] for e in common]]) != ak.to_list(off[c][[offIdx[e] for e in common]])]
report('other columns unchanged', not diff, '%d columns compared; differing: %s' % (len(other), diff[:5]))
print('ALL PASS' if ok else 'SOME FAILED')
sys.exit(0 if ok else 1)
