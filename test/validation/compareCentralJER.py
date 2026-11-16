"""Compares the JER factors of PATJetJERCProducer (ours) and SmearedPATJetProducer (central) written by
compareCentralJER_cfg.py.

Usage: python3 compareCentralJER.py jer.root TEXTDIR [--mutate]
The central output is sorted by smeared pt, so its jets are paired with the input by direction (smearing keeps it).
Gen-matched jets (match recomputed here from the JSON resolution) have deterministic factors, which must agree. For
unmatched jets the two producers draw different random numbers, so z = (f - 1) / (res * sqrt(SF^2 - 1)) is compared:
both must have mean 0 and width 1 within their statistical uncertainty. The resolution and SF of the JME text files
the central producer reads (TEXTDIR, as in the cfg) must equal the JSON ones at every jet's (eta, pt, rho). --mutate scales our SF by 1.02 in the
recomputation, which must fail the matched check.
"""
import math
import sys

import correctionlib
import numpy as np
from DataFormats.FWLite import Events, Handle

JSON = '/cvmfs/cms-griddata.cern.ch/cat/metadata/JME/Run3-22EFGSep23-Summer22EE-NanoAODv12/2026-06-05/fatJet_jerc.json.gz'
cs = correctionlib.CorrectionSet.from_file(JSON)
sfC = cs['Summer22EE_22Sep2023_JRV2_MC_ScaleFactor_AK8PFPuppi']
resC = cs['Summer22EE_22Sep2023_JRV2_MC_PtResolution_AK8PFPuppi']
mutate = '--mutate' in sys.argv
TXT = sys.argv[2] + '/Summer22EE_22Sep2023_JRV2_MC_%s_AK8PFPuppi.txt'


def readText(path):
    """Rows (bin bounds of the two binned variables, values after the pt range) of a JME text file."""
    rows = []
    for line in open(path).read().splitlines()[1:]:
        v = [float(x) for x in line.split()]
        if v:
            rows.append((v[0:2], v[2:4], v[5:7], v[7:]))
    return rows


def lookup(rows, a, b, pt):
    for (a0, a1), (b0, b1), (p0, p1), par in rows:
        if a0 <= a < a1 and b0 <= b < b1:
            return par, min(max(pt, p0), p1)
    raise ValueError('no bin for %s %s' % (a, b))


sfRows, resRows = readText(TXT % 'SF'), readText(TXT % 'PtResolution')


def textSF(eta, pt):
    for (e0, e1), (p0, p1), _, v in sfRows:
        if e0 <= eta < e1 and p0 <= pt < p1:
            return v[0]
    raise ValueError('no SF bin for %s %s' % (eta, pt))


def textRes(eta, rho, pt):
    p, x = lookup(resRows, eta, rho, pt)
    return math.sqrt(p[0] * abs(p[0]) / (x * x) + p[1] * p[1] * x ** p[3] + p[2] * p[2])


payloadDiff = 0.0

handles = {k: Handle('std::vector<pat::Jet>') for k in ('jec', 'ours', 'central')}
gen, rho = Handle('std::vector<reco::GenJet>'), Handle('double')
matchedDiff, zOurs, zCentral, nMatched, nJets, orderOk = [], [], [], 0, 0, True
for ev in Events(sys.argv[1]):
    for k, h in handles.items():
        ev.getByLabel(k, h)
    ev.getByLabel('slimmedGenJetsAK8', gen)
    ev.getByLabel('fixedGridRhoFastjetAll', rho)
    r = rho.product()[0]
    gens = [(g.pt(), g.eta(), g.phi()) for g in gen.product()]
    jin, jo, jcAll = (list(handles[k].product()) for k in ('jec', 'ours', 'central'))
    orderOk &= len(jin) == len(jo) == len(jcAll)
    for a, o in zip(jin, jo):
        if a.pt() < 170:
            continue
        nJets += 1
        same = [c for c in jcAll if abs(c.eta() - a.eta()) < 1e-6 and abs(math.remainder(c.phi() - a.phi(), 2 * math.pi)) < 1e-6]
        orderOk &= len(same) == 1 and abs(o.eta() - a.eta()) < 1e-9 and abs(o.phi() - a.phi()) < 1e-9
        if len(same) != 1:
            continue
        c = same[0]
        pt, eta = a.pt(), a.eta()
        sf = sfC.evaluate(eta, pt) * (1.02 if mutate else 1.0)
        res = resC.evaluate(eta, pt, r)
        payloadDiff = max(payloadDiff, abs(textSF(eta, pt) - sf), abs(textRes(eta, r, pt) - res) / res)
        best, gpt = 1e9, None
        for g in gens:
            dR = math.hypot(eta - g[1], math.remainder(a.phi() - g[2], 2 * math.pi))
            if dR < 0.4 and abs(pt - g[0]) < 3 * res * pt and dR < best:
                best, gpt = dR, g[0]
        fo, fc = o.pt() / pt, c.pt() / pt
        if gpt is not None:
            nMatched += 1
            expect = 1 + (sf - 1) * (pt - gpt) / pt
            matchedDiff.append(max(abs(fo - expect), abs(fc - expect)))
        elif sf > 1:
            s = res * math.sqrt(sf * sf - 1)
            zOurs.append((fo - 1) / s)
            zCentral.append((fc - 1) / s)

ok = orderOk
print('jets above 170 GeV: %d, gen-matched %d, unmatched with SF > 1: %d; ours in source order, one central jet per input jet: %s'
      % (nJets, nMatched, len(zOurs), orderOk))
good = payloadDiff < 1e-6
ok &= good
print('%s payloads: max |SF_text - SF_json| or relative |res_text - res_json| = %.2e' % ('PASS' if good else 'FAIL',
                                                                                          payloadDiff))
d = max(matchedDiff) if matchedDiff else float('nan')
good = nMatched > 0 and d < 1e-5
ok &= good
print('%s matched: max |f - f_expected| over ours and central = %.2e' % ('PASS' if good else 'FAIL', d))
for name, z in (('ours', zOurs), ('central', zCentral)):
    z = np.array(z)
    n = len(z)
    m, s = z.mean(), z.std(ddof=1)
    good = n > 50 and abs(m) < 3 / math.sqrt(n) and abs(s - 1) < 3 / math.sqrt(2 * (n - 1))
    ok &= good
    print('%s unmatched %s: n %d, mean %.3f (3 sigma %.3f), width %.3f (3 sigma %.3f)'
          % ('PASS' if good else 'FAIL', name, n, m, 3 / math.sqrt(n), s, 3 / math.sqrt(2 * (n - 1))))
print('ALL PASS' if ok else 'SOME FAILED')
sys.exit(0 if ok else 1)
