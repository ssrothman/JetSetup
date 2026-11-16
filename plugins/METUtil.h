#ifndef SRothman_JetSetup_METUtil_h
#define SRothman_JetSetup_METUtil_h

#include "DataFormats/PatCandidates/interface/MET.h"

#include <cmath>

namespace jetsetup {

  // Copy of `met` with the default p4 (px, py), keeping its Raw and Type1 levels as they are: pat::MET stores the
  // other levels (and the NoShift offset) as shifts from the default p4, so setP4 alone would move them. The stored
  // uncertainty shifts other than NoShift still refer to the old p4.
  inline pat::MET withMETP4(const pat::MET& met, double px, double py) {
    pat::MET out(met);
    const auto raw = met.corP2(pat::MET::Raw), t1 = met.corP2(pat::MET::Type1);
    const double rawSumEt = met.corSumEt(pat::MET::Raw), t1SumEt = met.corSumEt(pat::MET::Type1);
    out.setP4(reco::Candidate::LorentzVector(px, py, 0, std::hypot(px, py)));
    // Every level also carries the stored NoShift offset from the old p4, which is not zero in some events.
    out.setUncShift(px, py, met.sumEt(), pat::MET::NoShift);
    out.setCorShift(raw.px, raw.py, rawSumEt, pat::MET::None);
    out.setCorShift(t1.px, t1.py, t1SumEt, pat::MET::T1);
    return out;
  }

}  // namespace jetsetup

#endif
