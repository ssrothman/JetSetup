#ifndef SRothman_JetSetup_METTools_h
#define SRothman_JetSetup_METTools_h

#include <utility>
#include <vector>

// Framework-free Type-1 MET sum (JME: cms-jme-jerc.docs.cern.ch/application/type1_met).
namespace jetsetup {

  // One AK4 jet's inputs. The jet is the muon-subtracted raw jet: pt/eta/phi are its own, l1Factor and fullFactor are
  // the L1 and the full JEC factors evaluated on it, smear the nominal JER factor (1 in data), emFraction the
  // chEmEF + neEmEF of the raw jet.
  struct Type1Jet {
    double pt = 0, eta = 0, phi = 0;
    double l1Factor = 1, fullFactor = 1, smear = 1;
    double emFraction = 0;
  };

  struct Type1Cuts {
    double ptMin = 15, absEtaMax = 5.2, emFractionMax = 0.9;
  };

  // Sum over the jets with full pt > ptMin, |eta| < absEtaMax and emFraction < emFractionMax of (pt full - pt L1)
  // along the jet phi, with pt full = pt * fullFactor * smear and pt L1 = pt * l1Factor: (dpx, dpy). The Type-1 MET is
  // the raw MET minus this.
  std::pair<double, double> type1Shift(const std::vector<Type1Jet>& jets, const Type1Cuts& cuts);

}  // namespace jetsetup

#endif
