#include "SRothman/JetSetup/interface/METTools.h"

#include <cmath>

namespace jetsetup {

  std::pair<double, double> type1Shift(const std::vector<Type1Jet>& jets, const Type1Cuts& cuts) {
    double dpx = 0, dpy = 0;
    for (const auto& j : jets) {
      const double full = j.pt * j.fullFactor * j.smear, l1 = j.pt * j.l1Factor;
      if (full <= cuts.ptMin || std::abs(j.eta) >= cuts.absEtaMax || j.emFraction >= cuts.emFractionMax)
        continue;
      dpx += (full - l1) * std::cos(j.phi);
      dpy += (full - l1) * std::sin(j.phi);
    }
    return {dpx, dpy};
  }

}  // namespace jetsetup
