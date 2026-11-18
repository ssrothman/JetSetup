#include "SRothman/JetSetup/interface/TruthAxis.h"
#include "SRothman/JetSetup/interface/JetTools.h"

#include <algorithm>
#include <cstdlib>

namespace {
  bool isBoson(int pdgId) {
    const int a = std::abs(pdgId);
    return a >= 22 && a <= 25;
  }
  bool isQuarkOrGluon(int pdgId) {
    const int a = std::abs(pdgId);
    return (a >= 1 && a <= 6) || a == 21;
  }
}  // namespace

namespace jetsetup {

  bool isHadronicBoson(int pdgId, const std::vector<int>& daughterPdgIds, bool fromHardProcess) {
    if (!isBoson(pdgId) || (std::abs(pdgId) == 22 && !fromHardProcess))
      return false;
    if (std::find(daughterPdgIds.begin(), daughterPdgIds.end(), pdgId) != daughterPdgIds.end())
      return false;
    return std::any_of(daughterPdgIds.begin(), daughterPdgIds.end(), isQuarkOrGluon);
  }

  TruthStatus partonStatus(int pdgId, int status, bool isHardProcess, int motherPdgId) {
    const int a = std::abs(pdgId);
    if (!isHardProcess || status == 21 || !((a >= 1 && a <= 5) || a == 21))
      return kTruthNone;
    return isBoson(motherPdgId) ? kTruthDecayQuark : kTruthParton;
  }

  int truthMatch(double eta, double phi, const std::vector<TruthCandidate>& candidates, double dRMax) {
    for (const bool bosons : {true, false}) {
      int best = -1;
      double bestDR = dRMax;
      for (std::size_t i = 0; i < candidates.size(); ++i) {
        const auto& c = candidates[i];
        if ((c.status == kTruthBoson) != bosons || c.status == kTruthNone)
          continue;
        const double dR = deltaR(eta, phi, c.eta, c.phi);
        if (dR < bestDR) {
          bestDR = dR;
          best = int(i);
        }
      }
      if (best >= 0)
        return best;
    }
    return -1;
  }

}  // namespace jetsetup
