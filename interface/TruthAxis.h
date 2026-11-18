#ifndef SRothman_JetSetup_TruthAxis_h
#define SRothman_JetSetup_TruthAxis_h

#include <cstdint>
#include <vector>

// Framework-free rules of the truth jet axis (EECJetAxisProducer, type truth), on generator-record summaries.
namespace jetsetup {

  // Status of a truth axis: the boson, a quark from a boson decay, another hard-process parton, or none (jet axis).
  enum TruthStatus : std::uint8_t { kTruthBoson = 0, kTruthDecayQuark = 1, kTruthNone = 2, kTruthParton = 3 };

  // gamma, Z, W or H whose daughters include a quark or gluon and whose last copy in the (pruned) record this is (no
  // daughter of the same pdgId); a photon must also come from the hard process, which excludes QED-shower photons.
  bool isHadronicBoson(int pdgId, const std::vector<int>& daughterPdgIds, bool fromHardProcess);

  // kTruthDecayQuark or kTruthParton for an outgoing (Pythia 8 status != 21) hard-process quark (d-b) or gluon,
  // by whether its first mother is a gamma/Z/W/H; kTruthNone otherwise.
  TruthStatus partonStatus(int pdgId, int status, bool isHardProcess, int motherPdgId);

  struct TruthCandidate {
    double eta, phi;
    TruthStatus status;
  };

  // Index of the candidate for a jet at (eta, phi): the nearest boson within dRMax, else the nearest parton within
  // dRMax; -1 if none.
  int truthMatch(double eta, double phi, const std::vector<TruthCandidate>& candidates, double dRMax);

}  // namespace jetsetup

#endif
