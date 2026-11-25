#ifndef SRothman_JetSetup_JetTools_h
#define SRothman_JetSetup_JetTools_h

#include "SRothman/DataFormats/interface/EECJet.h"

#include <cstdint>
#include <optional>
#include <random>
#include <string>
#include <utility>
#include <vector>

// Framework-free jet and constituent selection and systematic variations on srothman::EECJet.
namespace jetsetup {

  // ---- constituent categories ----
  enum Category : std::uint32_t {
    kChargedHadron = 1u << 0,  // charged, |pdgId| not 11 or 13
    kNeutralHadron = 1u << 1,  // neutral, not a photon
    kPhoton = 1u << 2,         // pdgId 22
    kElectron = 1u << 3,       // |pdgId| 11
    kMuon = 1u << 4,           // |pdgId| 13
    kAll = (1u << 5) - 1
  };
  Category category(const srothman::EECParticle& p);
  // Accepts chargedHadron, neutralHadron, photon, electron, muon, all; throws std::invalid_argument otherwise.
  std::uint32_t categoryMask(const std::vector<std::string>& names);

  double pt(const srothman::EECParticle& p);

  // ---- jet selection ----
  struct JetCuts {
    double ptMin = 0;
    double absEtaMax = 1e9;
    std::uint32_t idMask = 0;  // every bit set here must be set in jetIdBits
    std::uint32_t minConstituents = 0;
  };
  bool passes(const srothman::EECJet& j, const JetCuts& c);
  // True if any (eta, phi) is within dR < dRmax of the jet axis.
  bool overlaps(const srothman::EECJet& j, const std::vector<std::pair<double, double>>& etaPhi, double dRmax);
  double deltaR(double eta1, double phi1, double eta2, double phi2);

  // ---- back-to-back selection ----
  struct BackToBackCuts {
    double dPhiMin = 0;
    double asymmetryMax = 1;  // on |pt_jet - pt_V| / (pt_jet + pt_V)
  };
  struct BackToBackVariables {
    double dPhi;        // |delta phi| in [0, pi]
    double asymmetry;   // |pt_jet - pt_V| / (pt_jet + pt_V)
  };
  BackToBackVariables backToBackVariables(double jetPt, double jetPhi, double objPt, double objPhi);
  // Index of the highest-pt jet with vetoed[i] false, if it passes the cuts against the object (objPt, objPhi);
  // when it fails, no lower-pt jet is tried. A jet outside `jets` with pt blockingPt would lead instead when its pt is
  // higher, and then nothing is selected (blockingPt <= 0: none). vetoed must be as long as jets
  // (std::invalid_argument otherwise).
  std::optional<std::size_t> selectBackToBack(const srothman::EECJetCollection& jets,
                                              const std::vector<bool>& vetoed,
                                              double objPt,
                                              double objPhi,
                                              const BackToBackCuts& c,
                                              double blockingPt = 0);
  // ---- extra-jet veto (back-to-back channels) ----
  struct ExtraJetCuts {
    double alphaMax = -1;  // negative: no veto; 0: any jet passing the other cuts vetoes
    double ptMin = 0;      // pt > ptMin
    double absEtaMax = 1e9;
    double dRJet = 0;     // ignore jets with dR < dRJet from the selected jet
    double dRLepton = 0;  // ignore jets with dR < dRLepton from any lepton
  };
  struct Kinematics {
    double pt, eta, phi;
  };
  // True if an `extra` jet with pt > ptMin and |eta| < absEtaMax, at dR >= dRJet from (jetEta, jetPhi) and >= dRLepton
  // from every lepton (eta, phi), has pt >= alphaMax * objPt; always false for alphaMax < 0.
  bool extraJetVeto(const std::vector<Kinematics>& extra,
                    double jetEta,
                    double jetPhi,
                    const std::vector<std::pair<double, double>>& leptons,
                    double objPt,
                    const ExtraJetCuts& c);
  // Highest pt among the `extra` jets that extraJetVeto would consider (same pt, eta, dRJet and dRLepton cuts; alphaMax is
  // ignored); 0 if there is none. extraJetVeto is true exactly when this is > 0 and >= alphaMax * objPt.
  double leadingExtraJetPt(const std::vector<Kinematics>& extra,
                           double jetEta,
                           double jetPhi,
                           const std::vector<std::pair<double, double>>& leptons,
                           const ExtraJetCuts& c);
  // Highest pt among the jets without constituents (MiniAOD jets whose daughters were dropped) that pass the pt, eta
  // and ID cuts of c (not minConstituents) and lie at dR >= vetoDR from every (eta, phi) of vetoEtaPhi; 0 if none.
  double leadingEmptyJetPt(const srothman::EECJetCollection& jets,
                           const JetCuts& c,
                           const std::vector<std::pair<double, double>>& vetoEtaPhi,
                           double vetoDR);

  // ---- event-level (jet-free) particle selection ----
  struct EventParticle {
    double pt, eta, phi;
    int charge;
    int fromPV;  // pat::PackedCandidate::fromPV(); ignored when EventParticleCuts::minFromPV < 0
  };
  struct EventParticleCuts {
    double absEtaMax = 1e9;
    int minFromPV = -1;             // charged particles need fromPV >= minFromPV; negative: no cut
    bool recoilHemisphere = false;  // keep |dphi(particle, boson)| > pi/2 only; nothing without a boson
  };
  // Indices of the kept particles, in input order; excluded[i] removes particle i (excluded must be as long as
  // particles, std::invalid_argument otherwise).
  std::vector<std::size_t> selectEventParticles(const std::vector<EventParticle>& particles,
                                                const std::vector<bool>& excluded,
                                                const EventParticleCuts& c,
                                                std::optional<double> bosonPhi);
  struct PackedKinematics {
    double pt, y, phi;
    int pdgId;
  };
  // pat::PackedGenParticle::pack stores pt as a 16-bit float and the rapidity and phi as int16 (y / 6, phi / 3.2 of
  // the int16 range), so the same particle can differ by about one quantum between collections. A target matches the
  // pool entry with the same pdgId whose pt, y and phi agree within 1.5 quanta (pt: 1.5 * 2^-10 relative, at least
  // 1e-7 GeV for 16-bit subnormals); of several such entries not yet taken by an earlier target the nearest (summed squares of the offsets in
  // those tolerances; the first of equals) is taken; std::nullopt if there is none.
  std::vector<std::optional<std::size_t>> matchPacked(const std::vector<PackedKinematics>& pool,
                                                      const std::vector<PackedKinematics>& targets);
  // True when pack() stores pt as 0 (16-bit float rounding), which also unpacks the rapidity as 0.
  bool packedPtIsZero(double pt);

  // ---- constituent selection ----
  struct ConstituentCuts {
    double ptMin = 0;
    bool chargedOnly = false;
    std::vector<int> keepAbsPdgIds;  // empty: keep all
    std::vector<int> dropAbsPdgIds;
    float minPuppiWeight = 0;
  };
  bool passes(const srothman::EECParticle& p, const ConstituentCuts& c);
  void selectConstituents(srothman::EECJet& j, const ConstituentCuts& c);

  // ---- variations ----
  // Seed from the event id, the source-jet index and a salt; independent of the module, so every
  // variation chain draws the same random numbers for the same jet.
  std::uint64_t seed(std::uint64_t run, std::uint64_t lumi, std::uint64_t event, std::uint64_t jetSrcIdx, std::uint64_t salt);

  // Scales the jet four-momentum (pt and mass) by f; eta and phi are unchanged; f must be >= 0.
  void scaleJet(srothman::EECJet& j, double f);
  // Scales the four-momenta of the constituents in `mask` by f.
  void scaleConstituents(srothman::EECJet& j, std::uint32_t mask, double f);
  // Drops each constituent in `mask` with probability p.
  void dropConstituents(srothman::EECJet& j, std::uint32_t mask, double p, std::mt19937_64& rng);

  // JER hybrid smearing factor (JME recipe): with a matched gen jet, 1 + (sf - 1)(pt - genPt)/pt; otherwise
  // 1 + gauss * resolution * sqrt(max(sf^2 - 1, 0)). Negative factors are clamped to 0.
  // genPt < 0 means unmatched.
  double jerFactor(double pt, double genPt, double sf, double resolution, double gauss);
  // Gen-jet match for JER: dR < R/2 and |pt - genPt| < 3 * resolution * pt.
  bool jerMatch(double dR, double pt, double genPt, double R, double resolution);

}  // namespace jetsetup

#endif
