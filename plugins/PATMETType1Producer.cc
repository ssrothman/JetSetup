#include "DataFormats/Common/interface/View.h"
#include "DataFormats/PatCandidates/interface/Jet.h"
#include "DataFormats/PatCandidates/interface/MET.h"
#include "DataFormats/PatCandidates/interface/Muon.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "SRothman/JetSetup/interface/METTools.h"
#include "SRothman/JetSetup/plugins/METUtil.h"
#include "correction.h"

#include <algorithm>
#include <cmath>
#include <optional>
#include <set>
#include <string>
#include <vector>

// Type-1 MET: the raw MET of `met` minus the sum over `jets` of (p_T full - p_T L1) (jetsetup::type1Shift), each jet
// taken without its muon daughters: those whose packed muon flags say isGlobalMuon or isStandAloneMuon, or that are the
// source candidate of a `muons` muon with isGlobalMuon or isStandAloneMuon (the packed flags are unset for some of
// them, which production subtracts). The default p4 of the output is the result; its Raw and Type1 levels stay as
// in `met`.
// jecSource correctionlib: the L1 factor (l1Key) and the full factor (the compound key) are evaluated on the muon-subtracted
//   raw jet (JetA, JetEta, JetPt, Rho, run); the jets are expected to carry the JER factor in userFloat jerFactor
//   (PATJetJERCProducer) if applyJER.
// jecSource stored: the production factors stored in the jets ("L1FastJet" if available and the last level), for
//   closure tests against the MiniAOD Type-1 MET.
// The raw jet is correctedP4(0). Jets without PF specific are not cut on their EM fraction.
class PATMETType1Producer : public edm::global::EDProducer<> {
public:
  explicit PATMETType1Producer(const edm::ParameterSet& cfg)
      : met_(consumes(cfg.getParameter<edm::InputTag>("met"))),
        jets_(consumes(cfg.getParameter<edm::InputTag>("jets"))),
        muons_(consumes(cfg.getParameter<edm::InputTag>("muons"))),
        put_(produces()),
        stored_(parseSource(cfg.getParameter<std::string>("jecSource"))),
        applyJER_(cfg.getParameter<bool>("applyJER")) {
    cuts_.ptMin = cfg.getParameter<double>("ptMin");
    cuts_.absEtaMax = cfg.getParameter<double>("absEtaMax");
    cuts_.emFractionMax = cfg.getParameter<double>("emFractionMax");
    if (!stored_) {
      rho_ = consumes<double>(cfg.getParameter<edm::InputTag>("rho"));
      auto cset = correction::CorrectionSet::from_file(cfg.getParameter<std::string>("correctionFile"));
      l1_ = cset->at(cfg.getParameter<std::string>("l1Key"));
      full_ = cset->compound().at(cfg.getParameter<std::string>("key"));
      for (const auto& in : (*full_)->inputs())
        if (in.name() != "JetA" && in.name() != "JetEta" && in.name() != "JetPt" && in.name() != "Rho" &&
            in.name() != "run")
          throw cms::Exception("Configuration") << "PATMETType1Producer: unsupported JEC input " << in.name();
    }
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("met", edm::InputTag("slimmedMETsPuppi"));
    desc.add<edm::InputTag>("jets", edm::InputTag("slimmedJetsPuppi"));
    desc.add<edm::InputTag>("muons", edm::InputTag("slimmedMuons"))->setComment("the muons whose flags select the daughters to subtract");
    desc.add<edm::InputTag>("rho", edm::InputTag("fixedGridRhoFastjetAll"));
    desc.add<std::string>("jecSource")->setComment("correctionlib | stored (production factors, closure tests)");
    desc.add<std::string>("correctionFile")->setComment("correctionlib: jet_jerc.json.gz");
    desc.add<std::string>("l1Key")->setComment("correctionlib: L1FastJet correction, e.g. ..._MC_L1FastJet_AK4PFPuppi");
    desc.add<std::string>("key")->setComment("correctionlib: compound correction, e.g. ..._MC_L1L2L3Res_AK4PFPuppi");
    desc.add<bool>("applyJER")->setComment("multiply by the jets' userFloat jerFactor (MC)");
    desc.add<double>("ptMin")->setComment("minimum corrected jet pt (GeV)");
    desc.add<double>("absEtaMax");
    desc.add<double>("emFractionMax")->setComment("maximum chEmEF + neEmEF");
    descriptions.addWithDefaultLabel(desc);
  }

  void produce(edm::StreamID, edm::Event& event, const edm::EventSetup&) const override {
    const auto& met = event.get(met_).at(0);
    const auto& jets = event.get(jets_);
    const double rho = stored_ ? 0.0 : event.get(*rho_);
    std::set<std::pair<edm::ProductID, unsigned>> muonCands;
    for (const auto& mu : event.get(muons_))
      if (mu.isGlobalMuon() || mu.isStandAloneMuon())
        for (std::size_t i = 0; i < mu.numberOfSourceCandidatePtrs(); ++i)
          muonCands.insert({mu.sourceCandidatePtr(i).id(), mu.sourceCandidatePtr(i).key()});
    std::vector<jetsetup::Type1Jet> in;
    for (const auto& j : jets) {
      reco::Candidate::LorentzVector raw = j.jecSetsAvailable() ? j.correctedP4(0) : j.p4();
      for (const auto& d : j.daughterPtrVector())
        if (d->isGlobalMuon() || d->isStandAloneMuon() || muonCands.count({d.id(), d.key()}))
          raw -= d->p4();
      if (raw.pt() <= 0)
        continue;
      jetsetup::Type1Jet t;
      t.pt = raw.pt();
      t.eta = raw.eta();
      t.phi = raw.phi();
      if (stored_) {
        const auto& levels = j.availableJECLevels();
        // pat::Jet::jecFactor(level) is the factor from that level to the Uncorrected one, which is the raw factor.
        const double unc = j.jecFactor("Uncorrected");
        t.l1Factor = std::find(levels.begin(), levels.end(), "L1FastJet") != levels.end() ? j.jecFactor("L1FastJet") / unc : 1.0;
        t.fullFactor = j.jecFactor(levels.back()) / unc;
      } else {
        std::vector<correction::Variable::Type> l1Args, args;
        for (const auto& v : (*l1_)->inputs())
          l1Args.emplace_back(jecInput(v.name(), j, raw, rho, event));
        for (const auto& v : (*full_)->inputs())
          args.emplace_back(jecInput(v.name(), j, raw, rho, event));
        t.l1Factor = (*l1_)->evaluate(l1Args);
        t.fullFactor = (*full_)->evaluate(args);
      }
      if (applyJER_ && j.hasUserFloat("jerFactor"))
        t.smear = j.userFloat("jerFactor");
      t.emFraction = j.isPFJet() ? j.chargedEmEnergyFraction() + j.neutralEmEnergyFraction() : 0.0;
      in.push_back(t);
    }
    const auto [dpx, dpy] = jetsetup::type1Shift(in, cuts_);
    const double px = met.uncorPx() - dpx, py = met.uncorPy() - dpy;
    event.emplace(put_, std::vector<pat::MET>{jetsetup::withMETP4(met, px, py)});
  }

private:
  static bool parseSource(const std::string& s) {
    if (s == "stored")
      return true;
    if (s == "correctionlib")
      return false;
    throw cms::Exception("Configuration") << "PATMETType1Producer: jecSource must be correctionlib or stored";
  }

  static double jecInput(const std::string& n, const pat::Jet& j, const reco::Candidate::LorentzVector& raw, double rho,
                         const edm::Event& event) {
    if (n == "run")
      return event.id().run();
    return n == "JetA" ? j.jetArea() : n == "JetEta" ? raw.eta() : n == "JetPt" ? raw.pt() : rho;
  }

  const edm::EDGetTokenT<edm::View<pat::MET>> met_;
  const edm::EDGetTokenT<edm::View<pat::Jet>> jets_;
  const edm::EDGetTokenT<edm::View<pat::Muon>> muons_;
  const edm::EDPutTokenT<std::vector<pat::MET>> put_;
  const bool stored_, applyJER_;
  jetsetup::Type1Cuts cuts_;
  std::optional<edm::EDGetTokenT<double>> rho_;
  std::optional<correction::Correction::Ref> l1_;
  std::optional<correction::CompoundCorrection::Ref> full_;
};

DEFINE_FWK_MODULE(PATMETType1Producer);
