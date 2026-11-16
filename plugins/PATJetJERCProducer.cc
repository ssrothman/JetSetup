#include "DataFormats/Candidate/interface/Candidate.h"
#include "DataFormats/PatCandidates/interface/Jet.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "SRothman/JetSetup/interface/JetTools.h"

#include "correction.h"

#include <algorithm>
#include <random>

// Copies of the pat::Jets with one JES or JER step applied to the four-momentum, in source order:
//  jes  p4 *= 1 +- Total uncertainty (direction up | down)
//  jer  hybrid JER smearing (direction nominal | up | down), MC only; the up/down scale factor is
//       SF * (1 +- SFUncertainty), as in cms-cat nanoAOD-tools-modules jetCorr.py
// pat::Jet::scaleEnergy inserts a correction level, so correctedP4(0) and the energy fractions still refer to the raw
// jet. userFloat jerFactor is the product of the JER factors applied so far. Random numbers are seeded per (event,
// userInt srcIdx or else the position, seedSalt), as for the EEC-level variations.
class PATJetJERCProducer : public edm::global::EDProducer<> {
public:
  explicit PATJetJERCProducer(const edm::ParameterSet& cfg)
      : src_(consumes(cfg.getParameter<edm::InputTag>("src"))),
        put_(produces()),
        isJES_(parseType(cfg.getParameter<std::string>("type"))),
        direction_(cfg.getParameter<std::string>("direction")),
        jetR_(cfg.getParameter<double>("jetR")),
        salt_(cfg.getParameter<unsigned>("seedSalt")) {
    const auto cset = correction::CorrectionSet::from_file(cfg.getParameter<std::string>("correctionFile"));
    if (isJES_) {
      if (direction_ != "up" && direction_ != "down")
        throw cms::Exception("Configuration") << "PATJetJERCProducer: jes direction must be up or down";
      jes_ = cset->at(cfg.getParameter<std::string>("jesKey"));
    } else {
      if (direction_ != "nominal" && direction_ != "up" && direction_ != "down")
        throw cms::Exception("Configuration") << "PATJetJERCProducer: jer direction must be nominal, up or down";
      jerSF_ = cset->at(cfg.getParameter<std::string>("jerScaleFactorKey"));
      jerSFUnc_ = cset->at(cfg.getParameter<std::string>("jerScaleFactorUncertaintyKey"));
      jerRes_ = cset->at(cfg.getParameter<std::string>("jerResolutionKey"));
      rho_ = consumes(cfg.getParameter<edm::InputTag>("rho"));
      genJets_ = consumes(cfg.getParameter<edm::InputTag>("genJets"));
    }
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("src", edm::InputTag("slimmedJetsAK8"));
    desc.add<std::string>("type", "jer")->setComment("jes or jer");
    desc.add<std::string>("direction", "nominal")->setComment("jes: up | down; jer: nominal | up | down");
    desc.add<std::string>("correctionFile",
                          "/cvmfs/cms-griddata.cern.ch/cat/metadata/JME/Run3-22EFGSep23-Summer22EE-NanoAODv12/"
                          "latest/fatJet_jerc.json.gz");
    desc.add<std::string>("jesKey", "Summer22EE_22Sep2023_V4_MC_Total_AK8PFPuppi");
    desc.add<std::string>("jerScaleFactorKey", "Summer22EE_22Sep2023_JRV2_MC_ScaleFactor_AK8PFPuppi");
    desc.add<std::string>("jerScaleFactorUncertaintyKey", "Summer22EE_22Sep2023_JRV2_MC_SFUncertainty_AK8PFPuppi");
    desc.add<std::string>("jerResolutionKey", "Summer22EE_22Sep2023_JRV2_MC_PtResolution_AK8PFPuppi");
    desc.add<edm::InputTag>("rho", edm::InputTag("fixedGridRhoFastjetAll"));
    desc.add<edm::InputTag>("genJets", edm::InputTag("slimmedGenJetsAK8"));
    desc.add<double>("jetR", 0.8)->setComment("jet radius for the JER gen-jet match");
    desc.add<unsigned>("seedSalt", 0);
    descriptions.addWithDefaultLabel(desc);
  }

  void produce(edm::StreamID, edm::Event& event, const edm::EventSetup&) const override {
    const auto& jets = event.get(src_);
    const auto& id = event.id();
    double rho = 0;
    std::vector<std::pair<double, std::array<double, 2>>> gen;  // (pt, (eta, phi))
    if (!isJES_) {
      rho = event.get(rho_);
      for (const auto& g : event.get(genJets_))
        gen.push_back({g.pt(), {{g.eta(), g.phi()}}});
    }
    auto out = std::make_unique<std::vector<pat::Jet>>();
    out->reserve(jets.size());
    for (std::size_t i = 0; i < jets.size(); ++i) {
      pat::Jet j(jets[i]);
      const double pt = j.pt(), eta = j.eta();
      double f;
      if (isJES_) {
        const double u = jes_->evaluate({eta, pt});
        f = direction_ == "up" ? 1 + u : 1 - u;
      } else {
        double sf = jerSF_->evaluate({eta, pt});
        if (direction_ != "nominal")
          sf *= 1 + (direction_ == "up" ? 1 : -1) * jerSFUnc_->evaluate({eta, pt});
        const double res = jerRes_->evaluate({eta, pt, rho});
        double genPt = -1, best = 1e9;
        for (const auto& [gpt, ep] : gen) {
          const double dR = jetsetup::deltaR(eta, j.phi(), ep[0], ep[1]);
          if (dR < best && jetsetup::jerMatch(dR, pt, gpt, jetR_, res)) {
            best = dR;
            genPt = gpt;
          }
        }
        const std::uint64_t srcIdx = j.hasUserInt("srcIdx") ? j.userInt("srcIdx") : i;
        std::mt19937_64 rng(jetsetup::seed(id.run(), id.luminosityBlock(), id.event(), srcIdx, salt_));
        std::normal_distribution<double> gauss(0.0, 1.0);
        f = jetsetup::jerFactor(pt, genPt, sf, res, gauss(rng));
      }
      // scaleEnergy divides the inserted level by f; the floor is SmearedJetProducerT's MIN_JET_ENERGY.
      f = std::max(f, kMinEnergy / j.energy());
      j.scaleEnergy(f, isJES_ ? "Unshifted" : "Unsmeared");
      if (!isJES_)
        j.addUserFloat("jerFactor", f * (j.hasUserFloat("jerFactor") ? j.userFloat("jerFactor") : 1.0f), true);
      out->push_back(std::move(j));
    }
    event.put(put_, std::move(out));
  }

private:
  static constexpr double kMinEnergy = 1e-2;

  static bool parseType(const std::string& t) {
    if (t == "jes")
      return true;
    if (t == "jer")
      return false;
    throw cms::Exception("Configuration") << "PATJetJERCProducer: type must be jes or jer, not " << t;
  }

  const edm::EDGetTokenT<edm::View<pat::Jet>> src_;
  const edm::EDPutTokenT<std::vector<pat::Jet>> put_;
  const bool isJES_;
  const std::string direction_;
  const double jetR_;
  const unsigned salt_;
  correction::Correction::Ref jes_, jerSF_, jerSFUnc_, jerRes_;
  edm::EDGetTokenT<double> rho_;
  edm::EDGetTokenT<edm::View<reco::Candidate>> genJets_;
};

DEFINE_FWK_MODULE(PATJetJERCProducer);
