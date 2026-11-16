#include "DataFormats/PatCandidates/interface/Jet.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "correction.h"

#include <string>

// JME Run 3 jet veto map event flag: false if any jet of src (JEC-corrected, with userInt jetId from
// PATJetJECProducer) with pt > ptMin, (jetId & idMask) == idMask and chargedEm + neutralEm fraction < emFractionMax has
// its axis in a vetoed (eta, phi) bin, i.e. map `mapType` of correction `key` is non-zero there.
class JetVetoMapFlagProducer : public edm::global::EDProducer<> {
public:
  explicit JetVetoMapFlagProducer(const edm::ParameterSet& cfg)
      : src_(consumes(cfg.getParameter<edm::InputTag>("src"))),
        put_(produces()),
        map_(correction::CorrectionSet::from_file(cfg.getParameter<std::string>("correctionFile"))
                 ->at(cfg.getParameter<std::string>("key"))),
        mapType_(cfg.getParameter<std::string>("mapType")),
        ptMin_(cfg.getParameter<double>("ptMin")),
        emFractionMax_(cfg.getParameter<double>("emFractionMax")),
        idMask_(cfg.getParameter<unsigned>("idMask")) {}

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("src")->setComment("JEC-corrected AK4 jets with userInt jetId");
    desc.add<std::string>("correctionFile")->setComment("JME jetvetomaps.json.gz");
    desc.add<std::string>("key")->setComment("e.g. Summer22EE_23Sep2023_RunEFG_V1");
    desc.add<std::string>("mapType", "jetvetomap");
    desc.add<double>("ptMin", 15.0);
    desc.add<double>("emFractionMax", 0.9);
    desc.add<unsigned>("idMask", 2)->setComment("jetId bits required (bit 1: tight lepton veto)");
    descriptions.addWithDefaultLabel(desc);
  }

  void produce(edm::StreamID, edm::Event& event, const edm::EventSetup&) const override {
    bool pass = true;
    for (const auto& j : event.get(src_)) {
      if (j.pt() <= ptMin_ || (unsigned(j.userInt("jetId")) & idMask_) != idMask_ ||
          j.chargedEmEnergyFraction() + j.neutralEmEnergyFraction() >= emFractionMax_)
        continue;
      if (map_->evaluate({mapType_, j.eta(), j.phi()}) != 0) {
        pass = false;
        break;
      }
    }
    event.emplace(put_, pass);
  }

private:
  const edm::EDGetTokenT<std::vector<pat::Jet>> src_;
  const edm::EDPutTokenT<bool> put_;
  const correction::Correction::Ref map_;
  const std::string mapType_;
  const double ptMin_, emFractionMax_;
  const unsigned idMask_;
};

DEFINE_FWK_MODULE(JetVetoMapFlagProducer);
