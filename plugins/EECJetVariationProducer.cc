#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "SRothman/JetSetup/interface/JetTools.h"

#include <random>

// Applies one constituent variation to every jet (JES and JER act on the pat::Jets: PATJetJERCProducer):
//  none        copy
//  constScale  constituents in `categories` scaled by `scale`
//  constDrop   constituents in `categories` dropped with probability `dropProbability`
// Random numbers are seeded per (event, jet srcIdx, seedSalt).
class EECJetVariationProducer : public edm::global::EDProducer<> {
  enum class Type { None, ConstScale, ConstDrop };

public:
  explicit EECJetVariationProducer(const edm::ParameterSet& cfg)
      : src_(consumes(cfg.getParameter<edm::InputTag>("src"))),
        put_(produces()),
        type_(parseType(cfg.getParameter<std::string>("type"))),
        scale_(cfg.getParameter<double>("scale")),
        dropP_(cfg.getParameter<double>("dropProbability")),
        salt_(cfg.getParameter<unsigned>("seedSalt")) {
    try {
      mask_ = jetsetup::categoryMask(cfg.getParameter<std::vector<std::string>>("categories"));
    } catch (const std::exception& ex) {
      throw cms::Exception("Configuration") << "EECJetVariationProducer: " << ex.what();
    }
    if (type_ != Type::None && mask_ == 0)
      throw cms::Exception("Configuration") << "EECJetVariationProducer: no constituent categories given";
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("src", edm::InputTag("eecJets"));
    desc.add<std::string>("type", "none")->setComment("none, constScale or constDrop");
    desc.add<std::vector<std::string>>("categories", {})
        ->setComment("chargedHadron, neutralHadron, photon, electron, muon, all");
    desc.add<double>("scale", 1.0);
    desc.add<double>("dropProbability", 0.0);
    desc.add<unsigned>("seedSalt", 0);
    descriptions.addWithDefaultLabel(desc);
  }

  void produce(edm::StreamID, edm::Event& event, const edm::EventSetup&) const override {
    auto out = event.get(src_);
    const auto& id = event.id();
    for (auto& j : out) {
      std::mt19937_64 rng(jetsetup::seed(id.run(), id.luminosityBlock(), id.event(), j.srcIdx, salt_));
      switch (type_) {
        case Type::None:
          break;
        case Type::ConstScale:
          jetsetup::scaleConstituents(j, mask_, scale_);
          break;
        case Type::ConstDrop:
          jetsetup::dropConstituents(j, mask_, dropP_, rng);
          break;
      }
    }
    event.emplace(put_, std::move(out));
  }

private:
  static Type parseType(const std::string& t) {
    if (t == "none")
      return Type::None;
    if (t == "constScale")
      return Type::ConstScale;
    if (t == "constDrop")
      return Type::ConstDrop;
    throw cms::Exception("Configuration") << "EECJetVariationProducer: unknown type " << t;
  }

  const edm::EDGetTokenT<srothman::EECJetCollection> src_;
  const edm::EDPutTokenT<srothman::EECJetCollection> put_;
  const Type type_;
  const double scale_, dropP_;
  const unsigned salt_;
  std::uint32_t mask_ = 0;
};

DEFINE_FWK_MODULE(EECJetVariationProducer);
