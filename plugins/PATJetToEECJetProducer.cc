#include "DataFormats/PatCandidates/interface/Jet.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/stream/EDProducer.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "SRothman/JetSetup/plugins/ConstituentFill.h"
#include "SRothman/JetSetup/plugins/JetId.h"

#include <memory>
#include <optional>

// pat::Jet -> EECJet. Constituents are the jet daughters, optionally scaled by their PUPPI weight.
// A jet above ptMin without daughters (MiniAOD drops them below its own pt 170) is kept without constituents, with a
// warning, if allowNoDaughters; otherwise it is an error.
// jetIdBits: JetId(jetIdFile, jetIdType) bits, or only kNoPFSpecific for a jet without PF specific (0 if jetIdFile is
// empty).
class PATJetToEECJetProducer : public edm::stream::EDProducer<> {
public:
  explicit PATJetToEECJetProducer(const edm::ParameterSet& cfg)
      : src_(consumes(cfg.getParameter<edm::InputTag>("src"))),
        put_(produces()),
        applyPuppi_(cfg.getParameter<bool>("applyPuppiWeights")),
        ptMin_(cfg.getParameter<double>("ptMin")),
        allowNoDaughters_(cfg.getParameter<bool>("allowNoDaughters")),
        jetId_(cfg.getParameter<std::string>("jetIdFile"), cfg.getParameter<std::string>("jetIdType")) {
    const auto vm = cfg.getParameter<edm::InputTag>("puppiValueMap");
    if (!vm.label().empty())
      vmToken_ = consumes(vm);
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("src", edm::InputTag("slimmedJetsAK8"));
    desc.add<bool>("applyPuppiWeights", true);
    desc.add<edm::InputTag>("puppiValueMap", edm::InputTag(""))
        ->setComment("empty: use pat::PackedCandidate::puppiWeight()");
    desc.add<std::string>("jetIdFile", "")->setComment("JME jetid.json.gz; empty: no jet ID bits");
    desc.add<std::string>("jetIdType", "AK8PUPPI")->setComment("correction key prefix, e.g. AK8PUPPI");
    desc.add<double>("ptMin", 0.0)->setComment("pt threshold (after any JEC and JER of src) applied before conversion");
    desc.add<bool>("allowNoDaughters", false)
        ->setComment("keep a jet without daughters, without constituents and with a warning; false: error");
    descriptions.addWithDefaultLabel(desc);
  }

  void produce(edm::Event& event, const edm::EventSetup&) override {
    const auto& jets = event.get(src_);
    const edm::ValueMap<float>* vm = vmToken_ ? &event.get(*vmToken_) : nullptr;
    srothman::EECJetCollection out;
    for (std::size_t i = 0; i < jets.size(); ++i) {
      const auto& jet = jets[i];
      if (jet.pt() < ptMin_)
        continue;
      srothman::EECJet j;
      j.pt = jet.pt();
      j.eta = jet.eta();
      j.phi = jet.phi();
      j.mass = jet.mass();
      // Level 0, not "Uncorrected": PATJetJERCProducer inserts levels below it, so only level 0 stays the raw jet.
      j.rawPt = jet.jecSetsAvailable() ? jet.correctedP4(0).pt() : jet.pt();
      if (jet.hasUserFloat("jerFactor"))
        j.jerFactor = jet.userFloat("jerFactor");
      j.srcIdx = i;
      j.jetIdBits = jetId_.bits(jet);
      if (jet.numberOfDaughters() == 0) {
        if (!allowNoDaughters_)
          throw cms::Exception("JetSetup") << "PATJetToEECJetProducer: jet " << i << " (pt " << jet.pt()
                                           << ") has no daughters in the input; raise ptMin above the MiniAOD "
                                              "dropDaughters threshold (slimmedJetsAK8: pt < 170) or recluster";
        edm::LogWarning("JetSetup") << "PATJetToEECJetProducer: jet " << i << " (pt " << jet.pt() << ", eta "
                                    << jet.eta() << ") has no daughters; kept without constituents";
      }
      for (const auto& c : jet.daughterPtrVector()) {
        const float w = applyPuppi_ ? jetsetup::puppiWeight(c, vm) : 1.0f;
        jetsetup::appendConstituent(j, *c, w, c.key());
      }
      out.push_back(std::move(j));
    }
    event.emplace(put_, std::move(out));
  }

private:
  const edm::EDGetTokenT<edm::View<pat::Jet>> src_;
  const edm::EDPutTokenT<srothman::EECJetCollection> put_;
  std::optional<edm::EDGetTokenT<edm::ValueMap<float>>> vmToken_;
  const bool applyPuppi_;
  const double ptMin_;
  const bool allowNoDaughters_;
  const jetsetup::JetId jetId_;
};

DEFINE_FWK_MODULE(PATJetToEECJetProducer);
