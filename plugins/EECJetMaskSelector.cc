#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "SRothman/DataFormats/interface/EECJet.h"

#include <string>
#include <vector>

// Keeps the jets of src flagged in any of `masks` (std::vector<bool> aligned with src). Per channel (channels[k] for
// masks[k]) also a std::vector<bool>, instance = the channel name, aligned with the kept jets.
class EECJetMaskSelector : public edm::global::EDProducer<> {
public:
  explicit EECJetMaskSelector(const edm::ParameterSet& cfg)
      : src_(consumes(cfg.getParameter<edm::InputTag>("src"))),
        channels_(cfg.getParameter<std::vector<std::string>>("channels")),
        put_(produces()) {
    const auto masks = cfg.getParameter<std::vector<edm::InputTag>>("masks");
    if (masks.size() != channels_.size())
      throw cms::Exception("Configuration")
          << "EECJetMaskSelector: " << channels_.size() << " channels but " << masks.size() << " masks";
    for (std::size_t k = 0; k < masks.size(); ++k) {
      masks_.push_back(consumes<std::vector<bool>>(masks[k]));
      flagPuts_.push_back(produces<std::vector<bool>>(channels_[k]));
    }
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("src", edm::InputTag("jetsReco"));
    desc.add<std::vector<edm::InputTag>>("masks", {});
    desc.add<std::vector<std::string>>("channels", {});
    descriptions.addWithDefaultLabel(desc);
  }

  void produce(edm::StreamID, edm::Event& event, const edm::EventSetup&) const override {
    const auto& jets = event.get(src_);
    std::vector<const std::vector<bool>*> masks;
    for (const auto& t : masks_) {
      masks.push_back(&event.get(t));
      if (masks.back()->size() != jets.size())
        throw cms::Exception("LogicError")
            << "EECJetMaskSelector: mask of " << masks.back()->size() << " for " << jets.size() << " jets";
    }
    srothman::EECJetCollection out;
    std::vector<std::vector<bool>> flags(masks.size());
    for (std::size_t i = 0; i < jets.size(); ++i) {
      bool keep = false;
      for (const auto* m : masks)
        keep |= (*m)[i];
      if (!keep)
        continue;
      out.push_back(jets[i]);
      for (std::size_t k = 0; k < masks.size(); ++k)
        flags[k].push_back((*masks[k])[i]);
    }
    event.emplace(put_, std::move(out));
    for (std::size_t k = 0; k < masks.size(); ++k)
      event.emplace(flagPuts_[k], std::move(flags[k]));
  }

private:
  const edm::EDGetTokenT<srothman::EECJetCollection> src_;
  const std::vector<std::string> channels_;
  const edm::EDPutTokenT<srothman::EECJetCollection> put_;
  std::vector<edm::EDGetTokenT<std::vector<bool>>> masks_;
  std::vector<edm::EDPutTokenT<std::vector<bool>>> flagPuts_;
};

DEFINE_FWK_MODULE(EECJetMaskSelector);
