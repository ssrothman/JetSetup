#include "DataFormats/Candidate/interface/Candidate.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "SRothman/JetSetup/interface/JetTools.h"

#include <algorithm>
#include <vector>

// One channel's back-to-back requirement (jetsetup::selectBackToBack) against the highest-pt candidate in `objects`.
// Products: bool = channel flag AND a jet selected; std::vector<bool> "jets", aligned with src, true for that jet.
class BackToBackSelector : public edm::global::EDProducer<> {
public:
  explicit BackToBackSelector(const edm::ParameterSet& cfg)
      : src_(consumes(cfg.getParameter<edm::InputTag>("src"))),
        vetoed_(consumes(cfg.getParameter<edm::InputTag>("vetoFlags"))),
        objects_(consumes(cfg.getParameter<edm::InputTag>("objects"))),
        flag_(consumes(cfg.getParameter<edm::InputTag>("flag"))),
        passPut_(produces()),
        jetsPut_(produces("jets")) {
    cuts_.dPhiMin = cfg.getParameter<double>("dPhiMin");
    cuts_.asymmetryMax = cfg.getParameter<double>("asymmetryMax");
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("src", edm::InputTag("jetsReco"));
    desc.add<edm::InputTag>("vetoFlags", edm::InputTag("jetsRecoOverlap", "Zmumu"))
        ->setComment("std::vector<bool> aligned with src: jets the channel ignores");
    desc.add<edm::InputTag>("objects", edm::InputTag("ZmumuSel", "boson"))
        ->setComment("the channel's triggering object; the highest-pt candidate is used");
    desc.add<edm::InputTag>("flag", edm::InputTag("Zmumu"))->setComment("the channel's event flag");
    desc.add<double>("dPhiMin", 2.8);
    desc.add<double>("asymmetryMax", 0.3);
    descriptions.addWithDefaultLabel(desc);
  }

  void produce(edm::StreamID, edm::Event& event, const edm::EventSetup&) const override {
    const auto& jets = event.get(src_);
    std::vector<bool> selected(jets.size(), false);
    const reco::Candidate* v = nullptr;
    for (const auto& o : event.get(objects_))
      if (!v || o.pt() > v->pt())
        v = &o;
    if (event.get(flag_) && v) {
      if (const auto i = jetsetup::selectBackToBack(jets, event.get(vetoed_), v->pt(), v->phi(), cuts_))
        selected[*i] = true;
    }
    const bool pass = std::find(selected.begin(), selected.end(), true) != selected.end();
    event.emplace(passPut_, pass);
    event.emplace(jetsPut_, std::move(selected));
  }

private:
  const edm::EDGetTokenT<srothman::EECJetCollection> src_;
  const edm::EDGetTokenT<std::vector<bool>> vetoed_;
  const edm::EDGetTokenT<edm::View<reco::Candidate>> objects_;
  const edm::EDGetTokenT<bool> flag_;
  const edm::EDPutTokenT<bool> passPut_;
  const edm::EDPutTokenT<std::vector<bool>> jetsPut_;
  jetsetup::BackToBackCuts cuts_;
};

DEFINE_FWK_MODULE(BackToBackSelector);
