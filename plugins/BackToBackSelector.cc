#include "DataFormats/Candidate/interface/Candidate.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "SRothman/JetSetup/interface/JetTools.h"

#include <algorithm>
#include <optional>
#include <vector>

// One channel's back-to-back requirement (jetsetup::selectBackToBack) against the highest-pt candidate in `objects`.
// If `emptyJets` is set, a jet of that collection without constituents (daughters dropped in MiniAOD) passing the
// pt, eta and ID cuts and farther than vetoDR from every `vetoObjects` candidate blocks the selection when it would
// lead (jetsetup::leadingEmptyJetPt).
// Products: bool = channel flag AND a jet selected; std::vector<bool> "jets", aligned with src, true for that jet.
class BackToBackSelector : public edm::global::EDProducer<> {
public:
  explicit BackToBackSelector(const edm::ParameterSet& cfg)
      : src_(consumes(cfg.getParameter<edm::InputTag>("src"))),
        vetoed_(consumes(cfg.getParameter<edm::InputTag>("vetoFlags"))),
        objects_(consumes(cfg.getParameter<edm::InputTag>("objects"))),
        flag_(consumes(cfg.getParameter<edm::InputTag>("flag"))),
        passPut_(produces()),
        jetsPut_(produces("jets")),
        vetoDR_(cfg.getParameter<double>("vetoDR")) {
    cuts_.dPhiMin = cfg.getParameter<double>("dPhiMin");
    cuts_.asymmetryMax = cfg.getParameter<double>("asymmetryMax");
    const auto empty = cfg.getParameter<edm::InputTag>("emptyJets");
    if (!empty.label().empty()) {
      emptyJets_ = consumes(empty);
      vetoObjects_ = consumes(cfg.getParameter<edm::InputTag>("vetoObjects"));
      jetCuts_.ptMin = cfg.getParameter<double>("ptMin");
      jetCuts_.absEtaMax = cfg.getParameter<double>("absEtaMax");
      jetCuts_.idMask = cfg.getParameter<unsigned>("idMask");
    }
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
    desc.add<edm::InputTag>("emptyJets", edm::InputTag(""))
        ->setComment("jets before the jet selection (translator output); empty: no blocking by jets without constituents");
    desc.add<edm::InputTag>("vetoObjects", edm::InputTag(""))->setComment("the channel's selected objects (jet cleaning)");
    desc.add<double>("vetoDR", 0.8);
    desc.add<double>("ptMin", 0.0)->setComment("jet cuts applied to emptyJets");
    desc.add<double>("absEtaMax", 1e9);
    desc.add<unsigned>("idMask", 0);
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
      double blocking = 0;
      if (emptyJets_) {
        std::vector<std::pair<double, double>> veto;
        for (const auto& o : event.get(*vetoObjects_))
          veto.emplace_back(o.eta(), o.phi());
        blocking = jetsetup::leadingEmptyJetPt(event.get(*emptyJets_), jetCuts_, veto, vetoDR_);
      }
      if (const auto i = jetsetup::selectBackToBack(jets, event.get(vetoed_), v->pt(), v->phi(), cuts_, blocking))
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
  const double vetoDR_;
  std::optional<edm::EDGetTokenT<srothman::EECJetCollection>> emptyJets_;
  std::optional<edm::EDGetTokenT<edm::View<reco::Candidate>>> vetoObjects_;
  jetsetup::BackToBackCuts cuts_;
  jetsetup::JetCuts jetCuts_;
};

DEFINE_FWK_MODULE(BackToBackSelector);
