#include "DataFormats/Candidate/interface/Candidate.h"
#include "DataFormats/Common/interface/View.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "SRothman/DataFormats/interface/EECJet.h"
#include "SRothman/JetSetup/interface/JetTools.h"

#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <vector>

// Extension of the jet table `name` with, for every jet in src and one channel (column suffix `channel`):
//   dPhi<channel>   |delta phi| between the jet and the channel's highest-pt object (jetsetup::backToBackVariables)
//   asym<channel>   |pt_jet - pt_V| / (pt_jet + pt_V)
//   alpha<channel>  pt of the leading extra jet (jetsetup::leadingExtraJetPt) / pt_V; 0 if there is none
// NaN when the channel flag is false or `objects` is empty. The extra-jet veto at alphaMax is alpha > 0 && alpha >= alphaMax.
class EECJetBackToBackVariableTableProducer : public edm::global::EDProducer<> {
public:
  explicit EECJetBackToBackVariableTableProducer(const edm::ParameterSet& cfg)
      : src_(consumes(cfg.getParameter<edm::InputTag>("src"))),
        objects_(consumes(cfg.getParameter<edm::InputTag>("objects"))),
        flag_(consumes(cfg.getParameter<edm::InputTag>("flag"))),
        extraJets_(consumes(cfg.getParameter<edm::InputTag>("extraJets"))),
        leptons_(consumes(cfg.getParameter<edm::InputTag>("vetoObjects"))),
        put_(produces()),
        name_(cfg.getParameter<std::string>("name")),
        channel_(cfg.getParameter<std::string>("channel")) {
    cuts_.ptMin = cfg.getParameter<double>("extraJetPtMin");
    cuts_.absEtaMax = cfg.getParameter<double>("extraJetAbsEtaMax");
    cuts_.dRJet = cfg.getParameter<double>("extraJetDRJet");
    cuts_.dRLepton = cfg.getParameter<double>("extraJetDRLepton");
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("src", edm::InputTag("jetsReco"));
    desc.add<edm::InputTag>("objects", edm::InputTag("ZmumuSel", "boson"))
        ->setComment("the channel's triggering object; the highest-pt candidate is used");
    desc.add<edm::InputTag>("flag", edm::InputTag("Zmumu"))->setComment("the channel's event flag");
    desc.add<edm::InputTag>("extraJets", edm::InputTag("ak4"))->setComment("candidates of the extra-jet variable (AK4 jets)");
    desc.add<edm::InputTag>("vetoObjects", edm::InputTag("leptons"))
        ->setComment("the channel's selected objects; extra jets near them are ignored");
    desc.add<double>("extraJetPtMin", 20.0);
    desc.add<double>("extraJetAbsEtaMax", 2.4);
    desc.add<double>("extraJetDRJet", 1.2);
    desc.add<double>("extraJetDRLepton", 0.4);
    desc.add<std::string>("name", "RecoJet")->setComment("name of the jet table to extend");
    desc.add<std::string>("channel", "Zmumu")->setComment("suffix of the columns");
    descriptions.addWithDefaultLabel(desc);
  }

  void produce(edm::StreamID, edm::Event& event, const edm::EventSetup&) const override {
    const auto& jets = event.get(src_);
    const reco::Candidate* v = nullptr;
    for (const auto& o : event.get(objects_))
      if (!v || o.pt() > v->pt())
        v = &o;
    constexpr float nan = std::numeric_limits<float>::quiet_NaN();
    std::vector<float> dPhi(jets.size(), nan), asym(jets.size(), nan), alpha(jets.size(), nan);
    if (event.get(flag_) && v) {
      std::vector<std::pair<double, double>> leptons;
      for (const auto& l : event.get(leptons_))
        leptons.emplace_back(l.eta(), l.phi());
      std::vector<jetsetup::Kinematics> extra;
      for (const auto& e : event.get(extraJets_))
        extra.push_back({e.pt(), e.eta(), e.phi()});
      for (std::size_t i = 0; i < jets.size(); ++i) {
        const auto b = jetsetup::backToBackVariables(jets[i].pt, jets[i].phi, v->pt(), v->phi());
        dPhi[i] = b.dPhi;
        asym[i] = b.asymmetry;
        alpha[i] = jetsetup::leadingExtraJetPt(extra, jets[i].eta, jets[i].phi, leptons, cuts_) / v->pt();
      }
    }
    auto table = std::make_unique<nanoaod::FlatTable>(jets.size(), name_, false, true);
    table->addColumn<float>("dPhi" + channel_, dPhi, "|delta phi| between the jet and the " + channel_ + " boson");
    table->addColumn<float>("asym" + channel_, asym, "|pt_jet - pt_V| / (pt_jet + pt_V) for the " + channel_ + " boson");
    table->addColumn<float>("alpha" + channel_, alpha,
                            "pt of the leading extra AK4 jet / pt_V for the " + channel_ + " boson, 0 if none");
    event.put(put_, std::move(table));
  }

private:
  const edm::EDGetTokenT<srothman::EECJetCollection> src_;
  const edm::EDGetTokenT<edm::View<reco::Candidate>> objects_;
  const edm::EDGetTokenT<bool> flag_;
  const edm::EDGetTokenT<edm::View<reco::Candidate>> extraJets_, leptons_;
  const edm::EDPutTokenT<nanoaod::FlatTable> put_;
  const std::string name_, channel_;
  jetsetup::ExtraJetCuts cuts_;
};

DEFINE_FWK_MODULE(EECJetBackToBackVariableTableProducer);
