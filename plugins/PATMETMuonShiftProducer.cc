#include "DataFormats/Common/interface/View.h"
#include "DataFormats/PatCandidates/interface/MET.h"
#include "DataFormats/PatCandidates/interface/Muon.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "SRothman/JetSetup/plugins/METUtil.h"

#include <cmath>
#include <vector>

// Propagates a change of the muon momenta to the MET (MUO POG: PF MET with the PF muon pT replaced, e.g. by TuneP):
// MET' = MET + sum over the PF muons of (p_T original - p_T corrected). `original` and `corrected` are the same muons
// in the same order (MuonCorrectionProducer keeps the order); muons that are not PF muons are not in the MET.
class PATMETMuonShiftProducer : public edm::global::EDProducer<> {
public:
  explicit PATMETMuonShiftProducer(const edm::ParameterSet& cfg)
      : met_(consumes(cfg.getParameter<edm::InputTag>("met"))),
        original_(consumes(cfg.getParameter<edm::InputTag>("original"))),
        corrected_(consumes(cfg.getParameter<edm::InputTag>("corrected"))),
        put_(produces()) {}

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("met", edm::InputTag("slimmedMETsPuppi"));
    desc.add<edm::InputTag>("original", edm::InputTag("slimmedMuons"));
    desc.add<edm::InputTag>("corrected", edm::InputTag("correctedMuons"));
    descriptions.addWithDefaultLabel(desc);
  }

  void produce(edm::StreamID, edm::Event& event, const edm::EventSetup&) const override {
    const auto& met = event.get(met_).at(0);
    const auto& orig = event.get(original_);
    const auto& corr = event.get(corrected_);
    if (orig.size() != corr.size())
      throw cms::Exception("PATMETMuonShiftProducer") << orig.size() << " original and " << corr.size() << " corrected muons";
    double px = met.px(), py = met.py();
    for (std::size_t i = 0; i < orig.size(); ++i)
      if (orig[i].isPFMuon()) {
        px += orig[i].px() - corr[i].px();
        py += orig[i].py() - corr[i].py();
      }
    event.emplace(put_, std::vector<pat::MET>{jetsetup::withMETP4(met, px, py)});
  }

private:
  const edm::EDGetTokenT<edm::View<pat::MET>> met_;
  const edm::EDGetTokenT<edm::View<pat::Muon>> original_, corrected_;
  const edm::EDPutTokenT<std::vector<pat::MET>> put_;
};

DEFINE_FWK_MODULE(PATMETMuonShiftProducer);
