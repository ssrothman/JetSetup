#include "DataFormats/Common/interface/View.h"
#include "DataFormats/PatCandidates/interface/MET.h"
#include "DataFormats/VertexReco/interface/Vertex.h"
#include "DataFormats/VertexReco/interface/VertexFwd.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "SRothman/JetSetup/plugins/METUtil.h"
#include "correction.h"

#include <cmath>
#include <string>
#include <vector>

// JME MET XY-shift correction (correctionlib `met_xy_corrections`): the MET pt and phi of `met` replaced by the
// corrected ones, as a function of the number of good vertices (the goodVertex flag's cuts). It must follow the Type-1
// correction and match the MET definition (metType, e.g. PuppiMET), the data-taking period (epoch, e.g. 2022EE) and
// data or simulation.
class PATMETXYCorrectionProducer : public edm::global::EDProducer<> {
public:
  explicit PATMETXYCorrectionProducer(const edm::ParameterSet& cfg)
      : met_(consumes(cfg.getParameter<edm::InputTag>("met"))),
        vertices_(consumes(cfg.getParameter<edm::InputTag>("vertices"))),
        put_(produces()),
        ndofMin_(cfg.getParameter<double>("ndofMin")),
        absZMax_(cfg.getParameter<double>("absZMax")),
        rhoMax_(cfg.getParameter<double>("rhoMax")),
        metType_(cfg.getParameter<std::string>("metType")),
        epoch_(cfg.getParameter<std::string>("epoch")),
        dtmc_(cfg.getParameter<bool>("isData") ? "DATA" : "MC"),
        variation_(cfg.getParameter<std::string>("variation")) {
    cset_ = correction::CorrectionSet::from_file(cfg.getParameter<std::string>("correctionFile"));
    corr_ = cset_->at("met_xy_corrections");
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("met", edm::InputTag("slimmedMETsPuppi"));
    desc.add<edm::InputTag>("vertices", edm::InputTag("offlineSlimmedPrimaryVertices"));
    desc.add<std::string>("correctionFile")->setComment("met_xyCorrections_<year>_<period>.json.gz");
    desc.add<std::string>("metType")->setComment("MET or PuppiMET");
    desc.add<std::string>("epoch")->setComment("e.g. 2022 or 2022EE");
    desc.add<bool>("isData");
    desc.add<std::string>("variation")->setComment("nom");
    desc.add<double>("ndofMin");
    desc.add<double>("absZMax");
    desc.add<double>("rhoMax");
    descriptions.addWithDefaultLabel(desc);
  }

  void produce(edm::StreamID, edm::Event& event, const edm::EventSetup&) const override {
    const auto& met = event.get(met_).at(0);
    double npv = 0;
    for (const auto& v : event.get(vertices_))
      if (!v.isFake() && v.ndof() > ndofMin_ && std::abs(v.z()) <= absZMax_ && v.position().Rho() <= rhoMax_)
        ++npv;
    auto eval = [&](const std::string& what) {
      return corr_->evaluate({what, metType_, epoch_, dtmc_, variation_, met.pt(), met.phi(), npv});
    };
    const double pt = eval("pt"), phi = eval("phi");
    event.emplace(put_, std::vector<pat::MET>{jetsetup::withMETP4(met, pt * std::cos(phi), pt * std::sin(phi))});
  }

private:
  const edm::EDGetTokenT<edm::View<pat::MET>> met_;
  const edm::EDGetTokenT<reco::VertexCollection> vertices_;
  const edm::EDPutTokenT<std::vector<pat::MET>> put_;
  const double ndofMin_, absZMax_, rhoMax_;
  const std::string metType_, epoch_, dtmc_, variation_;
  std::unique_ptr<correction::CorrectionSet> cset_;
  correction::Correction::Ref corr_;
};

DEFINE_FWK_MODULE(PATMETXYCorrectionProducer);
