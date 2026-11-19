#include "DataFormats/Candidate/interface/Candidate.h"
#include "DataFormats/Common/interface/View.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "DataFormats/PatCandidates/interface/PackedCandidate.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "FWCore/Utilities/interface/transform.h"
#include "SRothman/DataFormats/interface/EECJet.h"

#include <cmath>
#include <limits>
#include <vector>

// Extension of "<name>Constituents" (EECJetTableProducer, same row order: jets, then their constituents) with the
// pat::PackedCandidate vertex association, impact parameters and PUPPI weights, for offline cut studies. srcIdx indexes
// the concatenation of the candidates collections, in order (EventEECJetProducer src, then extraSrcs); `source` says
// which collection.
// Impact parameters are NaN for neutral candidates, and their errors NaN without track details.
class EECConstituentPackedTableProducer : public edm::global::EDProducer<> {
public:
  explicit EECConstituentPackedTableProducer(const edm::ParameterSet& cfg)
      : jets_(consumes(cfg.getParameter<edm::InputTag>("jets"))),
        cands_(edm::vector_transform(cfg.getParameter<std::vector<edm::InputTag>>("candidates"),
                                     [this](const edm::InputTag& t) { return consumes<std::vector<pat::PackedCandidate>>(t); })),
        put_(produces()),
        name_(cfg.getParameter<std::string>("name")),
        precision_(cfg.getParameter<int>("precision")) {}

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("jets", edm::InputTag(""));
    desc.add<std::vector<edm::InputTag>>("candidates", {edm::InputTag("packedPFCandidates")});
    desc.add<std::string>("name", "")->setComment("the jet table name; the extended table is <name>Constituents");
    desc.add<int>("precision", -1);
    descriptions.addWithDefaultLabel(desc);
  }

  void produce(edm::StreamID, edm::Event& event, const edm::EventSetup&) const override {
    const auto& jets = event.get(jets_);
    std::vector<const pat::PackedCandidate*> cands;
    std::vector<std::uint8_t> sourceOf;
    for (std::size_t h = 0; h < cands_.size(); ++h)
      for (const auto& c : event.get(cands_[h])) {
        cands.push_back(&c);
        sourceOf.push_back(h);
      }
    const float nan = std::numeric_limits<float>::quiet_NaN();
    std::vector<std::uint8_t> fromPV, quality, source;
    std::vector<float> dz, dxy, dzErr, dxyErr, puppi, puppiNoLep;
    for (const auto& j : jets)
      for (const auto& c : j.constituents) {
        if (c.srcIdx >= cands.size())
          throw cms::Exception("EECConstituentPackedTableProducer") << "srcIdx " << c.srcIdx << " out of range";
        const auto& p = *cands[c.srcIdx];
        source.push_back(sourceOf[c.srcIdx]);
        const bool charged = p.charge() != 0;
        fromPV.push_back(p.fromPV());
        quality.push_back(p.pvAssociationQuality());
        dz.push_back(charged ? p.dz() : nan);
        dxy.push_back(charged ? p.dxy() : nan);
        dzErr.push_back(charged && p.hasTrackDetails() ? p.dzError() : nan);
        dxyErr.push_back(charged && p.hasTrackDetails() ? p.dxyError() : nan);
        puppi.push_back(p.puppiWeight());
        puppiNoLep.push_back(p.puppiWeightNoLep());
      }
    auto t = std::make_unique<nanoaod::FlatTable>(fromPV.size(), name_ + "Constituents", false, true);
    t->addColumn<std::uint8_t>("source", source, "index of the candidates collection (0: src, then extraSrcs)");
    t->addColumn<std::uint8_t>("fromPV", fromPV, "pat::PackedCandidate::fromPV() (0 NoPV, 1 PVLoose, 2 PVTight, 3 PVUsedInFit)");
    t->addColumn<std::uint8_t>("pvAssociationQuality", quality, "pat::PackedCandidate::pvAssociationQuality()");
    t->addColumn<float>("dz", dz, "dz to the associated vertex (cm); NaN if neutral", precision_);
    t->addColumn<float>("dxy", dxy, "dxy to the associated vertex (cm); NaN if neutral", precision_);
    t->addColumn<float>("dzError", dzErr, "dz uncertainty (cm); NaN without track details", precision_);
    t->addColumn<float>("dxyError", dxyErr, "dxy uncertainty (cm); NaN without track details", precision_);
    t->addColumn<float>("puppiWeightRaw", puppi, "packed PUPPI weight (whether or not it was applied)", precision_);
    t->addColumn<float>("puppiWeightNoLep", puppiNoLep, "packed PUPPI weight without leptons", precision_);
    event.put(put_, std::move(t));
  }

private:
  const edm::EDGetTokenT<srothman::EECJetCollection> jets_;
  const std::vector<edm::EDGetTokenT<std::vector<pat::PackedCandidate>>> cands_;
  const edm::EDPutTokenT<nanoaod::FlatTable> put_;
  const std::string name_;
  const int precision_;
};

DEFINE_FWK_MODULE(EECConstituentPackedTableProducer);
