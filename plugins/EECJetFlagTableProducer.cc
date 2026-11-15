#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "SRothman/DataFormats/interface/EECJet.h"

#include <string>
#include <vector>

// Extension of the jet table `name` with one bool column columns[k] from flags[k] (std::vector<bool> aligned with src).
class EECJetFlagTableProducer : public edm::global::EDProducer<> {
public:
  explicit EECJetFlagTableProducer(const edm::ParameterSet& cfg)
      : src_(consumes(cfg.getParameter<edm::InputTag>("src"))),
        columns_(cfg.getParameter<std::vector<std::string>>("columns")),
        docs_(cfg.getParameter<std::vector<std::string>>("docs")),
        name_(cfg.getParameter<std::string>("name")),
        put_(produces()) {
    const auto flags = cfg.getParameter<std::vector<edm::InputTag>>("flags");
    if (flags.size() != columns_.size() || docs_.size() != columns_.size())
      throw cms::Exception("Configuration") << "EECJetFlagTableProducer: " << columns_.size() << " columns, "
                                            << flags.size() << " flags, " << docs_.size() << " docs";
    for (const auto& t : flags)
      flags_.push_back(consumes<std::vector<bool>>(t));
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("src", edm::InputTag("jetsReco"));
    desc.add<std::vector<edm::InputTag>>("flags", {});
    desc.add<std::vector<std::string>>("columns", {});
    desc.add<std::vector<std::string>>("docs", {});
    desc.add<std::string>("name", "RecoJet")->setComment("name of the jet table to extend");
    descriptions.addWithDefaultLabel(desc);
  }

  void produce(edm::StreamID, edm::Event& event, const edm::EventSetup&) const override {
    const auto n = event.get(src_).size();
    auto table = std::make_unique<nanoaod::FlatTable>(n, name_, false, true);
    for (std::size_t k = 0; k < flags_.size(); ++k) {
      const auto& f = event.get(flags_[k]);
      if (f.size() != n)
        throw cms::Exception("LogicError")
            << "EECJetFlagTableProducer: " << f.size() << " flags for " << n << " jets (" << columns_[k] << ")";
      table->addColumn<bool>(columns_[k], f, docs_[k]);
    }
    event.put(put_, std::move(table));
  }

private:
  const edm::EDGetTokenT<srothman::EECJetCollection> src_;
  const std::vector<std::string> columns_, docs_;
  const std::string name_;
  const edm::EDPutTokenT<nanoaod::FlatTable> put_;
  std::vector<edm::EDGetTokenT<std::vector<bool>>> flags_;
};

DEFINE_FWK_MODULE(EECJetFlagTableProducer);
