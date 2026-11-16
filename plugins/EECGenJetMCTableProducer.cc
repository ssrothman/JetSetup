#include "DataFormats/HepMCCandidate/interface/GenParticle.h"
#include "DataFormats/JetMatching/interface/JetFlavourInfoMatching.h"
#include "DataFormats/Math/interface/deltaR.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "SRothman/DataFormats/interface/EECJet.h"

#include <cstdint>
#include <cstdlib>
#include <vector>

// Extension of the gen jet table `name`, for each EECJet in src (a gen jet with srcIdx into the jets of
// jetFlavourInfos):
//  - partonFlavour, hadronFlavour, nBHadrons, nCHadrons from the JetFlavourClustering association, as in NanoAOD
//    GenJetAK8;
//  - the closest hadronically decaying boson: a last-copy W, Z or H of genParticles with at least one quark or gluon
//    daughter, within dRMax of the jet axis (bosonPdgId 0 if none), and how many of its quark and gluon daughters lie
//    within dRMax of the jet axis.
class EECGenJetMCTableProducer : public edm::global::EDProducer<> {
public:
  explicit EECGenJetMCTableProducer(const edm::ParameterSet& cfg)
      : src_(consumes(cfg.getParameter<edm::InputTag>("src"))),
        infos_(consumes(cfg.getParameter<edm::InputTag>("jetFlavourInfos"))),
        genParticles_(consumes(cfg.getParameter<edm::InputTag>("genParticles"))),
        put_(produces()),
        name_(cfg.getParameter<std::string>("name")),
        dRMax_(cfg.getParameter<double>("dRMax")) {}

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("src", edm::InputTag("jetsGen"))->setComment("the table's EECJetCollection");
    desc.add<edm::InputTag>("jetFlavourInfos", edm::InputTag("genJetAK8FlavourAssociation"))
        ->setComment("JetFlavourClustering of the gen jets that srcIdx indexes");
    desc.add<edm::InputTag>("genParticles", edm::InputTag("prunedGenParticles"));
    desc.add<std::string>("name", "GenJet")->setComment("name of the jet table to extend");
    desc.add<double>("dRMax", 0.8)->setComment("boson and daughter association radius around the jet axis");
    descriptions.addWithDefaultLabel(desc);
  }

  void produce(edm::StreamID, edm::Event& event, const edm::EventSetup&) const override {
    const auto& eec = event.get(src_);
    const auto& infos = event.get(infos_);
    std::vector<const reco::GenParticle*> bosons;
    for (const auto& p : event.get(genParticles_))
      if (isHadronicBoson(p))
        bosons.push_back(&p);
    const std::size_t n = eec.size();
    std::vector<int16_t> parton(n), bosonId(n);
    std::vector<uint8_t> hadron(n), nB(n), nC(n), nDau(n);
    std::vector<float> bosonPt(n, -1), bosonDR(n, -1);
    for (std::size_t k = 0; k < n; ++k) {
      const auto& j = eec[k];
      if (j.srcIdx >= infos.size() || infos[j.srcIdx].first.key() != j.srcIdx)
        throw cms::Exception("EECGenJetMCTableProducer")
            << name_ << ": no flavour info for srcIdx " << j.srcIdx << " (" << infos.size() << " jets)";
      const auto& fi = infos[j.srcIdx].second;
      parton[k] = fi.getPartonFlavour();
      hadron[k] = std::abs(fi.getHadronFlavour());
      nB[k] = fi.getbHadrons().size();
      nC[k] = fi.getcHadrons().size();
      double best = dRMax_;
      for (const auto* b : bosons) {
        const double dR = reco::deltaR(j.eta, j.phi, b->eta(), b->phi());
        if (dR < best) {
          best = dR;
          bosonId[k] = b->pdgId();
          bosonPt[k] = b->pt();
          bosonDR[k] = dR;
          nDau[k] = 0;
          for (std::size_t d = 0; d < b->numberOfDaughters(); ++d)
            if (isQuarkOrGluon(*b->daughter(d)) &&
                reco::deltaR(j.eta, j.phi, b->daughter(d)->eta(), b->daughter(d)->phi()) < dRMax_)
              ++nDau[k];
        }
      }
    }
    auto t = std::make_unique<nanoaod::FlatTable>(n, name_, false, true);
    t->addColumn<int16_t>("partonFlavour", parton, "flavour from parton matching (JetFlavourClustering)");
    t->addColumn<uint8_t>("hadronFlavour", hadron, "flavour from hadron ghost clustering");
    t->addColumn<uint8_t>("nBHadrons", nB, "number of b hadrons clustered in the jet");
    t->addColumn<uint8_t>("nCHadrons", nC, "number of c hadrons clustered in the jet");
    t->addColumn<int16_t>("bosonPdgId", bosonId,
                          "PDG id of the closest last-copy hadronically decaying W/Z/H within dRMax (0: none)");
    t->addColumn<float>("bosonPt", bosonPt, "pt of that boson (-1: none)");
    t->addColumn<float>("bosonDR", bosonDR, "delta R between the jet axis and that boson (-1: none)");
    t->addColumn<uint8_t>("nBosonDaughters", nDau, "quark and gluon daughters of that boson within dRMax of the jet axis");
    event.put(put_, std::move(t));
  }

private:
  static bool isQuarkOrGluon(const reco::Candidate& c) {
    const int id = std::abs(c.pdgId());
    return (id >= 1 && id <= 6) || id == 21;
  }
  static bool isHadronicBoson(const reco::GenParticle& p) {
    const int id = std::abs(p.pdgId());
    if ((id != 23 && id != 24 && id != 25) || !p.isLastCopy())
      return false;
    for (std::size_t d = 0; d < p.numberOfDaughters(); ++d)
      if (isQuarkOrGluon(*p.daughter(d)))
        return true;
    return false;
  }

  const edm::EDGetTokenT<srothman::EECJetCollection> src_;
  const edm::EDGetTokenT<reco::JetFlavourInfoMatchingCollection> infos_;
  const edm::EDGetTokenT<std::vector<reco::GenParticle>> genParticles_;
  const edm::EDPutTokenT<nanoaod::FlatTable> put_;
  const std::string name_;
  const double dRMax_;
};

DEFINE_FWK_MODULE(EECGenJetMCTableProducer);
