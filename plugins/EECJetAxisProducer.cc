#include "DataFormats/Candidate/interface/Candidate.h"
#include "DataFormats/HepMCCandidate/interface/GenParticle.h"
#include "DataFormats/Math/interface/deltaR.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "SRothman/DataFormats/interface/EECJet.h"
#include "SRothman/JetSetup/interface/Axes.h"
#include "SRothman/JetSetup/interface/JetTools.h"
#include "SRothman/JetSetup/interface/TruthAxis.h"
#include "correction.h"

#include <cmath>
#include <optional>
#include <random>
#include <string>
#include <vector>

// Copies of the jets with EECJet::axes filled, one per entry of `axes`, from all constituents of src.
// Status 2 always means "not available": the axis is then the jet four-momentum.
//   softDrop  sum of the soft-drop subjets; if `corrected`, each subjet gets the JEC (jecKey) and, if jerFile is set,
//             the AK4 hybrid JER against genSubjets. Status 0: two subjets; 1: one (the groomed jet is one particle).
//   trimming  sum of the trimmed subjets (no corrections).
//   wta       the winner-take-all axis (algorithm ca or kt).
//   recoil    phi = phi of the first channel's boson (recoilFlags/recoilObjects, in order) + pi, eta = jet eta.
//   truth     (genParticles) the nearest hadronic gamma/Z/W/H within truthDRMax (status 0), else the nearest outgoing
//             hard-process quark or gluon within truthDRMax: status 1 if from a boson decay, 3 otherwise
//             (jetsetup::isHadronicBoson, partonStatus, truthMatch).
class EECJetAxisProducer : public edm::global::EDProducer<> {
public:
  explicit EECJetAxisProducer(const edm::ParameterSet& cfg)
      : src_(consumes(cfg.getParameter<edm::InputTag>("src"))),
        put_(produces()),
        jerR_(cfg.getParameter<double>("jerR")),
        jerSalt_(cfg.getParameter<unsigned>("jerSeedSalt")),
        truthDRMax_(cfg.getParameter<double>("truthDRMax")) {
    for (const auto& a : cfg.getParameter<std::vector<edm::ParameterSet>>("axes")) {
      Axis x;
      x.type = a.getParameter<std::string>("type");
      if (x.type == "softDrop") {
        x.beta = a.getParameter<double>("beta");
        x.zcut = a.getParameter<double>("zcut");
        x.R0 = a.getParameter<double>("R0");
        x.corrected = a.getParameter<bool>("corrected");
      } else if (x.type == "trimming") {
        x.Rsub = a.getParameter<double>("Rsub");
        x.fcut = a.getParameter<double>("fcut");
      } else if (x.type == "wta") {
        x.algorithm = a.getParameter<std::string>("algorithm");
        if (x.algorithm != "ca" && x.algorithm != "kt")
          throw cms::Exception("Configuration") << "EECJetAxisProducer: wta algorithm must be ca or kt";
      } else if (x.type != "recoil" && x.type != "truth") {
        throw cms::Exception("Configuration") << "EECJetAxisProducer: unknown axis type " << x.type;
      }
      axes_.push_back(x);
    }
    const auto key = cfg.getParameter<std::string>("jecKey");
    if (!key.empty()) {
      jec_ = correction::CorrectionSet::from_file(cfg.getParameter<std::string>("jecFile"))->compound().at(key);
      for (const auto& in : (*jec_)->inputs())
        if (in.name() != "JetA" && in.name() != "JetEta" && in.name() != "JetPt" && in.name() != "Rho" &&
            in.name() != "run")
          throw cms::Exception("Configuration") << "EECJetAxisProducer: unsupported JEC input " << in.name();
    }
    const auto jerFile = cfg.getParameter<std::string>("jerFile");
    if (!jerFile.empty()) {
      auto cset = correction::CorrectionSet::from_file(jerFile);
      jerSF_ = cset->at(cfg.getParameter<std::string>("jerScaleFactorKey"));
      jerRes_ = cset->at(cfg.getParameter<std::string>("jerResolutionKey"));
      genSubjets_ = consumes(cfg.getParameter<edm::InputTag>("genSubjets"));
    }
    if (jec_ || jerSF_)
      rho_ = consumes(cfg.getParameter<edm::InputTag>("rho"));
    for (const auto& t : cfg.getParameter<std::vector<edm::InputTag>>("recoilFlags"))
      recoilFlags_.push_back(consumes<bool>(t));
    for (const auto& t : cfg.getParameter<std::vector<edm::InputTag>>("recoilObjects"))
      recoilObjects_.push_back(consumes<edm::View<reco::Candidate>>(t));
    if (recoilFlags_.size() != recoilObjects_.size())
      throw cms::Exception("Configuration") << "EECJetAxisProducer: recoilFlags and recoilObjects differ in length";
    const auto gp = cfg.getParameter<edm::InputTag>("genParticles");
    if (!gp.label().empty())
      genParticles_ = consumes(gp);
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription axis;
    axis.add<std::string>("type")->setComment("softDrop | trimming | wta | recoil | truth");
    axis.addOptional<double>("beta");
    axis.addOptional<double>("zcut");
    axis.addOptional<double>("R0");
    axis.addOptional<bool>("corrected");
    axis.addOptional<double>("Rsub");
    axis.addOptional<double>("fcut");
    axis.addOptional<std::string>("algorithm");
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("src");
    desc.addVPSet("axes", axis, {});
    desc.add<std::string>("jecFile", "");
    desc.add<std::string>("jecKey", "")
        ->setComment("compound subjet JEC, e.g. ..._MC_L1L2L3Res_AK4PFPuppi (its L1 must not depend on JetA); empty: none");
    desc.add<std::string>("jerFile", "")->setComment("subjet JER (MC); empty: none");
    desc.add<std::string>("jerScaleFactorKey", "");
    desc.add<std::string>("jerResolutionKey", "");
    desc.add<edm::InputTag>("genSubjets", edm::InputTag("slimmedGenJetsAK8SoftDropSubJets"));
    desc.add<double>("jerR", 0.4)->setComment("radius in the JER gen match dR < R/2");
    desc.add<unsigned>("jerSeedSalt", 0);
    desc.add<edm::InputTag>("rho", edm::InputTag("fixedGridRhoFastjetAll"));
    desc.add<std::vector<edm::InputTag>>("recoilFlags", {});
    desc.add<std::vector<edm::InputTag>>("recoilObjects", {});
    desc.add<edm::InputTag>("genParticles", edm::InputTag(""))->setComment("empty: truth axes are unavailable");
    desc.add<double>("truthDRMax", 0.8);
    descriptions.addWithDefaultLabel(desc);
  }

  void produce(edm::StreamID, edm::Event& event, const edm::EventSetup&) const override {
    const double rho = rho_ ? event.get(*rho_) : 0.0;
    const auto id = event.id();
    std::vector<const reco::Candidate*> genSubjets;
    if (genSubjets_)
      for (const auto& g : event.get(*genSubjets_))
        genSubjets.push_back(&g);
    std::optional<double> recoilPhi;
    for (std::size_t c = 0; c < recoilFlags_.size() && !recoilPhi; ++c) {
      const auto& objs = event.get(recoilObjects_[c]);
      if (event.get(recoilFlags_[c]) && !objs.empty())
        recoilPhi = objs[0].phi() + M_PI;
    }
    std::vector<const reco::GenParticle*> truth;
    std::vector<jetsetup::TruthCandidate> truthCands;
    if (genParticles_)
      for (const auto& p : event.get(*genParticles_)) {
        std::vector<int> dau;
        for (std::size_t d = 0; d < p.numberOfDaughters(); ++d)
          dau.push_back(p.daughter(d)->pdgId());
        auto st = jetsetup::isHadronicBoson(p.pdgId(), dau, p.statusFlags().fromHardProcess())
                      ? jetsetup::kTruthBoson
                      : jetsetup::partonStatus(p.pdgId(),
                                               p.status(),
                                               p.statusFlags().isHardProcess(),
                                               p.numberOfMothers() ? p.mother(0)->pdgId() : 0);
        if (st != jetsetup::kTruthNone) {
          truth.push_back(&p);
          truthCands.push_back({p.eta(), p.phi(), st});
        }
      }

    auto out = std::make_unique<srothman::EECJetCollection>(event.get(src_));
    for (auto& j : *out) {
      j.axes.clear();
      const srothman::EECAxis jetAxis = fromPtEtaPhiM(j.pt, j.eta, j.phi, j.mass, 2);
      for (const auto& a : axes_) {
        srothman::EECAxis ax = jetAxis;
        if (a.type == "softDrop" || a.type == "trimming") {
          const auto subjets = a.type == "softDrop" ? jetsetup::softDropSubjets(j, a.beta, a.zcut, a.R0)
                                                    : jetsetup::trimmedSubjets(j, a.Rsub, a.fcut);
          if (!subjets.empty()) {
            ax = {0, 0, 0, 0, std::uint8_t(a.type == "softDrop" && subjets.size() == 1 ? 1 : 0)};
            for (std::size_t k = 0; k < subjets.size(); ++k) {
              const auto& s = subjets[k];
              const double c = a.corrected ? correction(s, rho, id, j.srcIdx, k, genSubjets) : 1.0;
              ax.px += c * s.px;
              ax.py += c * s.py;
              ax.pz += c * s.pz;
              ax.E += c * s.E;
            }
          }
        } else if (a.type == "wta") {
          if (!j.constituents.empty()) {
            const auto w = jetsetup::wtaAxis(j, a.algorithm);
            ax = {w.px, w.py, w.pz, w.E, 0};
          }
        } else if (a.type == "recoil") {
          if (recoilPhi)
            ax = fromPtEtaPhiM(j.pt, j.eta, *recoilPhi, j.mass, 0);
        } else {  // truth
          const int k = jetsetup::truthMatch(j.eta, j.phi, truthCands, truthDRMax_);
          if (k >= 0) {
            const auto* t = truth[k];
            ax = {t->px(), t->py(), t->pz(), t->energy(), truthCands[k].status};
          }
        }
        j.axes.push_back(ax);
      }
    }
    event.put(put_, std::move(out));
  }

private:
  struct Axis {
    std::string type;
    double beta = 0, zcut = 0, R0 = 0, Rsub = 0, fcut = 0;
    bool corrected = false;
    std::string algorithm;
  };

  static srothman::EECAxis fromPtEtaPhiM(double pt, double eta, double phi, double m, std::uint8_t status) {
    const double px = pt * std::cos(phi), py = pt * std::sin(phi), pz = pt * std::sinh(eta);
    return {px, py, pz, std::sqrt(px * px + py * py + pz * pz + m * m), status};
  }

  // JEC, then (MC) the hybrid JER of the JEC-corrected subjet; seeded per (event, jet srcIdx, subjet index).
  double correction(const jetsetup::Subjet& s,
                    double rho,
                    const edm::EventID& id,
                    std::uint32_t jetSrcIdx,
                    std::size_t k,
                    const std::vector<const reco::Candidate*>& genSubjets) const {
    double pt = std::hypot(s.px, s.py);
    if (pt <= 0)
      return 1.0;
    const double eta = std::asinh(s.pz / pt);
    double c = 1.0;
    if (jec_) {
      std::vector<correction::Variable::Type> args;
      for (const auto& in : (*jec_)->inputs()) {
        const auto& n = in.name();
        // Subjets carry no area: JetA = 0 is only valid because the AK4 PUPPI L1 is identically 1.
        args.emplace_back(n == "run" ? double(id.run()) : n == "JetA" ? 0.0 : n == "JetEta" ? eta : n == "JetPt" ? pt : rho);
      }
      c = (*jec_)->evaluate(args);
      pt *= c;
    }
    if (jerSF_) {
      const double phi = std::atan2(s.py, s.px);
      const double sf = (*jerSF_)->evaluate({eta, pt});
      const double res = (*jerRes_)->evaluate({eta, pt, rho});
      double genPt = -1, best = 1e9;
      for (const auto* g : genSubjets) {
        const double dR = reco::deltaR(eta, phi, g->eta(), g->phi());
        if (dR < best && jetsetup::jerMatch(dR, pt, g->pt(), jerR_, res)) {
          best = dR;
          genPt = g->pt();
        }
      }
      std::mt19937_64 rng(jetsetup::seed(id.run(), id.luminosityBlock(), id.event(), 2 * std::uint64_t(jetSrcIdx) + k, jerSalt_));
      std::normal_distribution<double> gauss(0.0, 1.0);
      c *= jetsetup::jerFactor(pt, genPt, sf, res, gauss(rng));
    }
    return c;
  }

  const edm::EDGetTokenT<srothman::EECJetCollection> src_;
  const edm::EDPutTokenT<srothman::EECJetCollection> put_;
  const double jerR_;
  const unsigned jerSalt_;
  const double truthDRMax_;
  std::vector<Axis> axes_;
  std::optional<edm::EDGetTokenT<double>> rho_;
  std::optional<correction::CompoundCorrection::Ref> jec_;
  std::optional<correction::Correction::Ref> jerSF_, jerRes_;
  std::optional<edm::EDGetTokenT<edm::View<reco::Candidate>>> genSubjets_;
  std::vector<edm::EDGetTokenT<bool>> recoilFlags_;
  std::vector<edm::EDGetTokenT<edm::View<reco::Candidate>>> recoilObjects_;
  std::optional<edm::EDGetTokenT<std::vector<reco::GenParticle>>> genParticles_;
};

DEFINE_FWK_MODULE(EECJetAxisProducer);
