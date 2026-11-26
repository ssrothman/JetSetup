#include "DataFormats/Candidate/interface/Candidate.h"
#include "DataFormats/Common/interface/View.h"
#include "DataFormats/PatCandidates/interface/Electron.h"
#include "DataFormats/PatCandidates/interface/GenericParticle.h"
#include "DataFormats/PatCandidates/interface/PackedCandidate.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "FWCore/Utilities/interface/transform.h"
#include "SRothman/JetSetup/interface/JetTools.h"
#include "SRothman/JetSetup/plugins/ConstituentFill.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <optional>
#include <vector>

// Jet-free EECs: one pseudo-jet per event made of the candidates (src, then extraSrcs; constituent srcIdx indexes
// that concatenation) passing jetsetup::selectEventParticles (|eta|,
// PV association of charged candidates, optional recoil hemisphere of the first passing channel's boson), scaled by
// their PUPPI weights if asked, without the particles of the excluded objects (excludePtrs). Those are found exactly:
//   excludeBy sourceCandidates  the objects' sourceCandidatePtrs, followed through other products until they point into
//                               the inputs (dressed lepton -> its daughters, the pat lepton -> packed PF candidates);
//                               a pat::GenericParticle on the way (the LeptonFSRProducer photon, a copy of a packed
//                               candidate without a pointer) is matched in src as the daughters below; for pat
//                               electrons also the candidate uniquely matching the closest CTF track (charge, pt, eta,
//                               phi within the packing precision; e.g. in lostTracks). An object from which nothing
//                               is excluded is reported (LogWarning), not an error: a non-PF muon has no candidate
//   excludeBy daughters         the objects' daughters (Rivet dressed leptons: the bare lepton and the photons used
//                               in its dressing), matched to src (packed gen particles) by pdgId and kinematics
//                               within the MiniAOD packing precision (jetsetup::matchPacked); an unmatched or
//                               unmatched daughter is an error, except one whose pt packs to 0
// No jet when nothing is kept, or when requireFlag is set and false.
class EventEECJetProducer : public edm::global::EDProducer<> {
public:
  explicit EventEECJetProducer(const edm::ParameterSet& cfg)
      : src_(consumes(cfg.getParameter<edm::InputTag>("src"))),
        extra_(edm::vector_transform(cfg.getParameter<std::vector<edm::InputTag>>("extraSrcs"),
                                     [this](const edm::InputTag& t) { return consumes<edm::View<reco::Candidate>>(t); })),
        put_(produces()),
        applyPuppi_(cfg.getParameter<bool>("applyPuppiWeights")),
        drop_(cfg.getParameter<std::vector<int>>("dropAbsPdgIds")) {
    cuts_.absEtaMax = cfg.getParameter<double>("absEtaMax");
    cuts_.minFromPV = cfg.getParameter<int>("minFromPV");
    cuts_.recoilHemisphere = cfg.getParameter<bool>("recoilHemisphere");
    const auto rf = cfg.getParameter<edm::InputTag>("requireFlag");
    if (!rf.label().empty())
      requireFlag_ = consumes(rf);
    const auto vm = cfg.getParameter<edm::InputTag>("puppiValueMap");
    if (!vm.label().empty())
      vmToken_ = consumes(vm);
    for (const auto& t : cfg.getParameter<std::vector<edm::InputTag>>("excludePtrs"))
      exclude_.push_back(consumes<std::vector<edm::Ptr<reco::Candidate>>>(t));
    const auto by = cfg.getParameter<std::string>("excludeBy");
    if (by != "sourceCandidates" && by != "daughters")
      throw cms::Exception("Configuration") << "EventEECJetProducer: excludeBy must be sourceCandidates or daughters";
    byDaughters_ = by == "daughters";
    for (const auto& t : cfg.getParameter<std::vector<edm::InputTag>>("recoilFlags"))
      recoilFlags_.push_back(consumes<bool>(t));
    for (const auto& t : cfg.getParameter<std::vector<edm::InputTag>>("recoilObjects"))
      recoilObjects_.push_back(consumes<edm::View<reco::Candidate>>(t));
    if (recoilFlags_.size() != recoilObjects_.size())
      throw cms::Exception("Configuration") << "EventEECJetProducer: recoilFlags and recoilObjects differ in length";
    if (cuts_.recoilHemisphere && recoilFlags_.empty())
      throw cms::Exception("Configuration") << "EventEECJetProducer: recoilHemisphere needs recoilFlags/recoilObjects";
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("src", edm::InputTag("packedPFCandidates"));
    desc.add<std::vector<edm::InputTag>>("extraSrcs", {})->setComment("more candidates (e.g. lostTracks), after src");
    desc.add<bool>("applyPuppiWeights", false);
    desc.add<edm::InputTag>("puppiValueMap", edm::InputTag(""));
    desc.add<std::vector<int>>("dropAbsPdgIds", {});
    desc.add<double>("absEtaMax", 2.4);
    desc.add<int>("minFromPV", -1)->setComment("charged candidates need fromPV() >= this (pat::PackedCandidate); <0: no cut");
    desc.add<std::vector<edm::InputTag>>("excludePtrs", {});
    desc.add<std::string>("excludeBy", "sourceCandidates")->setComment("sourceCandidates | daughters");
    desc.add<bool>("recoilHemisphere", false);
    desc.add<std::vector<edm::InputTag>>("recoilFlags", {});
    desc.add<std::vector<edm::InputTag>>("recoilObjects", {});
    desc.add<edm::InputTag>("requireFlag", edm::InputTag(""))->setComment("bool; empty label: always");
    descriptions.addWithDefaultLabel(desc);
  }

  void produce(edm::StreamID, edm::Event& event, const edm::EventSetup&) const override {
    if (requireFlag_ && !event.get(*requireFlag_)) {
      event.emplace(put_, srothman::EECJetCollection());
      return;
    }
    // Candidates of src, then of each extraSrcs entry; a constituent's srcIdx is its index in this concatenation.
    std::vector<edm::Handle<edm::View<reco::Candidate>>> inputs = {event.getHandle(src_)};
    for (const auto& t : extra_)
      inputs.push_back(event.getHandle(t));
    std::vector<std::size_t> offset = {0};
    for (const auto& h : inputs)
      offset.push_back(offset.back() + h->size());
    const edm::ValueMap<float>* vm = vmToken_ ? &event.get(*vmToken_) : nullptr;
    std::optional<double> bosonPhi;
    for (std::size_t c = 0; c < recoilFlags_.size() && !bosonPhi; ++c) {
      const auto& objs = event.get(recoilObjects_[c]);
      if (event.get(recoilFlags_[c]) && !objs.empty())
        bosonPhi = objs[0].phi();
    }
    std::vector<bool> excludedSrc(offset.back(), false);
    std::vector<jetsetup::PackedKinematics> targets, ctfTargets;
    for (const auto& tok : exclude_)
      for (const auto& o : event.get(tok)) {
        if (byDaughters_) {
          for (std::size_t d = 0; d < o->numberOfDaughters(); ++d) {
            const auto* p = o->daughter(d);
            if (p->status() != 1)   // Rivet ghost tau tags (status 2, momentum x 1e-20) are not particles
              continue;
            if (jetsetup::packedPtIsZero(p->pt()))   // its packed copy has pt 0, never kept below
              continue;
            targets.push_back({p->pt(), p->rapidity(), p->phi(), p->pdgId()});
          }
        } else if (excludeSources(*o, inputs, offset, excludedSrc, targets, ctfTargets, 0) == 0) {
          edm::LogWarning("EventEECJetProducer") << "nothing excluded for object pdgId " << o->pdgId() << ", pt " << o->pt()
                                                 << ", eta " << o->eta() << ", phi " << o->phi();
        }
      }
    if (!ctfTargets.empty()) {
      // matched by charge (in the id slot) and pt, eta, phi within the packing precision; no unique match: kept
      std::vector<jetsetup::PackedKinematics> pool;
      for (const auto& h : inputs)
        for (const auto& c : *h)
          pool.push_back({c.pt(), c.eta(), c.phi(), c.charge()});
      for (const auto& m : jetsetup::matchPacked(pool, ctfTargets))
        if (m)
          excludedSrc[*m] = true;
    }
    if (!targets.empty()) {
      std::vector<jetsetup::PackedKinematics> pool;
      for (const auto& c : *inputs[0])
        pool.push_back({c.pt(), c.rapidity(), c.phi(), c.pdgId()});
      const auto m = jetsetup::matchPacked(pool, targets);
      for (std::size_t t = 0; t < m.size(); ++t) {
        if (!m[t]) {
          const auto& x = targets[t];
          throw cms::Exception("EventEECJetProducer")
              << "excluded daughter or FSR photon (pdgId " << x.pdgId << ", pt " << x.pt << ", y " << x.y << ", phi " << x.phi
              << ") has no unique match in src within the packing precision";
        }
        excludedSrc[*m[t]] = true;
      }
    }

    std::vector<jetsetup::EventParticle> particles;
    std::vector<bool> excluded;
    std::vector<std::pair<std::size_t, std::size_t>> source;   // (input, index in it)
    for (std::size_t h = 0; h < inputs.size(); ++h)
      for (std::size_t i = 0; i < inputs[h]->size(); ++i) {
        const auto& c = (*inputs[h])[i];
        if (std::find(drop_.begin(), drop_.end(), std::abs(c.pdgId())) != drop_.end() || !(c.pt() > 0))
          continue;
        int fromPV = 0;
        if (cuts_.minFromPV >= 0) {
          const auto* pc = dynamic_cast<const pat::PackedCandidate*>(&c);
          if (!pc)
            throw cms::Exception("Configuration") << "EventEECJetProducer: minFromPV needs pat::PackedCandidate inputs";
          fromPV = pc->fromPV();
        }
        particles.push_back({c.pt(), c.eta(), c.phi(), c.charge(), fromPV});
        excluded.push_back(excludedSrc[offset[h] + i]);
        source.emplace_back(h, i);
      }

    srothman::EECJetCollection out;
    srothman::EECJet j;
    for (const auto k : jetsetup::selectEventParticles(particles, excluded, cuts_, bosonPhi)) {
      const auto [h, i] = source[k];
      // The PUPPI ValueMap (if any) is keyed on src; extraSrcs use their packed weights.
      const float w = applyPuppi_ ? jetsetup::puppiWeight(inputs[h]->ptrAt(i), h == 0 ? vm : nullptr) : 1.0f;
      if (w > 0)
        jetsetup::appendConstituent(j, (*inputs[h])[i], w, offset[h] + i);
    }
    double px = 0, py = 0, pz = 0, e = 0;
    for (const auto& p : j.constituents) {
      px += p.px;
      py += p.py;
      pz += p.pz;
      e += p.E;
    }
    const double pt = std::hypot(px, py);
    if (pt > 0) {
      j.pt = j.rawPt = pt;
      j.eta = std::asinh(pz / pt);
      j.phi = std::atan2(py, px);
      j.mass = std::sqrt(std::max(e * e - px * px - py * py - pz * pz, 0.0));
      out.push_back(std::move(j));
    }
    event.emplace(put_, std::move(out));
  }

private:
  static constexpr int kMaxDepth = 4;

  // Number of candidates and kinematic targets found for c (see the class comment).
  static std::size_t excludeSources(const reco::Candidate& c,
                                    const std::vector<edm::Handle<edm::View<reco::Candidate>>>& inputs,
                                    const std::vector<std::size_t>& offset,
                                    std::vector<bool>& excludedSrc,
                                    std::vector<jetsetup::PackedKinematics>& targets,
                                    std::vector<jetsetup::PackedKinematics>& ctfTargets,
                                    int depth) {
    if (depth > kMaxDepth)
      throw cms::Exception("EventEECJetProducer") << "sourceCandidatePtr chain deeper than " << kMaxDepth;
    if (dynamic_cast<const pat::GenericParticle*>(&c)) {
      targets.push_back({c.pt(), c.rapidity(), c.phi(), c.pdgId()});
      return 1;
    }
    std::size_t n = 0;
    // A PF electron is built on its GSF track; its general (CTF) track can be stored separately (lostTracks).
    if (const auto* el = dynamic_cast<const pat::Electron*>(&c)) {
      const auto t = el->closestCtfTrackRef();
      if (t.isNonnull() && t.isAvailable())
        ctfTargets.push_back({t->pt(), t->eta(), t->phi(), t->charge()});
    }
    for (std::size_t k = 0; k < c.numberOfSourceCandidatePtrs(); ++k) {
      const auto s = c.sourceCandidatePtr(k);
      if (s.isNull())
        continue;
      bool inInput = false;
      for (std::size_t h = 0; h < inputs.size(); ++h)
        if (s.id() == inputs[h].id()) {
          excludedSrc[offset[h] + s.key()] = true;
          inInput = true;
          ++n;
        }
      // e.g. a pat::Muon's pointer to the AOD muon, which MiniAOD does not keep
      if (!inInput && s.isAvailable())
        n += excludeSources(*s, inputs, offset, excludedSrc, targets, ctfTargets, depth + 1);
    }
    return n;
  }

  const edm::EDGetTokenT<edm::View<reco::Candidate>> src_;
  const std::vector<edm::EDGetTokenT<edm::View<reco::Candidate>>> extra_;
  const edm::EDPutTokenT<srothman::EECJetCollection> put_;
  const bool applyPuppi_;
  const std::vector<int> drop_;
  jetsetup::EventParticleCuts cuts_;
  std::optional<edm::EDGetTokenT<edm::ValueMap<float>>> vmToken_;
  std::optional<edm::EDGetTokenT<bool>> requireFlag_;
  std::vector<edm::EDGetTokenT<std::vector<edm::Ptr<reco::Candidate>>>> exclude_;
  bool byDaughters_ = false;
  std::vector<edm::EDGetTokenT<bool>> recoilFlags_;
  std::vector<edm::EDGetTokenT<edm::View<reco::Candidate>>> recoilObjects_;
};

DEFINE_FWK_MODULE(EventEECJetProducer);
