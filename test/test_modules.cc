#define CATCH_CONFIG_MAIN
#include "catch.hpp"

#include "DataFormats/Candidate/interface/LeafCandidate.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "DataFormats/PatCandidates/interface/Jet.h"
#include "DataFormats/PatCandidates/interface/MET.h"
#include "DataFormats/PatCandidates/interface/Muon.h"
#include "DataFormats/VertexReco/interface/Vertex.h"
#include "FWCore/TestProcessor/interface/TestProcessor.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "SRothman/DataFormats/interface/EECJet.h"
#include "SRothman/JetSetup/interface/JetTools.h"
#include "SRothman/JetSetup/plugins/JetId.h"

#include "correction.h"

#include <cmath>
#include <string>

using srothman::EECJet;
using srothman::EECJetCollection;

namespace {

  const std::string kHeader = "from FWCore.TestProcessor.TestProcess import *\nprocess = TestProcess()\n";
  const std::string kJME =
      "/cvmfs/cms-griddata.cern.ch/cat/metadata/JME/Run3-22EFGSep23-Summer22EE-NanoAODv12/2026-06-05/fatJet_jerc.json.gz";

  srothman::EECParticle part(double px, double py, double pz, int q, int pdg) {
    return {px, py, pz, std::sqrt(px * px + py * py + pz * pz), static_cast<std::int8_t>(q), pdg, 1.0f, 0};
  }

  EECJetCollection jets() {
    EECJetCollection v(3);
    v[0].pt = 450;
    v[0].eta = 0.3;
    v[0].phi = 0.2;
    v[0].mass = 90;
    v[0].srcIdx = 0;
    v[0].jetIdBits = 3;
    v[0].constituents = {part(100, 10, 30, 1, 211), part(50, 5, 20, 0, 22), part(30, 0, 5, 0, 130)};
    v[1].pt = 250;
    v[1].eta = -1.9;
    v[1].phi = 2.8;
    v[1].mass = 30;
    v[1].srcIdx = 1;
    v[1].jetIdBits = 1;
    v[1].constituents = {part(-40, 10, -100, -1, -211)};
    v[2].pt = 120;
    v[2].eta = 2.2;
    v[2].phi = -1.0;
    v[2].srcIdx = 4;
    return v;
  }

  double col(const nanoaod::FlatTable& t, const std::string& name, unsigned row) {
    const int c = t.columnIndex(name);
    REQUIRE(c >= 0);
    return t.getAnyValue(row, c);
  }

}  // namespace

TEST_CASE("EECJetSelector applies cuts and lepton cleaning", "[modules]") {
  edm::test::TestProcessor::Config config{
      kHeader +
      "process.toTest = cms.EDProducer('EECJetSelector', src = cms.InputTag('jets'), ptMin = cms.double(200), "
      "absEtaMax = cms.double(2.0), idMask = cms.uint32(1), minConstituents = cms.uint32(1), vetoSrcs = "
      "cms.VInputTag('leptons'), vetoDR = cms.double(0.8))\nprocess.moduleToTest(process.toTest)\n"};
  auto putJ = config.produces<EECJetCollection>("jets");
  auto putL = config.produces<std::vector<reco::LeafCandidate>>("leptons");
  edm::test::TestProcessor tester(config);
  {
    auto ev = tester.test(std::make_pair(putJ, std::make_unique<EECJetCollection>(jets())),
                          std::make_pair(putL, std::make_unique<std::vector<reco::LeafCandidate>>()));
    const auto& out = *ev.get<EECJetCollection>();
    REQUIRE(out.size() == 2);  // jet 2 fails pt
    CHECK(out[0].srcIdx == 0);
    CHECK(out[1].srcIdx == 1);
  }
  // A lepton at dR ~ 0.5 from jet 0 removes it.
  std::vector<reco::LeafCandidate> lep(1);
  lep[0].setP4(reco::LeafCandidate::PolarLorentzVector(50, 0.6, 0.6, 0.1));
  auto ev = tester.test(std::make_pair(putJ, std::make_unique<EECJetCollection>(jets())),
                        std::make_pair(putL, std::make_unique<std::vector<reco::LeafCandidate>>(lep)));
  const auto& out = *ev.get<EECJetCollection>();
  REQUIRE(out.size() == 1);
  CHECK(out[0].srcIdx == 1);
}

TEST_CASE("EECConstituentSelector keeps jets and filters constituents", "[modules]") {
  edm::test::TestProcessor::Config config{
      kHeader +
      "process.toTest = cms.EDProducer('EECConstituentSelector', src = cms.InputTag('jets'), ptMin = "
      "cms.double(1.0), chargedOnly = cms.bool(True), keepAbsPdgIds = cms.vint32(), dropAbsPdgIds = cms.vint32(), "
      "minPuppiWeight = cms.double(0))\nprocess.moduleToTest(process.toTest)\n"};
  auto put = config.produces<EECJetCollection>("jets");
  edm::test::TestProcessor tester(config);
  auto ev = tester.test(std::make_pair(put, std::make_unique<EECJetCollection>(jets())));
  const auto& out = *ev.get<EECJetCollection>();
  REQUIRE(out.size() == 3);
  REQUIRE(out[0].constituents.size() == 1);
  CHECK(out[0].constituents[0].pdgId == 211);
  CHECK(out[0].pt == 450);
  CHECK(out[1].constituents.size() == 1);
  CHECK(out[2].constituents.empty());
}

namespace {
  // pat::Jets with srcIdx at the pt, eta and phi of jets(). pat::Jet does not let a test add correction levels, so
  // the raw momentum and energy fractions after scaleEnergy are checked on MiniAOD (JetSetup/test/validation).
  std::vector<pat::Jet> patJets() {
    const auto e = jets();
    std::vector<pat::Jet> v(e.size());
    for (std::size_t i = 0; i < e.size(); ++i) {
      v[i].setP4(reco::LeafCandidate::PolarLorentzVector(e[i].pt, e[i].eta, e[i].phi, e[i].mass + 1));
      v[i].addUserInt("srcIdx", e[i].srcIdx);
    }
    return v;
  }

  std::string jercConfig(const std::string& type, const std::string& dir, unsigned salt = 0) {
    return kHeader + "process.toTest = cms.EDProducer('PATJetJERCProducer', src = cms.InputTag('pat'), type = "
                     "cms.string('" + type + "'), direction = cms.string('" + dir +
           "'), rho = cms.InputTag('rho'), genJets = cms.InputTag('gen'), jetR = cms.double(0.8), seedSalt = "
           "cms.uint32(" + std::to_string(salt) + "))\nprocess.moduleToTest(process.toTest)\n";
  }

  std::vector<pat::Jet> runJERC(const std::string& type, const std::string& dir, const std::vector<pat::Jet>& in,
                                const std::vector<reco::LeafCandidate>& gen, unsigned salt = 0, double rho = 20.0) {
    edm::test::TestProcessor::Config config{jercConfig(type, dir, salt)};
    auto putP = config.produces<std::vector<pat::Jet>>("pat");
    auto putR = config.produces<double>("rho");
    auto putG = config.produces<std::vector<reco::LeafCandidate>>("gen");
    edm::test::TestProcessor tester(config);
    auto ev = tester.test(std::make_pair(putP, std::make_unique<std::vector<pat::Jet>>(in)),
                          std::make_pair(putR, std::make_unique<double>(rho)),
                          std::make_pair(putG, std::make_unique<std::vector<reco::LeafCandidate>>(gen)));
    return *ev.get<std::vector<pat::Jet>>();
  }
}  // namespace

TEST_CASE("PATJetJERCProducer jes matches correctionlib", "[modules][variation]") {
  auto unc = correction::CorrectionSet::from_file(kJME)->at("Summer22EE_22Sep2023_V4_MC_Total_AK8PFPuppi");
  const auto in = patJets();
  for (std::string dir : {"up", "down"}) {
    const auto out = runJERC("jes", dir, in, {});
    REQUIRE(out.size() == in.size());
    for (std::size_t i = 0; i < in.size(); ++i) {
      const double u = unc->evaluate({in[i].eta(), in[i].pt()});
      CHECK(u > 0.001);
      const double f = dir == "up" ? 1 + u : 1 - u;
      CHECK(out[i].pt() == Approx(in[i].pt() * f).epsilon(1e-9));
      CHECK(out[i].mass() == Approx(in[i].mass() * f).epsilon(1e-9));
      CHECK(!out[i].hasUserFloat("jerFactor"));
    }
  }
}

TEST_CASE("PATJetJERCProducer jer: matched jets use the hybrid formula", "[modules][variation]") {
  auto cset = correction::CorrectionSet::from_file(kJME);
  auto sfC = cset->at("Summer22EE_22Sep2023_JRV2_MC_ScaleFactor_AK8PFPuppi");
  auto uncC = cset->at("Summer22EE_22Sep2023_JRV2_MC_SFUncertainty_AK8PFPuppi");
  auto resC = cset->at("Summer22EE_22Sep2023_JRV2_MC_PtResolution_AK8PFPuppi");
  const double rho = 20.0;
  const auto in = patJets();
  // Gen jet close to jet 0 (dR 0.05, pt 440); none near jets 1 and 2.
  std::vector<reco::LeafCandidate> gen(1);
  gen[0].setP4(reco::LeafCandidate::PolarLorentzVector(440, 0.33, 0.24, 85));
  for (std::string dir : {"nominal", "up", "down"}) {
    const auto out = runJERC("jer", dir, in, gen, 0, rho);
    const double u = uncC->evaluate({in[0].eta(), in[0].pt()});
    REQUIRE(u > 0.001);
    const double sf = sfC->evaluate({in[0].eta(), in[0].pt()}) * (dir == "up" ? 1 + u : dir == "down" ? 1 - u : 1.0);
    REQUIRE(resC->evaluate({in[0].eta(), in[0].pt(), rho}) * 3 * 450 > 10);  // the match criterion holds
    CHECK(sf > 1.0);  // otherwise the matched formula would not move the jet
    CHECK(out[0].pt() == Approx(in[0].pt() * (1 + (sf - 1) * (450 - 440.0) / 450)).epsilon(1e-9));
    for (std::size_t i = 0; i < in.size(); ++i) {
      CHECK(out[i].userFloat("jerFactor") == Approx(out[i].pt() / in[i].pt()).epsilon(1e-6));
      CHECK(out[i].eta() == Approx(in[i].eta()).epsilon(1e-12));
    }
    CHECK(out[0].userFloat("jerFactor") != 1.0f);
  }
}

TEST_CASE("PATJetJERCProducer jer: seeded by event, srcIdx and seedSalt; jerFactor accumulates",
          "[modules][variation]") {
  const auto in = patJets();
  const auto a = runJERC("jer", "nominal", in, {}), b = runJERC("jer", "nominal", in, {}),
             c = runJERC("jer", "nominal", in, {}, 7);
  for (std::size_t i = 0; i < in.size(); ++i) {
    CHECK(a[i].pt() == b[i].pt());
    CHECK(a[i].pt() != c[i].pt());
  }
  CHECK(a[1].pt() != in[1].pt());  // SF > 1: an unmatched jet is smeared
  // The seed follows srcIdx, not the position: swapping jets 0 and 1 swaps their factors.
  std::vector<pat::Jet> swapped = {in[1], in[0], in[2]};
  const auto s = runJERC("jer", "nominal", swapped, {});
  CHECK(s[0].userFloat("jerFactor") == a[1].userFloat("jerFactor"));
  CHECK(s[1].userFloat("jerFactor") == a[0].userFloat("jerFactor"));
  // A second JER step multiplies the stored factor; a JES step leaves it.
  const auto twice = runJERC("jer", "nominal", a, {}, 3);
  CHECK(twice[1].userFloat("jerFactor") ==
        Approx(a[1].userFloat("jerFactor") * twice[1].pt() / a[1].pt()).epsilon(1e-6));
  const auto shifted = runJERC("jes", "up", a, {});
  CHECK(shifted[1].userFloat("jerFactor") == a[1].userFloat("jerFactor"));
  CHECK(shifted[1].pt() != a[1].pt());
}

TEST_CASE("EECJetVariationProducer constScale and constDrop", "[modules][variation]") {
  {
    edm::test::TestProcessor::Config config{
        kHeader +
        "process.toTest = cms.EDProducer('EECJetVariationProducer', src = cms.InputTag('jets'), type = "
        "cms.string('constScale'), categories = cms.vstring('photon'), scale = cms.double(1.05))\n"
        "process.moduleToTest(process.toTest)\n"};
    auto put = config.produces<EECJetCollection>("jets");
    edm::test::TestProcessor tester(config);
    auto ev = tester.test(std::make_pair(put, std::make_unique<EECJetCollection>(jets())));
    const auto& out = *ev.get<EECJetCollection>();
    CHECK(out[0].constituents[0].px == 100);
    CHECK(out[0].constituents[1].px == Approx(52.5));
    CHECK(out[0].pt == 450);
  }
  {
    edm::test::TestProcessor::Config config{
        kHeader +
        "process.toTest = cms.EDProducer('EECJetVariationProducer', src = cms.InputTag('jets'), type = "
        "cms.string('constDrop'), categories = cms.vstring('all'), dropProbability = cms.double(1.0))\n"
        "process.moduleToTest(process.toTest)\n"};
    auto put = config.produces<EECJetCollection>("jets");
    edm::test::TestProcessor tester(config);
    auto ev = tester.test(std::make_pair(put, std::make_unique<EECJetCollection>(jets())));
    for (const auto& j : *ev.get<EECJetCollection>())
      CHECK(j.constituents.empty());
  }
  edm::test::TestProcessor::Config bad{kHeader +
                                       "process.toTest = cms.EDProducer('EECJetVariationProducer', src = "
                                       "cms.InputTag('jets'), type = cms.string('constDrop'), categories = "
                                       "cms.vstring('gluon'))\nprocess.moduleToTest(process.toTest)\n"};
  bad.produces<EECJetCollection>("jets");
  CHECK_THROWS_AS(edm::test::TestProcessor(bad), cms::Exception);
}

TEST_CASE("EECJetTableProducer", "[modules][table]") {
  edm::test::TestProcessor::Config config{kHeader +
                                          "process.toTest = cms.EDProducer('EECJetTableProducer', src = "
                                          "cms.InputTag('jets'), name = cms.string('FatJetEEC'), writeConstituents = "
                                          "cms.bool(True))\nprocess.moduleToTest(process.toTest)\n"};
  auto put = config.produces<EECJetCollection>("jets");
  edm::test::TestProcessor tester(config);
  auto ev = tester.test(std::make_pair(put, std::make_unique<EECJetCollection>(jets())));
  const auto& jt = *ev.get<nanoaod::FlatTable>();
  const auto& ct = *ev.get<nanoaod::FlatTable>("constituents");
  CHECK(jt.name() == "FatJetEEC");
  REQUIRE(jt.nRows() == 3);
  CHECK(col(jt, "pt", 0) == 450);
  CHECK(col(jt, "srcIdx", 2) == 4);
  CHECK(col(jt, "jetId", 0) == 3);
  CHECK(col(jt, "nConstituents", 0) == 3);
  CHECK(ct.name() == "FatJetEECConstituents");
  REQUIRE(ct.nRows() == 4);
  CHECK(col(ct, "iJet", 3) == 1);
  CHECK(col(ct, "pt", 0) == Approx(std::hypot(100, 10)).epsilon(1e-6));
  CHECK(col(ct, "eta", 3) == Approx(std::asinh(-100 / std::hypot(40, 10))).epsilon(1e-6));
  CHECK(col(ct, "phi", 3) == Approx(std::atan2(10, -40)).epsilon(1e-6));
  CHECK(col(ct, "charge", 3) == -1);
  CHECK(col(ct, "pdgId", 1) == 22);
}

TEST_CASE("EECJetExtensionTableProducer: columns from the source pat::Jet at srcIdx", "[modules][table]") {
  edm::test::TestProcessor::Config config{
      kHeader +
      "process.toTest = cms.EDProducer('EECJetExtensionTableProducer', src = cms.InputTag('jets'), jets = "
      "cms.InputTag('pat'), name = cms.string('RecoJet'), variables = cms.VPSet("
      "cms.PSet(name = cms.string('jecPt'), expr = cms.string('pt'), type = cms.string('float'), doc = "
      "cms.string(''), precision = cms.int32(-1)), "
      "cms.PSet(name = cms.string('area'), expr = cms.string('jetArea()'), type = cms.string('float'), doc = "
      "cms.string(''), precision = cms.int32(-1)), "
      "cms.PSet(name = cms.string('isCentral'), expr = cms.string('abs(eta) < 1'), type = cms.string('bool'), doc = "
      "cms.string(''), precision = cms.int32(-1)), "
      "cms.PSet(name = cms.string('idx'), expr = cms.string('charge + 7'), type = cms.string('int16'), doc = "
      "cms.string(''), precision = cms.int32(-1))))\nprocess.moduleToTest(process.toTest)\n"};
  auto putJ = config.produces<EECJetCollection>("jets");
  auto putP = config.produces<std::vector<pat::Jet>>("pat");
  edm::test::TestProcessor tester(config);
  std::vector<pat::Jet> pats(5);
  for (std::size_t i = 0; i < pats.size(); ++i) {
    pats[i].setP4(reco::LeafCandidate::PolarLorentzVector(100 + 10 * i, i < 2 ? 0.5 : 1.5, 0, 10));
    pats[i].setJetArea(0.4 + 0.01 * i);
  }
  auto in = jets();  // srcIdx 0, 1, 4
  in[1].jerFactor = 1.07;
  auto ev = tester.test(std::make_pair(putJ, std::make_unique<EECJetCollection>(in)),
                        std::make_pair(putP, std::make_unique<std::vector<pat::Jet>>(pats)));
  const auto& t = *ev.get<nanoaod::FlatTable>();
  CHECK(t.name() == "RecoJet");
  CHECK(t.extension());
  REQUIRE(t.nRows() == 3);
  for (unsigned r = 0; r < 3; ++r) {
    const auto& p = pats[in[r].srcIdx];
    CHECK(col(t, "jecPt", r) == Approx(p.pt()).epsilon(1e-6));
    CHECK(col(t, "area", r) == Approx(p.jetArea()).epsilon(1e-6));
    CHECK(col(t, "isCentral", r) == (std::abs(p.eta()) < 1 ? 1 : 0));
    CHECK(col(t, "idx", r) == 7);
  }
  CHECK(col(t, "jecPt", 2) == Approx(140).epsilon(1e-6));  // srcIdx 4, not row 2
  CHECK(col(t, "jerFactor", 0) == 1.0);
  CHECK(col(t, "jerFactor", 1) == Approx(1.07).epsilon(1e-6));
  // srcIdx outside the source collection is an error.
  std::vector<pat::Jet> few(pats.begin(), pats.begin() + 2);
  CHECK_THROWS_AS(tester.test(std::make_pair(putJ, std::make_unique<EECJetCollection>(jets())),
                              std::make_pair(putP, std::make_unique<std::vector<pat::Jet>>(few))),
                  cms::Exception);
}

TEST_CASE("EECJetExtensionTableProducer: configuration errors", "[modules][table]") {
  for (const std::string& v :
       {"name = cms.string('a'), expr = cms.string('pt'), type = cms.string('double')",
        "name = cms.string('jerFactor'), expr = cms.string('pt'), type = cms.string('float')",
        "name = cms.string('a'), expr = cms.string('noSuchMethod()'), type = cms.string('float')"}) {
    edm::test::TestProcessor::Config config{
        kHeader +
        "process.toTest = cms.EDProducer('EECJetExtensionTableProducer', src = cms.InputTag('jets'), jets = "
        "cms.InputTag('pat'), name = cms.string('RecoJet'), variables = cms.VPSet(cms.PSet(" +
        v + ", doc = cms.string(''), precision = cms.int32(-1))))\nprocess.moduleToTest(process.toTest)\n"};
    config.produces<EECJetCollection>("jets");
    config.produces<std::vector<pat::Jet>>("pat");
    CHECK_THROWS(edm::test::TestProcessor(config));
  }
}

TEST_CASE("PATJetJECProducer: re-applied compound JEC, JES uncertainty, pt order", "[modules][jec]") {
  const std::string file =
      "/cvmfs/cms-griddata.cern.ch/cat/metadata/JME/Run3-22EFGSep23-Summer22EE-NanoAODv12/2026-06-05/jet_jerc.json.gz";
  const std::string key = "Summer22EE_22Sep2023_V4_MC_L1L2L3Res_AK4PFPuppi",
                    unc = "Summer22EE_22Sep2023_V4_MC_Total_AK4PFPuppi";
  edm::test::TestProcessor::Config config{
      kHeader +
      "process.toTest = cms.EDProducer('PATJetJECProducer', src = cms.InputTag('pat'), rho = cms.InputTag('rho'), "
      "correctionFile = cms.string('" +
      file + "'), key = cms.string('" + key + "'), uncKey = cms.string('" + unc +
      "'), jetIdFile = cms.string(''), jetIdType = cms.string(''), sortByPt = cms.bool(True))\nprocess.moduleToTest(process.toTest)\n"};
  auto putP = config.produces<std::vector<pat::Jet>>("pat");
  auto putR = config.produces<double>("rho");
  edm::test::TestProcessor tester(config);
  auto cs = correction::CorrectionSet::from_file(file);
  // Raw jets (no JEC levels stored): 30 GeV at eta 0.5 and 60 GeV at eta -2.0; the corrected order is by pt.
  std::vector<pat::Jet> raw(2);
  raw[0].setP4(reco::LeafCandidate::PolarLorentzVector(30, 0.5, 0.1, 5));
  raw[0].setJetArea(0.5);
  raw[1].setP4(reco::LeafCandidate::PolarLorentzVector(60, -2.0, 1.0, 8));
  raw[1].setJetArea(0.45);
  const double rho = 25;
  auto ev = tester.test(std::make_pair(putP, std::make_unique<std::vector<pat::Jet>>(raw)),
                        std::make_pair(putR, std::make_unique<double>(rho)));
  const auto& out = *ev.get<std::vector<pat::Jet>>();
  REQUIRE(out.size() == 2);
  CHECK(out[0].userInt("srcIdx") == 1);  // 60 GeV raw jet first
  for (const auto& j : out) {
    const auto& r = raw[j.userInt("srcIdx")];
    const double c = cs->compound().at(key)->evaluate({r.jetArea(), r.eta(), r.pt(), rho});
    REQUIRE(std::abs(c - 1) > 1e-3);  // the correction is not trivial
    CHECK(j.pt() == Approx(r.pt() * c).epsilon(1e-12));
    CHECK(j.mass() == Approx(r.mass() * c).epsilon(1e-9));
    CHECK(j.eta() == Approx(r.eta()).epsilon(1e-12));
    CHECK(j.userFloat("rawPt") == Approx(r.pt()).epsilon(1e-6));
    CHECK(j.userFloat("jecFactor") == Approx(c).epsilon(1e-6));
    CHECK(j.userFloat("jesUncTotal") == Approx(cs->at(unc)->evaluate({j.eta(), j.pt()})).epsilon(1e-6));
    CHECK(j.userInt("jetId") == 0);
  }
  CHECK(out[0].pt() > out[1].pt());
}

TEST_CASE("PATJetJECProducer: sortByPt false keeps the source order", "[modules][jec]") {
  const std::string file =
      "/cvmfs/cms-griddata.cern.ch/cat/metadata/JME/Run3-22EFGSep23-Summer22EE-NanoAODv12/2026-06-05/fatJet_jerc.json.gz";
  const std::string key = "Summer22EE_22Sep2023_V4_MC_L1L2L3Res_AK8PFPuppi";
  edm::test::TestProcessor::Config config{
      kHeader +
      "process.toTest = cms.EDProducer('PATJetJECProducer', src = cms.InputTag('pat'), rho = cms.InputTag('rho'), "
      "correctionFile = cms.string('" +
      file + "'), key = cms.string('" + key +
      "'), uncKey = cms.string(''), jetIdFile = cms.string(''), jetIdType = cms.string(''), sortByPt = cms.bool(False))\n"
      "process.moduleToTest(process.toTest)\n"};
  auto putP = config.produces<std::vector<pat::Jet>>("pat");
  auto putR = config.produces<double>("rho");
  edm::test::TestProcessor tester(config);
  auto cs = correction::CorrectionSet::from_file(file);
  // Source not ordered by pt: 250, 400, 300 GeV.
  std::vector<pat::Jet> raw(3);
  const double pts[3] = {250, 400, 300};
  for (std::size_t i = 0; i < raw.size(); ++i) {
    raw[i].setP4(reco::LeafCandidate::PolarLorentzVector(pts[i], -1.0 + 0.8 * i, 0.3 * i, 60));
    raw[i].setJetArea(2.0);
  }
  auto ev = tester.test(std::make_pair(putP, std::make_unique<std::vector<pat::Jet>>(raw)),
                        std::make_pair(putR, std::make_unique<double>(20.0)));
  const auto& out = *ev.get<std::vector<pat::Jet>>();
  REQUIRE(out.size() == 3);
  for (std::size_t i = 0; i < out.size(); ++i) {
    CHECK(out[i].userInt("srcIdx") == int(i));
    CHECK(out[i].eta() == Approx(raw[i].eta()).epsilon(1e-12));
    CHECK(out[i].pt() == Approx(pts[i] * cs->compound().at(key)->evaluate({2.0, raw[i].eta(), pts[i], 20.0})).epsilon(1e-12));
  }
  CHECK(out[1].pt() > out[0].pt());  // a pt sort would have moved this jet first
}

TEST_CASE("PATJetJECProducer: data keys take the run number", "[modules][jec]") {
  const std::string file =
      "/cvmfs/cms-griddata.cern.ch/cat/metadata/JME/Run3-22EFGSep23-Summer22EE-NanoAODv12/2026-06-05/jet_jerc.json.gz";
  const std::string key = "Summer22EE_22Sep2023_V4_DATA_L1L2L3Res_AK4PFPuppi";
  edm::test::TestProcessor::Config config{
      kHeader +
      "process.toTest = cms.EDProducer('PATJetJECProducer', src = cms.InputTag('pat'), rho = cms.InputTag('rho'), "
      "correctionFile = cms.string('" +
      file + "'), key = cms.string('" + key +
      "'), uncKey = cms.string(''), jetIdFile = cms.string(''), jetIdType = cms.string(''), sortByPt = cms.bool(False))\n"
      "process.moduleToTest(process.toTest)\n"};
  auto putP = config.produces<std::vector<pat::Jet>>("pat");
  auto putR = config.produces<double>("rho");
  edm::test::TestProcessor tester(config);
  auto cs = correction::CorrectionSet::from_file(file);
  std::vector<pat::Jet> raw(1);
  raw[0].setP4(reco::LeafCandidate::PolarLorentzVector(40, 1.0, 0.1, 5));
  raw[0].setJetArea(0.5);
  for (unsigned run : {360000u, 362500u}) {
    tester.setRunNumber(run);
    auto ev = tester.test(std::make_pair(putP, std::make_unique<std::vector<pat::Jet>>(raw)),
                          std::make_pair(putR, std::make_unique<double>(20.0)));
    const auto& j = ev.get<std::vector<pat::Jet>>()->at(0);
    CHECK(j.pt() == Approx(40 * cs->compound().at(key)->evaluate({0.5, 1.0, 40.0, 20.0, double(run)})).epsilon(1e-12));
    CHECK(!j.hasUserFloat("jesUncTotal"));
  }
}

TEST_CASE("EECJetExtensionTableProducer: taggedVariables from the re-tagged copy at srcIdx", "[modules][table]") {
  edm::test::TestProcessor::Config config{
      kHeader +
      "process.toTest = cms.EDProducer('EECJetExtensionTableProducer', src = cms.InputTag('jets'), jets = "
      "cms.InputTag('pat'), name = cms.string('RecoJet'), variables = cms.VPSet(cms.PSet(name = cms.string('a'), expr "
      "= "
      "cms.string('jetArea()'), type = cms.string('float'), doc = cms.string(''), precision = cms.int32(-1))), "
      "taggedJets = cms.InputTag('tagged'), taggedVariables = cms.VPSet(cms.PSet(name = cms.string('ta'), expr = "
      "cms.string('jetArea()'), type = cms.string('float'), doc = cms.string(''), precision = "
      "cms.int32(-1))))\nprocess.moduleToTest(process.toTest)\n"};
  auto putJ = config.produces<EECJetCollection>("jets");
  auto putP = config.produces<std::vector<pat::Jet>>("pat");
  auto putT = config.produces<std::vector<pat::Jet>>("tagged");
  edm::test::TestProcessor tester(config);
  std::vector<pat::Jet> pats(5), tagged(5);
  for (std::size_t i = 0; i < pats.size(); ++i) {
    pats[i].setP4(reco::LeafCandidate::PolarLorentzVector(100 + 10 * i, 0.1 * i, 0.2 * i, 10));
    pats[i].setJetArea(0.4 + 0.01 * i);
    tagged[i] = pats[i];
    tagged[i].setP4(pats[i].p4() * 1.05);  // other JECs, same direction
    tagged[i].setJetArea(1.0 + i);
  }
  auto ev = tester.test(std::make_pair(putJ, std::make_unique<EECJetCollection>(jets())),
                        std::make_pair(putP, std::make_unique<std::vector<pat::Jet>>(pats)),
                        std::make_pair(putT, std::make_unique<std::vector<pat::Jet>>(tagged)));
  const auto& t = *ev.get<nanoaod::FlatTable>();
  const auto in = jets();  // srcIdx 0, 1, 4
  for (unsigned r = 0; r < 3; ++r) {
    CHECK(col(t, "a", r) == Approx(pats[in[r].srcIdx].jetArea()).epsilon(1e-6));
    CHECK(col(t, "ta", r) == Approx(1.0 + in[r].srcIdx).epsilon(1e-6));
  }
  // A re-tagged collection in another order, or of another size, is an error.
  std::vector<pat::Jet> swapped = tagged;
  std::swap(swapped[0], swapped[1]);
  CHECK_THROWS_AS(tester.test(std::make_pair(putJ, std::make_unique<EECJetCollection>(jets())),
                              std::make_pair(putP, std::make_unique<std::vector<pat::Jet>>(pats)),
                              std::make_pair(putT, std::make_unique<std::vector<pat::Jet>>(swapped))),
                  cms::Exception);
  CHECK_THROWS_AS(
      tester.test(std::make_pair(putJ, std::make_unique<EECJetCollection>(jets())),
                  std::make_pair(putP, std::make_unique<std::vector<pat::Jet>>(pats)),
                  std::make_pair(putT, std::make_unique<std::vector<pat::Jet>>(tagged.begin(), tagged.begin() + 4))),
      cms::Exception);
}

TEST_CASE("EECJetOverlapProducer: per-channel flags and veto columns, jets kept", "[modules][veto]") {
  edm::test::TestProcessor::Config config{
      kHeader +
      "process.toTest = cms.EDProducer('EECJetOverlapProducer', src = cms.InputTag('jets'), channels = "
      "cms.vstring('Zmumu', 'GammaJets'), vetoSrcs = cms.VInputTag('mu', 'pho'), vetoDR = cms.double(0.8), name = "
      "cms.string('RecoJet'))\nprocess.moduleToTest(process.toTest)\n"};
  auto putJ = config.produces<EECJetCollection>("jets");
  auto putM = config.produces<std::vector<reco::LeafCandidate>>("mu");
  auto putP = config.produces<std::vector<reco::LeafCandidate>>("pho");
  edm::test::TestProcessor tester(config);
  // jets(): (0.3, 0.2), (-1.9, 2.8), (2.2, -1.0). A muon at dR 0.5 from jet 0; a photon at dR 0.79 from jet 1 (wrapping
  // in phi) and one at dR 0.81 from jet 2.
  std::vector<reco::LeafCandidate> mu(1), pho(2);
  mu[0].setP4(reco::LeafCandidate::PolarLorentzVector(50, 0.6, 0.6, 0.1));
  pho[0].setP4(reco::LeafCandidate::PolarLorentzVector(50, -1.9, 2.8 + 0.79 - 2 * M_PI, 0));
  pho[1].setP4(reco::LeafCandidate::PolarLorentzVector(50, 2.2 + 0.81, -1.0, 0));
  auto ev = tester.test(std::make_pair(putJ, std::make_unique<EECJetCollection>(jets())),
                        std::make_pair(putM, std::make_unique<std::vector<reco::LeafCandidate>>(mu)),
                        std::make_pair(putP, std::make_unique<std::vector<reco::LeafCandidate>>(pho)));
  CHECK(*ev.get<std::vector<bool>>("Zmumu") == std::vector<bool>{true, false, false});
  CHECK(*ev.get<std::vector<bool>>("GammaJets") == std::vector<bool>{false, true, false});
  const auto& t = *ev.get<nanoaod::FlatTable>();
  CHECK(t.name() == "RecoJet");
  CHECK(t.extension());
  REQUIRE(t.nRows() == 3);
  for (unsigned r = 0; r < 3; ++r) {
    CHECK(col(t, "vetoZmumu", r) == (r == 0 ? 1 : 0));
    CHECK(col(t, "vetoGammaJets", r) == (r == 1 ? 1 : 0));
  }
}

TEST_CASE("BackToBackSelector: highest-pt object, channel flag, veto flags", "[modules][b2b]") {
  edm::test::TestProcessor::Config config{
      kHeader +
      "process.toTest = cms.EDProducer('BackToBackSelector', src = cms.InputTag('jets'), vetoFlags = "
      "cms.InputTag('veto'), objects = cms.InputTag('objects'), flag = cms.InputTag('flag'), dPhiMin = "
      "cms.double(2.8), asymmetryMax = cms.double(0.3), extraJetAlphaMax = cms.double(-1))\n"
      "process.moduleToTest(process.toTest)\n"};
  auto putJ = config.produces<EECJetCollection>("jets");
  auto putV = config.produces<std::vector<bool>>("veto");
  auto putO = config.produces<std::vector<reco::LeafCandidate>>("objects");
  auto putF = config.produces<bool>("flag");
  edm::test::TestProcessor tester(config);
  // The pt-400 object at phi -2.9 is used (the pt-100 one at phi 0.2 is aligned with jet 0): jet 0 (pt 450, phi 0.2)
  // has dphi 3.1 and asymmetry 50/850.
  std::vector<reco::LeafCandidate> objs(2);
  objs[0].setP4(reco::LeafCandidate::PolarLorentzVector(100, 0.0, 0.2, 0));
  objs[1].setP4(reco::LeafCandidate::PolarLorentzVector(400, 0.0, -2.9, 91));
  auto run = [&](std::vector<bool> veto, bool flag, std::vector<reco::LeafCandidate> o) {
    auto ev = tester.test(std::make_pair(putJ, std::make_unique<EECJetCollection>(jets())),
                          std::make_pair(putV, std::make_unique<std::vector<bool>>(veto)),
                          std::make_pair(putO, std::make_unique<std::vector<reco::LeafCandidate>>(o)),
                          std::make_pair(putF, std::make_unique<bool>(flag)));
    return std::make_pair(*ev.get<bool>(), *ev.get<std::vector<bool>>("jets"));
  };
  CHECK(run({false, false, false}, true, objs) == std::make_pair(true, std::vector<bool>{true, false, false}));
  CHECK(run({false, false, false}, false, objs) == std::make_pair(false, std::vector<bool>{false, false, false}));
  // Jet 0 vetoed: jet 1 (phi 2.8) is 0.58 from the object in phi.
  CHECK(run({true, false, false}, true, objs) == std::make_pair(false, std::vector<bool>{false, false, false}));
  CHECK(run({false, false, false}, true, {}) == std::make_pair(false, std::vector<bool>{false, false, false}));
}

TEST_CASE("BackToBackSelector: extra-jet veto on a separate (AK4) collection", "[modules][b2b]") {
  auto cfg = [](double alpha, bool withExtra) {
    return kHeader +
           "process.toTest = cms.EDProducer('BackToBackSelector', src = cms.InputTag('jets'), vetoFlags = "
           "cms.InputTag('veto'), objects = cms.InputTag('objects'), flag = cms.InputTag('flag'), dPhiMin = "
           "cms.double(2.8), asymmetryMax = cms.double(0.3), extraJetAlphaMax = cms.double(" +
           std::to_string(alpha) + ")" + (withExtra ? ", extraJets = cms.InputTag('ak4')" : "") +
           ", vetoObjects = cms.InputTag('leptons'), extraJetPtMin = cms.double(20), extraJetAbsEtaMax = "
           "cms.double(2.4), extraJetDRJet = cms.double(1.2), extraJetDRLepton = cms.double(0.4))\n"
           "process.moduleToTest(process.toTest)\n";
  };
  CHECK_THROWS(edm::test::TestProcessor(edm::test::TestProcessor::Config{cfg(0.3, false)}));
  const double alpha = GENERATE(-1.0, 0.3);
  edm::test::TestProcessor::Config config{cfg(alpha, true)};
  auto putJ = config.produces<EECJetCollection>("jets");
  auto putV = config.produces<std::vector<bool>>("veto");
  auto putO = config.produces<std::vector<reco::LeafCandidate>>("objects");
  auto putF = config.produces<bool>("flag");
  auto putA = config.produces<std::vector<reco::LeafCandidate>>("ak4");
  auto putL = config.produces<std::vector<reco::LeafCandidate>>("leptons");
  edm::test::TestProcessor tester(config);
  // Object pt 400 at phi -2.9: jet 0 (pt 450, eta 0.3, phi 0.2) is selected; alpha 0.3 -> AK4 jets with pt >= 120 veto.
  std::vector<reco::LeafCandidate> objs(1), leptons(1);
  objs[0].setP4(reco::LeafCandidate::PolarLorentzVector(400, 0.0, -2.9, 91));
  leptons[0].setP4(reco::LeafCandidate::PolarLorentzVector(200, -1.0, -2.9, 0));
  auto run = [&](double pt, double eta, double phi) {
    std::vector<reco::LeafCandidate> ak4(1);
    ak4[0].setP4(reco::LeafCandidate::PolarLorentzVector(pt, eta, phi, 5));
    auto ev = tester.test(std::make_pair(putJ, std::make_unique<EECJetCollection>(jets())),
                          std::make_pair(putV, std::make_unique<std::vector<bool>>(3, true)),
                          std::make_pair(putO, std::make_unique<std::vector<reco::LeafCandidate>>(objs)),
                          std::make_pair(putF, std::make_unique<bool>(true)),
                          std::make_pair(putA, std::make_unique<std::vector<reco::LeafCandidate>>(ak4)),
                          std::make_pair(putL, std::make_unique<std::vector<reco::LeafCandidate>>(leptons)));
    return *ev.get<bool>();
  };
  // The AK8 jets 1 and 2 are vetoed (lepton overlap flags), except jet 0, so only the AK4 collection can veto.
  auto runOnlyJet0 = [&](double pt, double eta, double phi) {
    std::vector<reco::LeafCandidate> ak4(1);
    ak4[0].setP4(reco::LeafCandidate::PolarLorentzVector(pt, eta, phi, 5));
    auto ev = tester.test(std::make_pair(putJ, std::make_unique<EECJetCollection>(jets())),
                          std::make_pair(putV, std::make_unique<std::vector<bool>>(std::vector<bool>{false, true, true})),
                          std::make_pair(putO, std::make_unique<std::vector<reco::LeafCandidate>>(objs)),
                          std::make_pair(putF, std::make_unique<bool>(true)),
                          std::make_pair(putA, std::make_unique<std::vector<reco::LeafCandidate>>(ak4)),
                          std::make_pair(putL, std::make_unique<std::vector<reco::LeafCandidate>>(leptons)));
    return *ev.get<bool>();
  };
  CHECK_FALSE(run(130, 0.0, -1.5));  // all AK8 jets vetoed: nothing selected
  CHECK(runOnlyJet0(119, 0.0, -1.5) == true);
  CHECK(runOnlyJet0(130, 0.3, 1.0) == true);    // dR 0.8 from jet 0: ignored
  CHECK(runOnlyJet0(130, -1.0, -2.7) == true);  // dR 0.2 from the lepton: ignored
  CHECK(runOnlyJet0(130, 0.0, -1.5) == (alpha < 0));
}

TEST_CASE("EECJetBackToBackVariableTableProducer: dPhi, asymmetry and alpha for every jet", "[modules][b2b]") {
  edm::test::TestProcessor::Config config{
      kHeader +
      "process.toTest = cms.EDProducer('EECJetBackToBackVariableTableProducer', src = cms.InputTag('jets'), objects = "
      "cms.InputTag('objects'), flag = cms.InputTag('flag'), extraJets = cms.InputTag('ak4'), vetoObjects = "
      "cms.InputTag('leptons'), name = cms.string('RecoJet'), channel = cms.string('Zmumu'))\n"
      "process.moduleToTest(process.toTest)\n"};
  auto putJ = config.produces<EECJetCollection>("jets");
  auto putO = config.produces<std::vector<reco::LeafCandidate>>("objects");
  auto putF = config.produces<bool>("flag");
  auto putA = config.produces<std::vector<reco::LeafCandidate>>("ak4");
  auto putL = config.produces<std::vector<reco::LeafCandidate>>("leptons");
  edm::test::TestProcessor tester(config);
  // jets(): (pt 450, eta 0.3, phi 0.2), ...; object pt 400 at phi -2.9; one AK4 jet of pt 130 at (-1.9, 2.0), 0.8 from jet 1 (ignored there) and far from the others.
  std::vector<reco::LeafCandidate> objs(2), ak4(1), leptons;
  objs[0].setP4(reco::LeafCandidate::PolarLorentzVector(100, 0.0, 0.2, 0));
  objs[1].setP4(reco::LeafCandidate::PolarLorentzVector(400, 0.0, -2.9, 91));
  ak4[0].setP4(reco::LeafCandidate::PolarLorentzVector(130, -1.9, 2.0, 5));
  auto run = [&](bool flag, std::vector<reco::LeafCandidate> o) {
    return tester.test(std::make_pair(putJ, std::make_unique<EECJetCollection>(jets())),
                       std::make_pair(putO, std::make_unique<std::vector<reco::LeafCandidate>>(o)),
                       std::make_pair(putF, std::make_unique<bool>(flag)),
                       std::make_pair(putA, std::make_unique<std::vector<reco::LeafCandidate>>(ak4)),
                       std::make_pair(putL, std::make_unique<std::vector<reco::LeafCandidate>>(leptons)));
  };
  const auto j = jets();
  auto ev = run(true, objs);
  const auto& t = *ev.get<nanoaod::FlatTable>();
  REQUIRE(t.nRows() == j.size());
  CHECK(t.extension());
  for (unsigned r = 0; r < j.size(); ++r) {
    CHECK(col(t, "dPhiZmumu", r) == Approx(std::abs(std::remainder(j[r].phi + 2.9, 2 * M_PI))));
    CHECK(col(t, "asymZmumu", r) == Approx(std::abs(j[r].pt - 400) / (j[r].pt + 400)));
  }
  CHECK(col(t, "alphaZmumu", 0) == Approx(130.0 / 400));
  CHECK(col(t, "alphaZmumu", 1) == 0);
  CHECK(col(t, "alphaZmumu", 2) == Approx(130.0 / 400));
  for (bool flag : {false, true}) {
    auto e2 = run(flag, flag ? std::vector<reco::LeafCandidate>{} : objs);
    const auto& t2 = *e2.get<nanoaod::FlatTable>();
    for (unsigned r = 0; r < j.size(); ++r)
      for (auto n : {"dPhiZmumu", "asymZmumu", "alphaZmumu"})
        CHECK(std::isnan(col(t2, n, r)));  // flag false, or no object
  }
}

TEST_CASE("BackToBackSelector: a leading jet without constituents blocks the selection", "[modules][b2b]") {
  edm::test::TestProcessor::Config config{
      kHeader +
      "process.toTest = cms.EDProducer('BackToBackSelector', src = cms.InputTag('jets'), vetoFlags = "
      "cms.InputTag('veto'), objects = cms.InputTag('objects'), flag = cms.InputTag('flag'), dPhiMin = "
      "cms.double(2.8), asymmetryMax = cms.double(0.3), extraJetAlphaMax = cms.double(-1), emptyJets = "
      "cms.InputTag('raw'), vetoObjects = "
      "cms.InputTag('leptons'), vetoDR = cms.double(0.8), ptMin = cms.double(200), absEtaMax = cms.double(2.4), "
      "idMask = cms.uint32(3))\nprocess.moduleToTest(process.toTest)\n"};
  auto putJ = config.produces<EECJetCollection>("jets");
  auto putV = config.produces<std::vector<bool>>("veto");
  auto putO = config.produces<std::vector<reco::LeafCandidate>>("objects");
  auto putF = config.produces<bool>("flag");
  auto putR = config.produces<EECJetCollection>("raw");
  auto putL = config.produces<std::vector<reco::LeafCandidate>>("leptons");
  edm::test::TestProcessor tester(config);
  std::vector<reco::LeafCandidate> objs(1), leptons(1);
  objs[0].setP4(reco::LeafCandidate::PolarLorentzVector(400, 0.0, -2.9, 91));
  leptons[0].setP4(reco::LeafCandidate::PolarLorentzVector(200, -1.0, -2.9, 0));
  // jets()[0] (pt 450, phi 0.2) is the back-to-back jet; the raw collection adds an empty jet.
  auto run = [&](double emptyPt, double emptyEta, double emptyPhi) {
    auto raw = jets();
    EECJet e;
    e.pt = emptyPt;
    e.eta = emptyEta;
    e.phi = emptyPhi;
    e.jetIdBits = 3;
    raw.push_back(e);
    auto ev = tester.test(std::make_pair(putJ, std::make_unique<EECJetCollection>(jets())),
                          std::make_pair(putV, std::make_unique<std::vector<bool>>(3, false)),
                          std::make_pair(putO, std::make_unique<std::vector<reco::LeafCandidate>>(objs)),
                          std::make_pair(putF, std::make_unique<bool>(true)),
                          std::make_pair(putR, std::make_unique<EECJetCollection>(raw)),
                          std::make_pair(putL, std::make_unique<std::vector<reco::LeafCandidate>>(leptons)));
    return *ev.get<bool>();
  };
  CHECK(run(440, 0.0, 1.5));         // the empty jet is softer than jet 0
  CHECK_FALSE(run(460, 0.0, 1.5));   // it would lead
  CHECK(run(460, -1.0, -2.6));       // it overlaps the lepton, so the channel ignores it
  CHECK(run(460, 2.6, 1.5));         // outside |eta| < 2.4
}

TEST_CASE("EECJetMaskSelector and EECJetFlagTableProducer", "[modules][b2b]") {
  {
    edm::test::TestProcessor::Config config{
        kHeader +
        "process.toTest = cms.EDProducer('EECJetMaskSelector', src = cms.InputTag('jets'), masks = "
        "cms.VInputTag('mmu', 'mee'), channels = cms.vstring('Zmumu', 'Zee'))\nprocess.moduleToTest(process.toTest)\n"};
    auto putJ = config.produces<EECJetCollection>("jets");
    auto putA = config.produces<std::vector<bool>>("mmu");
    auto putB = config.produces<std::vector<bool>>("mee");
    edm::test::TestProcessor tester(config);
    auto ev = tester.test(std::make_pair(putJ, std::make_unique<EECJetCollection>(jets())),
                          std::make_pair(putA, std::make_unique<std::vector<bool>>(std::vector<bool>{false, true, false})),
                          std::make_pair(putB, std::make_unique<std::vector<bool>>(std::vector<bool>{false, true, true})));
    const auto& out = *ev.get<EECJetCollection>();
    REQUIRE(out.size() == 2);
    CHECK(out[0].srcIdx == 1);
    CHECK(out[1].srcIdx == 4);
    CHECK(out[1].pt == 120);
    CHECK(*ev.get<std::vector<bool>>("Zmumu") == std::vector<bool>{true, false});
    CHECK(*ev.get<std::vector<bool>>("Zee") == std::vector<bool>{true, true});
    CHECK_THROWS(tester.test(std::make_pair(putJ, std::make_unique<EECJetCollection>(jets())),
                             std::make_pair(putA, std::make_unique<std::vector<bool>>(std::vector<bool>{true})),
                             std::make_pair(putB, std::make_unique<std::vector<bool>>(std::vector<bool>(3, false)))));
  }
  edm::test::TestProcessor::Config config{
      kHeader +
      "process.toTest = cms.EDProducer('EECJetFlagTableProducer', src = cms.InputTag('jets'), flags = "
      "cms.VInputTag('f'), columns = cms.vstring('b2bZmumu'), docs = cms.vstring('d'), name = cms.string('RecoJet'))"
      "\nprocess.moduleToTest(process.toTest)\n"};
  auto putJ = config.produces<EECJetCollection>("jets");
  auto putF = config.produces<std::vector<bool>>("f");
  edm::test::TestProcessor tester(config);
  auto ev = tester.test(std::make_pair(putJ, std::make_unique<EECJetCollection>(jets())),
                        std::make_pair(putF, std::make_unique<std::vector<bool>>(std::vector<bool>{true, false, true})));
  const auto& t = *ev.get<nanoaod::FlatTable>();
  CHECK(t.name() == "RecoJet");
  CHECK(t.extension());
  REQUIRE(t.nRows() == 3);
  CHECK(col(t, "b2bZmumu", 0) == 1);
  CHECK(col(t, "b2bZmumu", 1) == 0);
  CHECK(col(t, "b2bZmumu", 2) == 1);
  CHECK_THROWS(tester.test(std::make_pair(putJ, std::make_unique<EECJetCollection>(jets())),
                           std::make_pair(putF, std::make_unique<std::vector<bool>>(std::vector<bool>{true}))));
}

namespace {
  const std::string kJMEDir = "/cvmfs/cms-griddata.cern.ch/cat/metadata/JME/Run3-22EFGSep23-Summer22EE-NanoAODv12/2026-06-05/";

  // A PF pat::Jet with the given energy fractions and multiplicities (no JEC levels: fractions are of its energy).
  pat::Jet pfJet(double pt, double eta, double phi, const jetsetup::JetIdInputs& f) {
    const reco::LeafCandidate::PolarLorentzVector p4(pt, eta, phi, 5);
    reco::PFJet::Specific s;
    const double e = p4.energy();
    s.mChargedHadronEnergy = f.chHEF * e;
    s.mNeutralHadronEnergy = f.neHEF * e;
    s.mChargedEmEnergy = f.chEmEF * e;
    s.mNeutralEmEnergy = f.neEmEF * e;
    s.mMuonEnergy = f.muEF * e;
    s.mChargedMultiplicity = f.chMultiplicity;
    s.mNeutralMultiplicity = f.neMultiplicity;
    return pat::Jet(reco::PFJet(reco::Particle::LorentzVector(p4), reco::Particle::Point(), s));
  }

  jetsetup::JetIdInputs goodJet(double eta = 0.5) { return {eta, 0.5, 0.2, 0.1, 0.1, 0.0, 10, 5}; }
}  // namespace

TEST_CASE("JetId: JME correctionlib criteria, including where PFJetIDSelectionFunctor differs", "[modules][jetid]") {
  const jetsetup::JetId id(kJMEDir + "jetid.json.gz", "AK8PUPPI");
  CHECK(id.bits(goodJet()) == 3u);
  auto f = goodJet();
  f.neHEF = 0.95;  // JME: < 0.99 for both; CMSSW_15_0_22 functor TightLepVeto keeps < 0.90
  f.chHEF = 0.3;
  CHECK(id.bits(f) == 3u);
  f = goodJet();
  f.muEF = 0.85;
  f.chHEF = 0.2;
  CHECK(id.bits(f) == 1u);
  f = goodJet();
  f.chEmEF = 0.85;
  f.chHEF = 0.02;
  f.neHEF = 0.02;
  f.neEmEF = 0.05;
  CHECK(id.bits(f) == 1u);
  f = goodJet(2.65);  // lepton veto still applies for 2.6 <= |eta| < 2.7 (not in the functor)
  f.chEmEF = 0.85;
  f.chHEF = 0.02;
  f.neHEF = 0.02;
  f.neEmEF = 0.05;
  CHECK(id.bits(f) == 1u);
  f = goodJet();
  f.chHEF = 0.005;
  CHECK(id.bits(f) == 0u);
  f = goodJet();
  f.neEmEF = 0.95;
  CHECK(id.bits(f) == 0u);
  f = goodJet();
  f.chMultiplicity = 0;
  CHECK(id.bits(f) == 0u);
  f = goodJet();  // multiplicity = charged + neutral >= 2
  f.chMultiplicity = 1;
  f.neMultiplicity = 1;
  CHECK(id.bits(f) == 3u);
  f.neMultiplicity = 0;
  CHECK(id.bits(f) == 0u);
  CHECK(jetsetup::JetId("", "AK8PUPPI").bits(goodJet()) == 0u);
}

TEST_CASE("JetId: a pat::Jet without PF specific gets only the no-PF bit", "[modules][jetid]") {
  const jetsetup::JetId id(kJMEDir + "jetid.json.gz", "AK8PUPPI");
  const pat::Jet pf = pfJet(300, 0.5, 0.1, goodJet());
  CHECK(id.bits(pf) == 3u);
  const pat::Jet noPF;
  REQUIRE(!noPF.isPFJet());
  CHECK(id.bits(noPF) == jetsetup::kNoPFSpecific);
  CHECK((id.bits(noPF) & 3u) == 0u);
  CHECK(jetsetup::JetId("", "AK8PUPPI").bits(noPF) == 0u);  // jet ID disabled
}

TEST_CASE("PATJetJECProducer: jetId from the correctionlib jet ID on raw fractions", "[modules][jec][jetid]") {
  edm::test::TestProcessor::Config config{
      kHeader +
      "process.toTest = cms.EDProducer('PATJetJECProducer', src = cms.InputTag('pat'), rho = cms.InputTag('rho'), "
      "correctionFile = cms.string('" +
      kJMEDir + "jet_jerc.json.gz'), key = cms.string('Summer22EE_22Sep2023_V4_MC_L1L2L3Res_AK4PFPuppi'), "
      "uncKey = cms.string(''), jetIdFile = cms.string('" +
      kJMEDir +
      "jetid.json.gz'), jetIdType = cms.string('AK4PUPPI'), sortByPt = cms.bool(False))\n"
      "process.moduleToTest(process.toTest)\n"};
  auto putP = config.produces<std::vector<pat::Jet>>("pat");
  auto putR = config.produces<double>("rho");
  edm::test::TestProcessor tester(config);
  auto mu = goodJet();
  mu.muEF = 0.85;
  mu.chHEF = 0.2;
  std::vector<pat::Jet> raw{pfJet(80, 0.5, 0.1, goodJet()), pfJet(70, -0.3, 2.0, mu)};
  for (auto& j : raw)
    j.setJetArea(0.5);
  auto ev = tester.test(std::make_pair(putP, std::make_unique<std::vector<pat::Jet>>(raw)),
                        std::make_pair(putR, std::make_unique<double>(20.0)));
  const auto& out = *ev.get<std::vector<pat::Jet>>();
  REQUIRE(out.size() == 2);
  // Corrected by more than 6%: muEF of the corrected energy (0.85 / c < 0.8) would pass the lepton veto.
  REQUIRE(out[1].pt() / 70 > 0.85 / 0.8);
  CHECK(out[0].userInt("jetId") == 3);
  CHECK(out[1].userInt("jetId") == 1);
}

TEST_CASE("JetVetoMapFlagProducer: event veto from selected jets in vetoed bins", "[modules][vetomap]") {
  const std::string file = kJMEDir + "jetvetomaps.json.gz", key = "Summer22EE_23Sep2023_RunEFG_V1";
  auto map = correction::CorrectionSet::from_file(file)->at(key);
  double vEta = 99, vPhi = 0, oEta = 99, oPhi = 0;
  for (double eta = -2.3; eta < 2.3 && (vEta == 99 || oEta == 99); eta += 0.05)
    for (double phi = -3.1; phi < 3.1; phi += 0.05) {
      const bool vetoed = map->evaluate({std::string("jetvetomap"), eta, phi}) != 0;
      if (vetoed && vEta == 99)
        vEta = eta, vPhi = phi;
      if (!vetoed && oEta == 99)
        oEta = eta, oPhi = phi;
    }
  REQUIRE(vEta != 99);
  REQUIRE(oEta != 99);
  edm::test::TestProcessor::Config config{
      kHeader + "process.toTest = cms.EDProducer('JetVetoMapFlagProducer', src = cms.InputTag('pat'), "
                "correctionFile = cms.string('" +
      file + "'), key = cms.string('" + key +
      "'), mapType = cms.string('jetvetomap'), ptMin = cms.double(15), emFractionMax = cms.double(0.9), "
      "idMask = cms.uint32(2))\nprocess.moduleToTest(process.toTest)\n"};
  auto putP = config.produces<std::vector<pat::Jet>>("pat");
  edm::test::TestProcessor tester(config);
  auto run = [&](std::vector<pat::Jet> v) {
    return *tester.test(std::make_pair(putP, std::make_unique<std::vector<pat::Jet>>(std::move(v)))).get<bool>();
  };
  auto jet = [](double pt, double eta, double phi, int id, double emFraction) {
    auto f = goodJet(eta);
    f.chEmEF = emFraction / 2;
    f.neEmEF = emFraction / 2;
    f.chHEF = 0.9 - emFraction > 0.05 ? 0.9 - emFraction : 0.05;
    f.neHEF = 0.0;
    auto j = pfJet(pt, eta, phi, f);
    j.addUserInt("jetId", id);
    return j;
  };
  CHECK(run({}));
  CHECK(run({jet(50, oEta, oPhi, 3, 0.2)}));
  CHECK(!run({jet(50, oEta, oPhi, 3, 0.2), jet(50, vEta, vPhi, 3, 0.2)}));
  CHECK(!run({jet(15.5, vEta, vPhi, 2, 0.2)}));
  CHECK(run({jet(15, vEta, vPhi, 3, 0.2)}));    // pt > ptMin required
  CHECK(run({jet(50, vEta, vPhi, 1, 0.2)}));    // no TightLeptonVeto
  CHECK(run({jet(50, vEta, vPhi, 3, 0.92)}));   // electromagnetic jet
}

namespace {
  // pat::MET with Type-1 (default) p4 (t1x, t1y) and raw (rx, ry); the other levels are packed shifts (~1e-4 relative).
  pat::MET makeMET(double t1x, double t1y, double rx, double ry) {
    pat::MET m;
    m.setP4(reco::Candidate::LorentzVector(t1x, t1y, 0, std::hypot(t1x, t1y)));
    m.setCorShift(rx, ry, 0, pat::MET::None);
    m.setCorShift(t1x, t1y, 0, pat::MET::T1);
    return m;
  }
}  // namespace

TEST_CASE("PATMETType1Producer: raw MET minus (full - L1) of the jets above the cuts; raw and Type1 levels kept",
          "[modules][met][type1]") {
  const std::string file = kJMEDir + "jet_jerc.json.gz";
  const std::string l1Key = "Summer22EE_22Sep2023_V4_MC_L1FastJet_AK4PFPuppi",
                    key = "Summer22EE_22Sep2023_V4_MC_L1L2L3Res_AK4PFPuppi";
  edm::test::TestProcessor::Config config{
      kHeader +
      "process.toTest = cms.EDProducer('PATMETType1Producer', met = cms.InputTag('met'), jets = cms.InputTag('jets'), "
      "muons = cms.InputTag('muons'), rho = cms.InputTag('rho'), jecSource = cms.string('correctionlib'), correctionFile = cms.string('" +
      file + "'), l1Key = cms.string('" + l1Key + "'), key = cms.string('" + key +
      "'), applyJER = cms.bool(True), ptMin = cms.double(15), absEtaMax = cms.double(5.2), emFractionMax = "
      "cms.double(0.9))\nprocess.moduleToTest(process.toTest)\n"};
  auto putM = config.produces<std::vector<pat::MET>>("met");
  auto putJ = config.produces<std::vector<pat::Jet>>("jets");
  auto putMu = config.produces<std::vector<pat::Muon>>("muons");
  auto putR = config.produces<double>("rho");
  edm::test::TestProcessor tester(config);
  auto cs = correction::CorrectionSet::from_file(file);
  const double rho = 25;
  auto jet = [&](double pt, double eta, double phi, double jer, bool highEM) {
    auto f = goodJet(eta);
    if (highEM) {
      f.chEmEF = 0.6;
      f.neEmEF = 0.35;
    }
    pat::Jet j = pfJet(pt, eta, phi, f);
    j.setJetArea(0.5);
    j.addUserFloat("jerFactor", jer);
    return j;
  };
  // 1 passes; 2 has a corrected pt below 15; 3 is beyond |eta| 5.2; 4 has EM fraction 0.95; 5 passes with a JER factor.
  std::vector<pat::Jet> jets{jet(60, 0.5, 0.3, 1.0, false), jet(8, 0.2, 1.0, 1.0, false), jet(50, 5.3, 2.0, 1.0, false),
                             jet(70, -1.0, -1.0, 1.0, true), jet(45, -2.0, 2.5, 1.1, false)};
  auto ev = tester.test(std::make_pair(putM, std::make_unique<std::vector<pat::MET>>(
                                                 std::vector<pat::MET>{makeMET(30, 40, 25, 35)})),
                        std::make_pair(putJ, std::make_unique<std::vector<pat::Jet>>(jets)),
                        std::make_pair(putMu, std::make_unique<std::vector<pat::Muon>>()),
                        std::make_pair(putR, std::make_unique<double>(rho)));
  const auto& out = *ev.get<std::vector<pat::MET>>();
  REQUIRE(out.size() == 1);
  double dx = 0, dy = 0;
  for (std::size_t i : {0, 4}) {
    const auto& j = jets[i];
    const double l1 = cs->at(l1Key)->evaluate({0.5, j.eta(), j.pt(), rho});
    const double c = cs->compound().at(key)->evaluate({0.5, j.eta(), j.pt(), rho});
    const double s = j.userFloat("jerFactor");
    const double d = j.pt() * (c * s - l1);
    REQUIRE(std::abs(c * s - l1) > 1e-3);  // a non-trivial shift
    dx += d * std::cos(j.phi());
    dy += d * std::sin(j.phi());
  }
  CHECK(out[0].px() == Approx(25 - dx).epsilon(1e-6));
  CHECK(out[0].py() == Approx(35 - dy).epsilon(1e-6));
  CHECK(out[0].uncorPx() == Approx(25).margin(0.02));
  CHECK(out[0].uncorPy() == Approx(35).margin(0.02));
  CHECK(out[0].corPx(pat::MET::Type1) == Approx(30).margin(0.02));
  CHECK(out[0].corPy(pat::MET::Type1) == Approx(40).margin(0.02));
}

TEST_CASE("PATMETXYCorrectionProducer: correctionlib MET XY correction on the Type-1 MET, data and MC",
          "[modules][met][xy]") {
  const std::string file = kJMEDir + "met_xyCorrections_2022_2022EE.json.gz";
  auto cfg = [&](bool isData) {
    return kHeader +
           "process.toTest = cms.EDProducer('PATMETXYCorrectionProducer', met = cms.InputTag('met'), vertices = "
           "cms.InputTag('pv'), correctionFile = cms.string('" +
           file + "'), metType = cms.string('PuppiMET'), epoch = cms.string('2022EE'), isData = cms.bool(" +
           (isData ? "True" : "False") +
           "), variation = cms.string('nom'), ndofMin = cms.double(4), absZMax = cms.double(24), rhoMax = "
           "cms.double(2))\nprocess.moduleToTest(process.toTest)\n";
  };
  auto cs = correction::CorrectionSet::from_file(file);
  auto vtx = [](double ndof, double z, bool fake) {
    reco::Vertex::Error e;
    return reco::Vertex(reco::Vertex::Point(0, 0, z), e, fake ? 0.0 : 1.0, fake ? 0.0 : ndof, fake ? 0 : 5);
  };
  // Good: ndof 10, z 3; ndof 5, z -20. Not good: ndof 3, |z| 30, rho 3 (x = 3), fake.
  reco::VertexCollection pv{vtx(10, 3, false), vtx(5, -20, false), vtx(3, 0, false), vtx(10, 30, false), vtx(10, 0, true)};
  pv.push_back(reco::Vertex(reco::Vertex::Point(3, 0, 0), reco::Vertex::Error(), 1.0, 10, 5));
  double ptIn = 0, phiIn = 0;
  double out[2];
  for (bool isData : {false, true}) {
    edm::test::TestProcessor::Config config{cfg(isData)};
    auto putM = config.produces<std::vector<pat::MET>>("met");
    auto putV = config.produces<reco::VertexCollection>("pv");
    edm::test::TestProcessor tester(config);
    const auto met = makeMET(30, 40, 25, 35);
    ptIn = met.pt();
    phiIn = met.phi();
    auto ev = tester.test(std::make_pair(putM, std::make_unique<std::vector<pat::MET>>(std::vector<pat::MET>{met})),
                          std::make_pair(putV, std::make_unique<reco::VertexCollection>(pv)));
    const auto& o = (*ev.get<std::vector<pat::MET>>())[0];
    const std::string dt = isData ? "DATA" : "MC";
    const double npv = 2;
    CHECK(o.pt() == Approx(cs->at("met_xy_corrections")->evaluate({"pt", "PuppiMET", "2022EE", dt, "nom", ptIn, phiIn, npv})));
    CHECK(o.phi() == Approx(cs->at("met_xy_corrections")->evaluate({"phi", "PuppiMET", "2022EE", dt, "nom", ptIn, phiIn, npv})));
    CHECK(o.pt() != Approx(ptIn).epsilon(1e-6));
    CHECK(o.uncorPx() == Approx(25).margin(0.02));
    CHECK(o.corPx(pat::MET::Type1) == Approx(30).margin(0.02));
    out[isData] = o.pt();
  }
  CHECK(out[0] != Approx(out[1]).epsilon(1e-9));  // MC and data corrections differ
}

TEST_CASE("PATMETMuonShiftProducer: MET += (original - corrected) over PF muons", "[modules][met][muons]") {
  edm::test::TestProcessor::Config config{
      kHeader +
      "process.toTest = cms.EDProducer('PATMETMuonShiftProducer', met = cms.InputTag('met'), original = "
      "cms.InputTag('orig'), corrected = cms.InputTag('corr'))\nprocess.moduleToTest(process.toTest)\n"};
  auto putM = config.produces<std::vector<pat::MET>>("met");
  auto putO = config.produces<std::vector<pat::Muon>>("orig");
  auto putC = config.produces<std::vector<pat::Muon>>("corr");
  edm::test::TestProcessor tester(config);
  auto mu = [](double pt, double phi, bool pf) {
    pat::Muon m(reco::Muon(-1, reco::Candidate::LorentzVector(reco::Candidate::PolarLorentzVector(pt, 0.2, phi, 0.1057))));
    if (pf)
      m.setType(reco::Muon::PFMuon);
    return m;
  };
  std::vector<pat::Muon> orig{mu(50, 0.3, true), mu(40, 2.0, false)}, corr{mu(55, 0.3, true), mu(35, 2.0, false)};
  auto ev = tester.test(std::make_pair(putM, std::make_unique<std::vector<pat::MET>>(
                                                 std::vector<pat::MET>{makeMET(30, 40, 25, 35)})),
                        std::make_pair(putO, std::make_unique<std::vector<pat::Muon>>(orig)),
                        std::make_pair(putC, std::make_unique<std::vector<pat::Muon>>(corr)));
  const auto& o = (*ev.get<std::vector<pat::MET>>())[0];
  // Only the PF muon: its px changes by (50 - 55) cos(0.3).
  CHECK(o.px() == Approx(30 + (orig[0].px() - corr[0].px())));
  CHECK(o.py() == Approx(40 + (orig[0].py() - corr[0].py())));
  CHECK(std::abs(o.px() - 30) > 1);
  CHECK(o.uncorPx() == Approx(25).margin(0.02));
  CHECK(o.corPx(pat::MET::Type1) == Approx(30).margin(0.02));
  CHECK_THROWS(tester.test(std::make_pair(putM, std::make_unique<std::vector<pat::MET>>(
                                                    std::vector<pat::MET>{makeMET(30, 40, 25, 35)})),
                           std::make_pair(putO, std::make_unique<std::vector<pat::Muon>>(orig)),
                           std::make_pair(putC, std::make_unique<std::vector<pat::Muon>>(std::vector<pat::Muon>{corr[0]}))));
}

TEST_CASE("EventEECJetProducer: requireFlag", "[modules]") {
  edm::test::TestProcessor::Config config{
      kHeader +
      "process.toTest = cms.EDProducer('EventEECJetProducer', src = cms.InputTag('cands'), absEtaMax = cms.double(2.4),"
      " requireFlag = cms.InputTag('flag'))\nprocess.moduleToTest(process.toTest)\n"};
  auto putC = config.produces<std::vector<reco::LeafCandidate>>("cands");
  auto putF = config.produces<bool>("flag");
  edm::test::TestProcessor tester(config);
  using P4 = reco::LeafCandidate::PolarLorentzVector;
  const std::vector<reco::LeafCandidate> cands = {reco::LeafCandidate(1, P4(10, 0.5, 0.1, 0.14), reco::Particle::Point(), 211),
                                                  reco::LeafCandidate(0, P4(5, -0.3, 2.0, 0), reco::Particle::Point(), 22)};
  for (const bool flag : {true, false}) {
    auto ev = tester.test(std::make_pair(putC, std::make_unique<std::vector<reco::LeafCandidate>>(cands)),
                          std::make_pair(putF, std::make_unique<bool>(flag)));
    const auto& out = *ev.get<EECJetCollection>();
    if (flag) {
      REQUIRE(out.size() == 1);
      CHECK(out[0].constituents.size() == 2);
    } else {
      CHECK(out.empty());
    }
  }
}
