#include "catch.hpp"

#include "SRothman/JetSetup/interface/JetTools.h"
#include "SRothman/JetSetup/interface/METTools.h"

#include <cmath>
#include <set>

using namespace jetsetup;
using srothman::EECJet;
using srothman::EECParticle;

namespace {
  EECParticle part(double px, double py, double pz, int q, int pdg, float w = 1.0f) {
    return {px, py, pz, std::sqrt(px * px + py * py + pz * pz), static_cast<std::int8_t>(q), pdg, w, 0};
  }
  EECJet mixedJet() {
    EECJet j;
    j.pt = 300;
    j.eta = 0.5;
    j.phi = 1.0;
    j.mass = 40;
    j.constituents = {part(10, 0, 1, 1, 211),    // charged hadron
                      part(0, 5, 2, 0, 130),     // neutral hadron
                      part(3, 3, 0, 0, 22),      // photon
                      part(1, 1, 1, -1, 11),     // electron
                      part(2, 0, 0, 1, -13),     // muon
                      part(0.5, 0, 0, -1, -211, 0.2f)};
    return j;
  }
}  // namespace

TEST_CASE("category and categoryMask", "[jettools]") {
  const auto j = mixedJet();
  CHECK(category(j.constituents[0]) == kChargedHadron);
  CHECK(category(j.constituents[1]) == kNeutralHadron);
  CHECK(category(j.constituents[2]) == kPhoton);
  CHECK(category(j.constituents[3]) == kElectron);
  CHECK(category(j.constituents[4]) == kMuon);
  CHECK(categoryMask({"photon", "muon"}) == (kPhoton | kMuon));
  CHECK(categoryMask({"all"}) == kAll);
  CHECK(categoryMask({}) == 0);
  CHECK_THROWS_AS(categoryMask({"photons"}), std::invalid_argument);
}

TEST_CASE("jet cuts and overlap", "[jettools]") {
  auto j = mixedJet();
  j.jetIdBits = 1;
  CHECK(passes(j, JetCuts{299, 0.6, 1, 6}));
  CHECK_FALSE(passes(j, JetCuts{301, 0.6, 0, 0}));
  CHECK_FALSE(passes(j, JetCuts{0, 0.4, 0, 0}));
  CHECK_FALSE(passes(j, JetCuts{0, 1e9, 2, 0}));
  CHECK_FALSE(passes(j, JetCuts{0, 1e9, 0, 7}));
  CHECK(overlaps(j, {{0.5, 1.0 + 2 * M_PI - 2 * M_PI}}, 0.1));
  CHECK(overlaps(j, {{3.0, 0.0}, {0.9, 1.3}}, 0.8));   // dR = 0.5
  CHECK_FALSE(overlaps(j, {{0.9, 1.3}}, 0.4));
  CHECK(deltaR(0.0, 3.1, 0.0, -3.1) == Approx(2 * M_PI - 6.2));  // wraps through pi
}

TEST_CASE("constituent selection", "[jettools]") {
  auto j = mixedJet();
  selectConstituents(j, ConstituentCuts{0, true, {}, {}, 0});
  CHECK(j.constituents.size() == 4);  // charged: 211, 11, -13, -211
  j = mixedJet();
  selectConstituents(j, ConstituentCuts{2.0, false, {}, {}, 0});
  CHECK(j.constituents.size() == 4);  // drops pt 1.414 electron and pt 0.5 hadron
  j = mixedJet();
  selectConstituents(j, ConstituentCuts{0, false, {211}, {}, 0.5f});
  REQUIRE(j.constituents.size() == 1);
  CHECK(j.constituents[0].pdgId == 211);
  j = mixedJet();
  selectConstituents(j, ConstituentCuts{0, false, {}, {11, 13}, 0});
  CHECK(j.constituents.size() == 4);
}

TEST_CASE("scaling jets and constituents", "[jettools]") {
  auto j = mixedJet();
  scaleJet(j, 1.1);
  CHECK(j.pt == Approx(330));
  CHECK(j.mass == Approx(44));
  CHECK(j.eta == 0.5);
  CHECK_THROWS_AS(scaleJet(j, -0.1), std::invalid_argument);
  j = mixedJet();
  scaleConstituents(j, kPhoton | kNeutralHadron, 0.5);
  CHECK(j.constituents[0].px == 10);
  CHECK(j.constituents[1].py == 2.5);
  CHECK(j.constituents[1].E == Approx(0.5 * std::sqrt(29.0)));
  CHECK(j.constituents[2].px == 1.5);
  CHECK(j.constituents[3].px == 1);
}

TEST_CASE("constituent drop is reproducible and has the right rate", "[jettools]") {
  EECJet big;
  for (int i = 0; i < 4000; ++i)
    big.constituents.push_back(part(1 + i, 0, 0, i % 2, i % 2 ? 211 : 22));
  auto a = big, b = big;
  std::mt19937_64 r1(seed(1, 2, 3, 4, 0)), r2(seed(1, 2, 3, 4, 0));
  dropConstituents(a, kChargedHadron, 0.3, r1);
  dropConstituents(b, kChargedHadron, 0.3, r2);
  REQUIRE(a.constituents.size() == b.constituents.size());
  for (std::size_t i = 0; i < a.constituents.size(); ++i)
    CHECK(a.constituents[i].px == b.constituents[i].px);
  std::size_t photons = 0, charged = 0;
  for (const auto& p : a.constituents)
    (p.pdgId == 22 ? photons : charged)++;
  CHECK(photons == 2000);
  CHECK(charged > 1300);  // expectation 1400, sigma ~ 20
  CHECK(charged < 1500);
}

TEST_CASE("seed depends on every input", "[jettools]") {
  std::set<std::uint64_t> s{seed(1, 1, 1, 1, 0), seed(2, 1, 1, 1, 0), seed(1, 2, 1, 1, 0), seed(1, 1, 2, 1, 0),
                            seed(1, 1, 1, 2, 0), seed(1, 1, 1, 1, 1)};
  CHECK(s.size() == 6);
  CHECK(seed(5, 6, 7, 8, 9) == seed(5, 6, 7, 8, 9));
}

TEST_CASE("JER hybrid factor and matching", "[jettools]") {
  // Matched: 1 + (sf - 1)(pt - genPt)/pt = 1 + 0.2 * 10 / 100.
  CHECK(jerFactor(100, 90, 1.2, 0.1, 5.0) == Approx(1.02));
  // Unmatched: 1 + g * res * sqrt(sf^2 - 1).
  CHECK(jerFactor(100, -1, 1.25, 0.1, 2.0) == Approx(1 + 2.0 * 0.1 * 0.75));
  CHECK(jerFactor(100, -1, 0.9, 0.1, 2.0) == 1.0);  // sf < 1 unmatched: no smearing
  CHECK(jerFactor(100, -1, 2.0, 1.0, -5.0) == 0.0);  // clamped
  CHECK(jerMatch(0.3, 100, 80, 0.8, 0.1));
  CHECK_FALSE(jerMatch(0.41, 100, 99, 0.8, 0.1));
  CHECK_FALSE(jerMatch(0.1, 100, 69, 0.8, 0.1));
}

TEST_CASE("selectBackToBack: leading non-vetoed jet, delta phi and asymmetry", "[jettools][b2b]") {
  auto jet = [](double pt, double phi) {
    EECJet j;
    j.pt = pt;
    j.phi = phi;
    return j;
  };
  const BackToBackCuts c{2.8, 0.3};
  // V at phi 0.1, pt 400. Jet 1 (pt 500) leads; dphi = 3.1, asymmetry = 100/900 = 0.11.
  const srothman::EECJetCollection js{jet(300, 3.1), jet(500, -3.0), jet(200, 3.0)};
  REQUIRE(selectBackToBack(js, {false, false, false}, 400, 0.1, c) == std::optional<std::size_t>(1));
  // Vetoing the leader promotes jet 0 (pt 300, dphi = 3.0, asymmetry = 100/700 = 0.14).
  CHECK(selectBackToBack(js, {false, true, false}, 400, 0.1, c) == std::optional<std::size_t>(0));
  CHECK_FALSE(selectBackToBack(js, {true, true, true}, 400, 0.1, c));
  CHECK_FALSE(selectBackToBack({}, {}, 400, 0.1, c));
  CHECK_THROWS_AS(selectBackToBack(js, {false}, 400, 0.1, c), std::invalid_argument);

  // Delta phi across the -pi/pi boundary: jet at phi -3.0, V at 3.0 -> dphi = 2pi - 6 = 0.28 (same side): fails.
  CHECK_FALSE(selectBackToBack({jet(400, -3.0)}, {false}, 400, 3.0, c));
  // Jet at phi -0.2, V at 2.9 -> dphi = 3.1: passes.
  CHECK(selectBackToBack({jet(400, -0.2)}, {false}, 400, 2.9, c));
  // dphi just below and above 2.8.
  CHECK_FALSE(selectBackToBack({jet(400, 2.79)}, {false}, 400, 0.0, c));
  CHECK(selectBackToBack({jet(400, 2.81)}, {false}, 400, 0.0, c));

  // Asymmetry |a - b| / (a + b): 260 vs 480 -> 0.297 passes; 250 vs 480 -> 0.315 fails; symmetric in the two.
  CHECK(selectBackToBack({jet(260, 3.1)}, {false}, 480, 0.0, c));
  CHECK_FALSE(selectBackToBack({jet(250, 3.1)}, {false}, 480, 0.0, c));
  CHECK(selectBackToBack({jet(480, 3.1)}, {false}, 260, 0.0, c));
  CHECK_FALSE(selectBackToBack({jet(480, 3.1)}, {false}, 250, 0.0, c));

  // The leading jet fails (same side); a lower-pt back-to-back jet is not taken instead.
  CHECK_FALSE(selectBackToBack({jet(400, 0.2), jet(390, 3.1)}, {false, false}, 400, 0.0, c));
}

TEST_CASE("extraJetVeto: pt, eta, overlap with the selected jet and the leptons, alpha", "[jettools][b2b]") {
  ExtraJetCuts c{0.3, 20, 2.4, 1.2, 0.4};
  // Selected jet at (0, 0), V pt 400 (alpha * pt_V = 120), one lepton at (1.0, 2.0).
  const std::vector<std::pair<double, double>> lep{{1.0, 2.0}};
  auto veto = [&](Kinematics e) { return extraJetVeto({e}, 0.0, 0.0, lep, 400, c); };
  CHECK(veto({130, 0.0, 3.0}));
  CHECK(veto({120, 0.0, 3.0}));         // threshold inclusive
  CHECK_FALSE(veto({119, 0.0, 3.0}));
  CHECK_FALSE(veto({130, 2.4, 3.0}));   // |eta| < 2.4
  CHECK_FALSE(veto({130, 0.0, 1.19}));  // dR 1.19 from the selected jet
  CHECK(veto({130, 0.0, 1.21}));
  CHECK_FALSE(veto({130, 1.0, 2.39}));  // dR 0.39 from the lepton
  CHECK(veto({130, 1.0, 2.41}));
  CHECK(extraJetVeto({{119, 0.0, 3.0}, {125, 0.0, -3.0}}, 0.0, 0.0, lep, 400, c));  // any jet
  c.alphaMax = 0;  // strictest: any jet passing pt > ptMin
  CHECK(veto({21, 0.0, 3.0}));
  CHECK_FALSE(veto({20, 0.0, 3.0}));    // pt > ptMin, exclusive
  c.alphaMax = -1;
  CHECK_FALSE(veto({1000, 0.0, 3.0}));
  CHECK_FALSE(extraJetVeto({}, 0.0, 0.0, lep, 400, ExtraJetCuts{0, 20, 2.4, 1.2, 0.4}));
}

TEST_CASE("backToBackVariables and leadingExtraJetPt agree with the selection and the veto", "[jettools][b2b]") {
  const auto v = backToBackVariables(260, -3.0, 480, 3.0);
  CHECK(v.dPhi == Approx(2 * M_PI - 6.0));  // across the -pi/pi boundary
  CHECK(v.asymmetry == Approx(220.0 / 740.0));
  CHECK(backToBackVariables(480, 0.0, 260, 3.1).dPhi == Approx(3.1));

  ExtraJetCuts c{0.3, 20, 2.4, 1.2, 0.4};
  const std::vector<std::pair<double, double>> lep{{1.0, 2.0}};
  // 130 passes; 300 is within 1.2 of the jet, 500 within 0.4 of the lepton, 600 has |eta| 2.4, 20 is not above ptMin.
  const std::vector<Kinematics> extra{{130, 0.0, 3.0}, {300, 0.0, 1.0}, {500, 1.0, 2.2}, {600, 2.4, 3.0}, {20, 0.0, -3.0}, {90, 0.0, -3.0}};
  CHECK(leadingExtraJetPt(extra, 0.0, 0.0, lep, c) == 130);
  CHECK(leadingExtraJetPt({}, 0.0, 0.0, lep, c) == 0);
  CHECK(leadingExtraJetPt({{20, 0.0, 3.0}}, 0.0, 0.0, lep, c) == 0);
  // The veto at alphaMax is lead > 0 && lead >= alphaMax * objPt, for any alphaMax >= 0.
  for (double alphaMax : {0.0, 0.2, 0.325, 0.33, 1.0})
    for (const auto& list : {extra, std::vector<Kinematics>{}}) {
      c.alphaMax = alphaMax;
      const double lead = leadingExtraJetPt(list, 0.0, 0.0, lep, c);
      CHECK(extraJetVeto(list, 0.0, 0.0, lep, 400, c) == (lead > 0 && lead >= alphaMax * 400));
    }
}

TEST_CASE("selectBackToBack: a higher-pt blocking jet prevents the selection", "[jettools][b2b]") {
  EECJet j;
  j.pt = 450;
  j.phi = 3.1;
  const BackToBackCuts c{2.8, 0.3};
  REQUIRE(selectBackToBack({j}, {false}, 400, 0.0, c, 0) == std::optional<std::size_t>(0));
  CHECK(selectBackToBack({j}, {false}, 400, 0.0, c, 449) == std::optional<std::size_t>(0));  // below the jet
  CHECK_FALSE(selectBackToBack({j}, {false}, 400, 0.0, c, 451));                            // would lead
  CHECK_FALSE(selectBackToBack({}, {}, 400, 0.0, c, 451));
}

TEST_CASE("leadingEmptyJetPt: jets without constituents passing pt, eta and ID, away from the vetoes", "[jettools][b2b]") {
  auto jet = [](double pt, double eta, double phi, unsigned id, bool empty) {
    EECJet j;
    j.pt = pt;
    j.eta = eta;
    j.phi = phi;
    j.jetIdBits = id;
    if (!empty)
      j.constituents.resize(3);
    return j;
  };
  JetCuts c;
  c.ptMin = 200;
  c.absEtaMax = 2.4;
  c.idMask = 3;
  c.minConstituents = 2;  // ignored: the jets are empty by definition
  const std::vector<std::pair<double, double>> veto{{0.5, 1.0}};
  CHECK(leadingEmptyJetPt({jet(300, 0.0, -2.0, 3, true)}, c, veto, 0.8) == 300);
  CHECK(leadingEmptyJetPt({jet(300, 0.0, -2.0, 3, false)}, c, veto, 0.8) == 0);  // has constituents
  CHECK(leadingEmptyJetPt({jet(199, 0.0, -2.0, 3, true)}, c, veto, 0.8) == 0);   // pt
  CHECK(leadingEmptyJetPt({jet(300, 2.5, -2.0, 3, true)}, c, veto, 0.8) == 0);   // eta
  CHECK(leadingEmptyJetPt({jet(300, 0.0, -2.0, 1, true)}, c, veto, 0.8) == 0);   // tight but not lepton veto
  CHECK(leadingEmptyJetPt({jet(300, 0.6, 1.2, 3, true)}, c, veto, 0.8) == 0);    // within 0.8 of the veto object
  CHECK(leadingEmptyJetPt({jet(250, 0.0, -2.0, 3, true), jet(320, 1.0, 2.5, 3, true)}, c, veto, 0.8) == 320);
}

TEST_CASE("type1Shift: (full - L1) along the jet phi, for jets passing the cuts", "[met][type1]") {
  Type1Cuts c;  // 15 GeV, 5.2, 0.9
  Type1Jet j;
  j.pt = 40;
  j.eta = 1.0;
  j.phi = 0.6;
  j.l1Factor = 0.95;
  j.fullFactor = 1.2;
  const double d = 40 * 1.2 - 40 * 0.95;
  auto [x, y] = type1Shift({j}, c);
  CHECK(x == Approx(d * std::cos(0.6)));
  CHECK(y == Approx(d * std::sin(0.6)));
  // JER smearing multiplies the full pt only.
  j.smear = 1.1;
  std::tie(x, y) = type1Shift({j}, c);
  CHECK(x == Approx((40 * 1.2 * 1.1 - 40 * 0.95) * std::cos(0.6)));
  // Two jets add.
  Type1Jet k = j;
  k.phi = -2.0;
  std::tie(x, y) = type1Shift({j, k}, c);
  CHECK(x == Approx((40 * 1.2 * 1.1 - 40 * 0.95) * (std::cos(0.6) + std::cos(-2.0))));
  CHECK(type1Shift({}, c) == std::make_pair(0.0, 0.0));
}

TEST_CASE("type1Shift: cuts on the full pt, |eta| and the EM fraction", "[met][type1]") {
  Type1Cuts c;
  Type1Jet j;
  j.pt = 10;
  j.eta = 0.0;
  j.phi = 0.0;
  j.l1Factor = 0.9;
  j.fullFactor = 1.4;  // full pt 14 < 15
  CHECK(type1Shift({j}, c).first == 0.0);
  j.fullFactor = 1.6;  // full pt 16 > 15, although the L1 pt is 9
  CHECK(type1Shift({j}, c).first == Approx(16 - 9));
  j.eta = 5.3;
  CHECK(type1Shift({j}, c).first == 0.0);
  j.eta = -5.1;
  CHECK(type1Shift({j}, c).first == Approx(16 - 9));
  j.emFraction = 0.9;
  CHECK(type1Shift({j}, c).first == 0.0);
  j.emFraction = 0.89;
  CHECK(type1Shift({j}, c).first == Approx(16 - 9));
}

TEST_CASE("selectEventParticles", "[jettools]") {
  using V = std::vector<std::size_t>;
  SECTION("eta and fromPV (charged only)") {
    const std::vector<EventParticle> ps = {{5, 2.3, 0, 1, 3}, {5, -2.5, 0, 1, 3}, {5, 0, 0, -1, 0}, {5, 0, 0, 0, 0}};
    EventParticleCuts c;
    c.absEtaMax = 2.4;
    c.minFromPV = 1;
    CHECK(selectEventParticles(ps, std::vector<bool>(4, false), c, std::nullopt) == V{0, 3});
    c.minFromPV = -1;
    CHECK(selectEventParticles(ps, std::vector<bool>(4, false), c, std::nullopt) == V{0, 2, 3});
  }
  SECTION("excluded mask") {
    const std::vector<EventParticle> ps = {{50, 1.0, 1.0, -1, 3}, {50, 1.0, 1.0, 1, 3}, {50, 1.0, 1.01, -1, 3}};
    EventParticleCuts c;
    CHECK(selectEventParticles(ps, {true, false, false}, c, std::nullopt) == V{1, 2});
    CHECK(selectEventParticles(ps, {false, false, true}, c, std::nullopt) == V{0, 1});
    CHECK_THROWS_AS(selectEventParticles(ps, {false}, c, std::nullopt), std::invalid_argument);
  }
  SECTION("recoil hemisphere, across the phi wrap") {
    const std::vector<EventParticle> ps = {{1, 0, 2.0, 0, 0}, {1, 0, 1.0, 0, 0}, {1, 0, -2.5, 0, 0}};
    const std::vector<bool> none(3, false);
    EventParticleCuts c;
    c.recoilHemisphere = true;
    CHECK(selectEventParticles(ps, none, c, 0.0) == V{0, 2});
    const std::vector<EventParticle> wrap = {{1, 0, -1.0, 0, 0}, {1, 0, -3.0, 0, 0}};
    CHECK(selectEventParticles(wrap, {false, false}, c, 3.0) == V{0});   // |dphi| 2.28 and 0.28
    CHECK(selectEventParticles(ps, none, c, std::nullopt).empty());
    c.recoilHemisphere = false;
    CHECK(selectEventParticles(ps, none, c, std::nullopt) == V{0, 1, 2});
  }
}

TEST_CASE("matchPacked", "[jettools]") {
  const double qy = 6.0 / 32767, qphi = 3.2 / 32767, qpt = std::ldexp(1.0, -10);
  // pool: an electron; a photon with the same kinematics; an electron 3 rapidity quanta away; two identical photons
  const std::vector<PackedKinematics> pool = {
      {40, 1.0, 0.5, 11}, {40, 1.0, 0.5, 22}, {40, 1.0 + 3 * qy, 0.5, 11}, {2, -1.0, 3.0, 22}, {2, -1.0, 3.0, 22}};
  const auto m = matchPacked(pool, {{40 * (1 + qpt), 1.0 + qy, 0.5 - qphi, 11},   // one quantum off in each
                                    {40, 1.0, 0.5, 22},
                                    {40, 1.0, 0.5, -11},
                                    {2, -1.0, 3.0, 22}});
  REQUIRE(m.size() == 4);
  CHECK(m[0] == std::optional<std::size_t>(0));
  CHECK(m[1] == std::optional<std::size_t>(1));   // pdgId separates the photon from the electron
  CHECK_FALSE(m[2]);                              // no pdgId -11
  CHECK(m[3] == std::optional<std::size_t>(3));   // two identical entries: the first
  // two quanta off in any one of pt, y, phi: no match
  const std::vector<PackedKinematics> one = {{40, 1.0, 0.5, 13}};
  for (const PackedKinematics t : {PackedKinematics{40 * (1 + 2 * qpt), 1.0, 0.5, 13},
                                   PackedKinematics{40, 1.0 + 2 * qy, 0.5, 13},
                                   PackedKinematics{40, 1.0, 0.5 + 2 * qphi, 13}})
    CHECK_FALSE(matchPacked(one, {t})[0]);
  // two entries within tolerance: the nearer one
  const std::vector<PackedKinematics> near = {{17.8281, -0.2, 1.0, 22}, {17.8438, -0.2, 1.0, 22}};
  CHECK(matchPacked(near, {{17.848, -0.2, 1.0, 22}})[0] == std::optional<std::size_t>(1));
  CHECK(matchPacked(near, {{17.8281 - 0.002, -0.2, 1.0, 22}})[0] == std::optional<std::size_t>(0));
  // identical targets take identical pool entries in turn; a third finds none
  const auto twin = matchPacked(pool, {{2, -1.0, 3.0, 22}, {2, -1.0, 3.0, 22}, {2, -1.0, 3.0, 22}});
  CHECK(twin[0] == std::optional<std::size_t>(3));
  CHECK(twin[1] == std::optional<std::size_t>(4));
  CHECK_FALSE(twin[2]);
  // phi across the wrap; a 16-bit subnormal pt
  CHECK(matchPacked({{40, 0, M_PI - 0.5 * qphi, 13}}, {{40, 0, -M_PI + 0.5 * qphi, 13}})[0] == std::optional<std::size_t>(0));
  CHECK(matchPacked({{1.7e-5, 0, 0, 22}}, {{1.7e-5 + 5e-8, 0, 0, 22}})[0] == std::optional<std::size_t>(0));
}

TEST_CASE("packedPtIsZero", "[jettools]") {
  CHECK(packedPtIsZero(0));
  CHECK(packedPtIsZero(2.77167e-12));          // a dressing photon seen in production
  CHECK(packedPtIsZero(std::ldexp(1.0, -26)));  // below half the smallest 16-bit subnormal
  CHECK_FALSE(packedPtIsZero(std::ldexp(1.0, -24)));   // the smallest subnormal
  CHECK(packedPtIsZero(0.99 * std::ldexp(1.0, -24)));   // subnormals are truncated, not rounded
  CHECK_FALSE(packedPtIsZero(1.7e-5));
  CHECK_FALSE(packedPtIsZero(40));
}
