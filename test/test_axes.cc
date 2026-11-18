#include "catch.hpp"

#include "SRothman/JetSetup/interface/Axes.h"
#include "SRothman/JetSetup/interface/TruthAxis.h"

#include <cmath>
#include <set>
#include <stdexcept>

using srothman::EECJet;
using srothman::EECParticle;

namespace {
  // Massless particle at eta = 0.
  EECParticle at(double pt, double phi, unsigned srcIdx) {
    return {pt * std::cos(phi), pt * std::sin(phi), 0.0, pt, 0, 211, 1.0f, srcIdx};
  }
  std::set<std::uint32_t> ids(const jetsetup::Subjet& s) { return {s.srcIdx.begin(), s.srcIdx.end()}; }
}  // namespace

TEST_CASE("soft drop drops a soft wide-angle particle and keeps two prongs", "[axes]") {
  // C/A merges 10+11 (dR 0.3) first; declustering: z(12) = 2/152 < 0.1 drops 12, then z = 50/150 > 0.1 passes.
  EECJet j;
  j.constituents = {at(100, 0.0, 10), at(50, 0.3, 11), at(2, 0.7, 12)};
  const auto s = jetsetup::softDropSubjets(j, 0.0, 0.1, 0.8);
  REQUIRE(s.size() == 2);
  const std::set<std::set<std::uint32_t>> got{ids(s[0]), ids(s[1])};
  CHECK(got == std::set<std::set<std::uint32_t>>{{10}, {11}});
  CHECK(s[0].E + s[1].E == Approx(150.0));
  // With a z_cut below 2/152 the soft particle stays.
  const auto loose = jetsetup::softDropSubjets(j, 0.0, 0.01, 0.8);
  REQUIRE(loose.size() == 2);
  CHECK(loose[0].E + loose[1].E == Approx(152.0));
}

TEST_CASE("soft drop ends on a single particle when no splitting passes", "[axes]") {
  EECJet j;
  j.constituents = {at(100, 0.0, 3), at(5, 0.3, 4)};  // z = 5/105 < 0.1
  const auto s = jetsetup::softDropSubjets(j, 0.0, 0.1, 0.8);
  REQUIRE(s.size() == 1);
  CHECK(ids(s[0]) == std::set<std::uint32_t>{3});
  CHECK(s[0].px == Approx(100.0));
  CHECK(jetsetup::softDropSubjets(j, 0.0, 0.01, 0.8).size() == 2);
}

TEST_CASE("soft drop of a jet without constituents is empty", "[axes]") {
  CHECK(jetsetup::softDropSubjets(EECJet{}, 0.0, 0.1, 0.8).empty());
}

TEST_CASE("trimming keeps kt subjets above the pt fraction", "[axes]") {
  // kt R=0.2 subjets: {20, 23} (dR 0.05), {21}, {22}; 22 carries 2/155 < 3% of the pt and is dropped.
  EECJet j;
  j.constituents = {at(100, 0.0, 20), at(50, 0.5, 21), at(2, 1.0, 22), at(3, 0.05, 23)};
  const auto s = jetsetup::trimmedSubjets(j, 0.2, 0.03);
  REQUIRE(s.size() == 2);
  const std::set<std::set<std::uint32_t>> got{ids(s[0]), ids(s[1])};
  CHECK(got == std::set<std::set<std::uint32_t>>{{20, 23}, {21}});
  CHECK(jetsetup::trimmedSubjets(j, 0.2, 0.01).size() == 3);
  CHECK(jetsetup::trimmedSubjets(EECJet{}, 0.2, 0.03).empty());
}

TEST_CASE("winner-take-all axis follows the winning branch, not the hardest particle", "[axes]") {
  // 31 and 32 (dR 0.2) merge first into pt 115 > 100, so the axis takes 31's direction (phi 0.3); the E-scheme sum
  // would point near phi 0.2 and the hardest particle at phi 0.
  EECJet j;
  j.constituents = {at(100, 0.0, 30), at(60, 0.3, 31), at(55, 0.5, 32)};
  for (const char* alg : {"ca", "kt"}) {
    const auto w = jetsetup::wtaAxis(j, alg);
    CHECK(std::atan2(w.py, w.px) == Approx(0.3));
    CHECK(std::hypot(w.px, w.py) == Approx(215.0));
  }
  CHECK_THROWS_AS(jetsetup::wtaAxis(j, "antikt"), std::invalid_argument);
  CHECK(jetsetup::wtaAxis(EECJet{}, "ca").E == 0.0);
}

TEST_CASE("truth axis: hadronic boson, parton status and matching priority", "[axes][truth]") {
  using namespace jetsetup;
  CHECK(isHadronicBoson(23, {1, -1}, false));
  CHECK(isHadronicBoson(-24, {2, -1}, false));
  CHECK(isHadronicBoson(25, {5, -5}, false));
  CHECK(isHadronicBoson(22, {2, -2}, true));
  CHECK_FALSE(isHadronicBoson(22, {2, -2}, false));  // shower photon
  CHECK_FALSE(isHadronicBoson(23, {13, -13}, true));
  CHECK_FALSE(isHadronicBoson(23, {23}, true));      // not the last copy
  CHECK_FALSE(isHadronicBoson(25, {24, -24}, true));  // H -> WW: the W are the hadronic bosons
  CHECK_FALSE(isHadronicBoson(1, {1, 21}, true));

  CHECK(partonStatus(2, 23, true, 23) == kTruthDecayQuark);
  CHECK(partonStatus(-5, 23, true, 25) == kTruthDecayQuark);
  CHECK(partonStatus(21, 23, true, 2) == kTruthParton);
  CHECK(partonStatus(2, 21, true, 2212) == kTruthNone);  // incoming
  CHECK(partonStatus(2, 71, false, 2) == kTruthNone);    // not hard process
  CHECK(partonStatus(6, 23, true, 21) == kTruthNone);
  CHECK(partonStatus(13, 23, true, 23) == kTruthNone);

  const std::vector<TruthCandidate> c{{0.0, 0.05, kTruthParton},
                                      {0.0, 0.5, kTruthBoson},
                                      {0.0, 0.3, kTruthBoson},
                                      {0.0, -0.02, kTruthDecayQuark},
                                      {0.0, 0.01, kTruthNone}};
  CHECK(truthMatch(0, 0, c, 0.8) == 2);   // a boson beats nearer partons
  CHECK(truthMatch(0, 0, c, 0.2) == 3);   // no boson in range: nearest parton, kTruthNone ignored
  CHECK(truthMatch(0, 0, c, 0.01) == -1);
  CHECK(truthMatch(0, 2 * M_PI - 0.01, {{0.0, 0.3, kTruthBoson}}, 0.4) == 0);  // phi wraps
}
