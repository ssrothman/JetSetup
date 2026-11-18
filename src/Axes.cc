#include "SRothman/JetSetup/interface/Axes.h"

#include "fastjet/ClusterSequence.hh"
#include "fastjet/Selector.hh"
#include "fastjet/contrib/SoftDrop.hh"
#include "fastjet/tools/Filter.hh"

#include <stdexcept>

namespace jetsetup {

  namespace {
    std::vector<fastjet::PseudoJet> pseudoJets(const srothman::EECJet& j) {
      std::vector<fastjet::PseudoJet> ps;
      ps.reserve(j.constituents.size());
      for (std::size_t i = 0; i < j.constituents.size(); ++i) {
        const auto& c = j.constituents[i];
        ps.emplace_back(c.px, c.py, c.pz, c.E);
        ps.back().set_user_index(static_cast<int>(i));
      }
      return ps;
    }

    Subjet toSubjet(const fastjet::PseudoJet& p, const srothman::EECJet& j) {
      Subjet s{p.px(), p.py(), p.pz(), p.E(), {}};
      for (const auto& c : p.constituents())
        s.srcIdx.push_back(j.constituents[c.user_index()].srcIdx);
      return s;
    }

    // Exclusive clustering into one jet: independent of R for kt and C/A.
    fastjet::PseudoJet oneJet(fastjet::ClusterSequence& cs) { return cs.exclusive_jets(1).front(); }
  }  // namespace

  std::vector<Subjet> softDropSubjets(const srothman::EECJet& j, double beta, double zcut, double R0) {
    if (j.constituents.empty())
      return {};
    fastjet::ClusterSequence cs(pseudoJets(j), fastjet::JetDefinition(fastjet::cambridge_algorithm, 10.0));
    const fastjet::contrib::SoftDrop sd(beta, zcut, R0);
    const fastjet::PseudoJet groomed = sd(oneJet(cs));
    std::vector<Subjet> out;
    if (groomed.has_pieces())
      for (const auto& p : groomed.pieces())
        out.push_back(toSubjet(p, j));
    else
      out.push_back(toSubjet(groomed, j));
    return out;
  }

  std::vector<Subjet> trimmedSubjets(const srothman::EECJet& j, double Rsub, double fcut) {
    if (j.constituents.empty())
      return {};
    fastjet::ClusterSequence cs(pseudoJets(j), fastjet::JetDefinition(fastjet::cambridge_algorithm, 10.0));
    const fastjet::Filter trimmer(fastjet::JetDefinition(fastjet::kt_algorithm, Rsub), fastjet::SelectorPtFractionMin(fcut));
    const fastjet::PseudoJet trimmed = trimmer(oneJet(cs));
    std::vector<Subjet> out;
    for (const auto& p : trimmed.pieces())
      out.push_back(toSubjet(p, j));
    return out;
  }

  Subjet wtaAxis(const srothman::EECJet& j, const std::string& algorithm) {
    if (j.constituents.empty())
      return {};
    fastjet::JetAlgorithm alg;
    if (algorithm == "ca")
      alg = fastjet::cambridge_algorithm;
    else if (algorithm == "kt")
      alg = fastjet::kt_algorithm;
    else
      throw std::invalid_argument("jetsetup::wtaAxis: algorithm must be ca or kt, not " + algorithm);
    fastjet::ClusterSequence cs(pseudoJets(j), fastjet::JetDefinition(alg, 10.0, fastjet::WTA_pt_scheme));
    return toSubjet(oneJet(cs), j);
  }

}  // namespace jetsetup
