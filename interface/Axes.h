#ifndef SRothman_JetSetup_Axes_h
#define SRothman_JetSetup_Axes_h

#include "SRothman/DataFormats/interface/EECJet.h"

#include <cstdint>
#include <string>
#include <vector>

// Framework-free alternative jet axes from the constituents of an srothman::EECJet.
namespace jetsetup {

  struct Subjet {
    double px = 0, py = 0, pz = 0, E = 0;
    std::vector<std::uint32_t> srcIdx;  // EECParticle::srcIdx of its constituents
  };

  // Soft drop as in CMSSW ak8PFJets*SoftDrop (FastjetJetProducer + fastjet::contrib::SoftDrop): the constituents
  // are reclustered with C/A and groomed with SoftDrop(beta, zcut, R0). Returns the two prongs of the groomed jet,
  // or the single particle it ends on when no splitting passes; empty for a jet without constituents.
  std::vector<Subjet> softDropSubjets(const srothman::EECJet& j, double beta, double zcut, double R0);

  // Trimming as CMSSW ak8PFJets*Trimmed: kt subjets of radius Rsub with pt > fcut * (pt of all constituents) are
  // kept; returns them (empty if none pass, or no constituents).
  std::vector<Subjet> trimmedSubjets(const srothman::EECJet& j, double Rsub, double fcut);

  // Winner-take-all axis: all constituents merged with algorithm "ca" or "kt" in fastjet's WTA_pt_scheme (rapidity,
  // azimuth and mass of the harder input, pt summed). Zero four-vector without constituents.
  Subjet wtaAxis(const srothman::EECJet& j, const std::string& algorithm);

}  // namespace jetsetup

#endif
