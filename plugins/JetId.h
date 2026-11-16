#ifndef SRothman_JetSetup_JetId_h
#define SRothman_JetSetup_JetId_h

#include "DataFormats/PatCandidates/interface/Jet.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "correction.h"

#include <optional>
#include <string>
#include <vector>

namespace jetsetup {

  // Inputs of the JME jet ID: energy fractions of the raw jet energy and the multiplicities.
  struct JetIdInputs {
    double eta = 0, chHEF = 0, neHEF = 0, chEmEF = 0, neEmEF = 0, muEF = 0;
    int chMultiplicity = 0, neMultiplicity = 0;
  };

  // The pat::Jet fraction accessors use jecFactor(0), which scaleEnergy keeps raw (JME: MiniAOD accessors).
  inline JetIdInputs jetIdInputs(const pat::Jet& j) {
    return {j.eta(),
            j.chargedHadronEnergyFraction(),
            j.neutralHadronEnergyFraction(),
            j.chargedEmEnergyFraction(),
            j.neutralEmEnergyFraction(),
            j.muonEnergyFraction(),
            j.chargedMultiplicity(),
            j.neutralMultiplicity()};
  }

  // Bit 2 of the pat::Jet jet ID: MiniAOD dropped the PF specific (slimmedJetsAK8, pt < 170), so there is no ID.
  constexpr unsigned kNoPFSpecific = 4;

  // JME correctionlib jet ID (jetid.json.gz): bits() gives bit 0 <type>_Tight and bit 1 <type>_TightLeptonVeto,
  // with type e.g. AK8PUPPI. An empty file disables it (bits 0).
  class JetId {
  public:
    JetId(const std::string& file, const std::string& type) {
      if (file.empty())
        return;
      auto cset = correction::CorrectionSet::from_file(file);
      tight_ = cset->at(type + "_Tight");
      lepVeto_ = cset->at(type + "_TightLeptonVeto");
    }

    unsigned bits(const pat::Jet& j) const {
      if (!tight_)
        return 0;
      return j.isPFJet() ? bits(jetIdInputs(j)) : kNoPFSpecific;
    }

    unsigned bits(const JetIdInputs& in) const {
      if (!tight_)
        return 0;
      return (pass(**tight_, in) ? 1u : 0u) | (pass(**lepVeto_, in) ? 2u : 0u);
    }

  private:
    static bool pass(const correction::Correction& c, const JetIdInputs& in) {
      std::vector<correction::Variable::Type> args;
      for (const auto& v : c.inputs()) {
        const auto& n = v.name();
        if (n == "eta")
          args.emplace_back(in.eta);
        else if (n == "chHEF")
          args.emplace_back(in.chHEF);
        else if (n == "neHEF")
          args.emplace_back(in.neHEF);
        else if (n == "chEmEF")
          args.emplace_back(in.chEmEF);
        else if (n == "neEmEF")
          args.emplace_back(in.neEmEF);
        else if (n == "muEF")
          args.emplace_back(in.muEF);
        else if (n == "chMultiplicity")
          args.emplace_back(in.chMultiplicity);
        else if (n == "neMultiplicity")
          args.emplace_back(in.neMultiplicity);
        else if (n == "multiplicity")
          args.emplace_back(in.chMultiplicity + in.neMultiplicity);
        else
          throw cms::Exception("Configuration") << "JetId: unsupported input " << n << " of " << c.name();
      }
      return c.evaluate(args) > 0.5;
    }

    std::optional<correction::Correction::Ref> tight_, lepVeto_;
  };

}  // namespace jetsetup

#endif
