# SRothman/JetSetup

Builds `srothman::EECJetCollection`s (see `SRothman/DataFormats`) from MiniAOD for the EEC plugins in `SRothman/EECs`:
translation, jet and constituent selection, and systematic variations, plus NanoAOD tables.

## Modules
| Module | Purpose |
|---|---|
| `PATJetToEECJetProducer` | `pat::Jet` → EECJet. Constituents are the daughters, scaled by their PUPPI weight (packed `puppiWeight()` or a ValueMap). `jetIdBits`: bit 0 Tight, bit 1 TightLeptonVeto of the JME correctionlib jet ID (`jetIdFile`, `jetIdType`; `JetId.h`), on the raw energy fractions; bit 2 for a jet without PF specific (MiniAOD drops it below pt 170), which then has bits 0 and 1 clear and fails any `idMask` ≥ 1, so it can be counted separately. **Throws for a jet above `ptMin` without daughters.** MiniAOD drops the daughters of `slimmedJetsAK8` with pt < 170 (`PhysicsTools/PatAlgos/python/slimming/applySubstructure_cff.py`), so `ptMin` must be ≥ 170 for that collection. |
| `GenJetToEECJetProducer` | `reco::GenJet` → EECJet with its daughters (packed gen particles). |
| `ReclusterEECJetProducer` | fastjet reclustering of any candidate collection (anti-kt/kt/CA, any R). Optional PUPPI weights; `dropAbsPdgIds` (for example neutrinos at gen level). Jets are uncorrected, with no ID. |
| `EECJetSelector` | pt, \|η\|, required `jetIdBits`, minimum constituents, optional ΔR removal against `View<reco::Candidate>` inputs (unused by `setupJets`, which flags instead). |
| `EECJetOverlapProducer` | per channel: `std::vector<bool>` (instance = channel) of jets within `vetoDR` of the channel's objects, and `veto<channel>` columns extending the jet table. |
| `BackToBackSelector` | one channel: the highest-pt non-vetoed jet if Δφ > `dPhiMin` to the channel's highest-pt object and pt asymmetry < `asymmetryMax` (`jetsetup::selectBackToBack`); bool (channel flag AND selected) and `std::vector<bool>` "jets". |
| `EECJetMaskSelector` | keeps the jets flagged in any of several `std::vector<bool>` masks; per-channel flags aligned with the kept jets. |
| `EECJetFlagTableProducer` | bool columns from `std::vector<bool>` flags, extending a jet table (`b2b<channel>`). |
| `EECConstituentSelector` | constituent pt (after PUPPI weighting), charged only, \|pdgId\| keep/drop lists, minimum PUPPI weight. |
| `EECJetVariationProducer` | one constituent variation per instance: `constScale`, `constDrop` (by constituent category). |
| `PATJetJERCProducer` | pat::Jet copies with one JES (`jes` up/down, Total uncertainty) or JER (`jer`: hybrid smearing, nominal/up/down) step on the four-momentum, in source order, from the JME correctionlib JSONs. `pat::Jet::scaleEnergy` keeps `correctedP4(0)` and the energy fractions at the raw jet; userFloat `jerFactor` accumulates the JER factors. Validated against the central `SmearedPATJetProducer` (`test/validation/compareCentralJER*.py`). |
| `EECGenJetMCTableProducer` | extension of a gen jet table: flavour (`JetFlavourClustering` infos at `srcIdx`) and the closest hadronically decaying W/Z/H with its daughters inside the jet. |
| `EECJetTableProducer` | NanoAOD tables `<name>` (jets) and optionally `<name>Constituents`. |
| `EventEECJetProducer` | jet-free collections (`mode: event`): one pseudo-jet per event from the candidates with \|η\| < `absEtaMax`, charged candidates with `fromPV() >= minFromPV` (if ≥ 0), optionally only the recoil hemisphere of the first passing channel's boson (`recoilFlags`, `recoilObjects`), PUPPI-weighted if asked, nothing unless `requireFlag` (if set) passes, without the particles of the selected leptons (`excludePtrs`; `eecJets_cff` makes one producer per cleaning channel with that channel's flag, leptons and boson): reco their `sourceCandidatePtr`s into `src`; gen the status-1 daughters of the Rivet dressed leptons (bare lepton and the photons used in the dressing), matched to `packedGenParticles` by pdgId and pt, y, φ within 1.5 MiniAOD packing quanta (`jetsetup::matchPacked`; unmatched or ambiguous is an error, except daughters whose pt packs to 0, `jetsetup::packedPtIsZero`). Selection logic: `jetsetup::selectEventParticles`. |
| `EECConstituentPackedTableProducer` | extension of `<name>Constituents` with the packed candidate's `fromPV`, `pvAssociationQuality`, `dz`, `dxy` and their errors (NaN for neutrals / without track details) and the raw PUPPI weights (translator `constituentDetails`, reco event collections). |
| `EECJetExtensionTableProducer` | extension of a jet table: YAML string-expression columns on the source `pat::Jet` (`src[srcIdx]`), optionally on a re-tagged copy in the same order (`taggedJets`, `taggedVariables`; a jet that differs in η/φ is an error), and `jerFactor` (the JER smearing factor applied, from the translator, which reads the pat::Jet userFloat `jerFactor`). Nominal table only. |
| `PATJetJECProducer` | pat::Jet copies with the JEC re-applied from the raw momentum (correctionlib compound key), sorted by pt if `sortByPt` (else in source order); `correctedP4("Uncorrected")` and the energy fractions still refer to the raw jet; userFloats `rawPt`, `jecFactor`, `jesUncTotal`; userInts `srcIdx`, `jetId` (JME correctionlib jet ID). Used for the AK4 table, the jet veto map and, with a `jec` block, before the AK8 translator. |
| `PATMETType1Producer`, `PATMETXYCorrectionProducer`, `PATMETMuonShiftProducer` | MET corrections (`selection.reco.metCorrections`, NANO.md §4.10; wiring `EventSelection/python/eventSelection_cff.py::_metCorrections`). Type-1: raw MET minus the sum over `jets` of (p_T full - p_T L1) along the muon-subtracted jet (`jetsetup::type1Shift`; muon daughters by packed flags or by the `muons` flags, see NANO.md §4.10); `jecSource` correctionlib (L1 and compound keys on the muon-subtracted raw jet, `jerFactor` if `applyJER`) or stored (production factors, closure tests). XY: correctionlib `met_xy_corrections` on the Type-1 MET. Muon shift: MET + (original - corrected) over PF muons. Outputs keep the input's Raw and Type1 levels (`METUtil.h`; pat::MET packs the other levels, ~1e-4 relative). Validated with `test/validation/validateMET_cfg.py` + `checkMET.py` (closure against `slimmedMETsPuppi`, independent recomputation). |
| `JetVetoMapFlagProducer` | bool event flag of the JME Run 3 jet veto map: false if a jet of `src` (JEC-corrected, userInt `jetId`) with pt > `ptMin`, `jetId & idMask`, chEmEF + neEmEF < `emFractionMax` lies in a vetoed bin of the correctionlib map. Validated against an FWLite recomputation (`test/validation/checkJetVetoMap.py`). |

`JetId.h`: the JME jet ID from `jetid.json.gz`. JME's MiniAOD prescription (fraction accessors and the criteria table) instead of `PFJetIDSelectionFunctor`, whose CMSSW_15_0_22 `RUN3PUPPIruns2022FGruns2023CD` TIGHTLEPVETO keeps NHF < 0.90 (unreachable `else if`).

Random numbers (JER stochastic smearing, constituent drop) are seeded by (run, lumi, event, source-jet index, `seedSalt`)
and not by the module label. Every variation chain with the same salt therefore draws the same numbers for a given jet.

Constituent categories: `chargedHadron` (charged, not e/μ), `neutralHadron`, `photon`, `electron`, `muon`, `all`.

## Python
`SRothman.JetSetup.eecJets_cff.setupJets(process, label, spec, isMC, vetoSrcs, writeConstituents, task, backToBack)` (vetoSrcs: {channel: InputTag of its selected objects}; jets are flagged per channel, not removed) builds one jet
collection from a spec dict. With `backToBack` ({channel: {flag, objects, dPhiMin, asymmetryMax}}; nominal chain only, no variations), only the jets selected by those channels' `BackToBackSelector` (`backToBackFlag(label, channel)`) are kept (`<label>B2B`) and feed the tables and EECs. With a `retag` block, the listed taggers (`GlobalParT`) run on a copy of `src` through `updateJetCollection` (GlobalTag JECs of `retag.jecPayload`, as NanoAOD; geometry, magnetic field and TransientTrackBuilder are loaded); the copy only feeds the `retag.variables` columns.
The spec is one entry of `jets/collections` in the boostedV analysis YAML
(`simulation/configs/default.yaml`, schema `analysis.schema.yaml`), and the helper has no physics defaults of its own.
It returns `{variationName: final label}`, where `''` is the nominal chain:

- nominal (reco, `pat`, MC): `[<label>JEC →] <label>JER (nominal) → <label>Raw → <label>Const → <label>`; JES and JER
  act on the pat::Jets, so `translator.ptMin` and every later cut see the smeared jets
- `jes`: `<label><Name>JES up/down → <label><Name>JER nominal → <label><Name>Raw → Const → <label><Name>`
- `jer`: `<label><Name>JER up/down → <label><Name>Raw → Const → …`
- `constScale` / `constDrop`: `<label>Raw → variation → Const → …`
- gen `pat` collections also get `<label>Partons`, `<label>FlavourInfos` and the `EECGenJetMCTableProducer` table.
- `cuts`: the nominal chain with overridden `jetCuts` / `constituentCuts`.

Variations, and JER smearing, are built in MC only. The JME correction file and keys and the variation sizes come
from the spec; the constituent-variation sizes in `default.yaml` are placeholders.

## Tests
- `scram b runtests`: `testSRothmanJetSetup` (framework-free tools) and `testSRothmanJetSetupModules` (TestProcessor; the JES/JER checks use the cvmfs JME JSONs).
- Real-data validation (manual, needs a MiniAOD file):
  `cmsRun test/validation/validateJets_cfg.py config=<analysis yaml> inputFiles=file:... outputFile=jets.root maxEvents=2000` then
  `python3 -I test/validation/checkJets.py jets_numEvent2000.root`.
- Jet veto map: `cmsRun ../EventSelection/test/validation/validateSelection_cfg.py config=<yaml> globalTag=<GT> inputFiles=file:mini.root outputFile=sel.root`
  then `python3 test/validation/checkJetVetoMap.py <yaml> mini.root sel.root [--mutate]`.
