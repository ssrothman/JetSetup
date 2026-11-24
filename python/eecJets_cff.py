"""Builds EECJetCollection chains ([JES/JER on the pat::Jets] -> translate -> constituent selection -> jet selection)
with systematic variations, and their NanoAOD tables.

Every value comes from the caller's collection spec (see simulation/configs/default.yaml in boostedV); there are
no physics defaults here.

Nominal reco chain (mode 'pat', MC):  [<label>JEC ->] <label>JER (nominal) -> <label>Raw -> <label>Const -> <label>
JES and JER act on the pat::Jets, so the translator threshold and every later cut see the smeared jets.
Variation V gets its own chain ending in <label><V>:
  jes        <label><V>JES up/down -> <label><V>JER nominal -> <label><V>Raw -> Const -> <label><V>
  jer        <label><V>JER up/down -> <label><V>Raw -> Const -> ...
  constScale / constDrop   <label>Raw -> variation -> Const -> ...
  cuts       nominal chain with overridden jetCuts / constituentCuts
"""
import FWCore.ParameterSet.Config as cms


def _add(process, task, label, module):
    setattr(process, label, module)
    if task is not None:
        task.add(module)
    return label


def _jetSelector(src, c, vetoSrcs, vetoDR):
    return cms.EDProducer('EECJetSelector', src=cms.InputTag(src), ptMin=cms.double(c['ptMin']),
                          absEtaMax=cms.double(c['absEtaMax']), idMask=cms.uint32(c['idMask']),
                          minConstituents=cms.uint32(c['minConstituents']),
                          vetoSrcs=cms.VInputTag(*vetoSrcs), vetoDR=cms.double(vetoDR))


def _constSelector(src, c):
    return cms.EDProducer('EECConstituentSelector', src=cms.InputTag(src), ptMin=cms.double(c['ptMin']),
                          chargedOnly=cms.bool(c['chargedOnly']), keepAbsPdgIds=cms.vint32(*c['keepAbsPdgIds']),
                          dropAbsPdgIds=cms.vint32(*c['dropAbsPdgIds']), minPuppiWeight=cms.double(c['minPuppiWeight']))


def _variation(src, vtype, categories=(), scale=1.0, dropProbability=0.0, seedSalt=0):
    return cms.EDProducer('EECJetVariationProducer', src=cms.InputTag(src), type=cms.string(vtype),
                          categories=cms.vstring(*categories), scale=cms.double(scale),
                          dropProbability=cms.double(dropProbability), seedSalt=cms.uint32(seedSalt))


def _jerc(src, R, j, vtype, direction):
    return cms.EDProducer('PATJetJERCProducer', src=cms.InputTag(src), type=cms.string(vtype),
                          direction=cms.string(direction), correctionFile=cms.string(j['correctionFile']),
                          jesKey=cms.string(j['jesKey']), jerScaleFactorKey=cms.string(j['jerScaleFactorKey']),
                          jerScaleFactorUncertaintyKey=cms.string(j['jerScaleFactorUncertaintyKey']),
                          jerResolutionKey=cms.string(j['jerResolutionKey']), rho=cms.InputTag(j['rho']),
                          genJets=cms.InputTag(j['genJets']), jetR=cms.double(R), seedSalt=cms.uint32(j['jerSeedSalt']))


RETAG_TAGGERS = dict(GlobalParT=('RecoBTag.ONNXRuntime.pfGlobalParticleTransformerAK8_cff',
                                  '_pfGlobalParticleTransformerAK8JetTagsAll'))


def _retag(process, label, spec, task):
    """Runs the taggers of spec['retag'] on the MiniAOD jets as NanoAOD does (updateJetCollection; the tagger
    re-applies the GlobalTag JECs of retag['jecPayload']) and returns the label of the re-tagged copy, which only
    provides the retag['variables'] columns; None without taggers."""
    r = spec.get('retag', {'taggers': []})
    if not r['taggers']:
        return None
    import importlib
    from PhysicsTools.PatAlgos.tools.helpers import getPatAlgosToolsTask
    from PhysicsTools.PatAlgos.tools.jetTools import updateJetCollection
    discs = []
    for t in r['taggers']:
        mod, name = RETAG_TAGGERS[t]
        discs += list(getattr(importlib.import_module(mod), name))
    # The tag-info producers build transient tracks, which need the geometry and the magnetic field.
    for cff in ('Configuration.StandardSequences.GeometryRecoDB_cff', 'Configuration.StandardSequences.MagneticField_cff',
                'TrackingTools.TransientTrack.TransientTrackBuilder_cfi'):
        process.load(cff)
    postfix = label[0].upper() + label[1:] + 'Retag'
    updateJetCollection(process, jetSource=cms.InputTag(spec['src']), pvSource=cms.InputTag(r['vertices']),
                        svSource=cms.InputTag(r['secondaryVertices']), rParam=spec['R'],
                        jetCorrections=(r['jecPayload'], cms.vstring(['L1FastJet', 'L2Relative', 'L3Absolute', 'L2L3Residual']), 'None'),
                        btagDiscriminators=discs, postfix=postfix, printWarning=False)
    if task is not None:
        task.add(getPatAlgosToolsTask(process))
    return 'selectedUpdatedPatJets' + postfix


def _jec(spec, isMC):
    # Source order (sortByPt False) keeps srcIdx valid for the re-tagged copy of spec['src'].
    j = spec['jec']
    return cms.EDProducer('PATJetJECProducer', src=cms.InputTag(spec['src']), rho=cms.InputTag(j['rho']),
                          correctionFile=cms.string(j['correctionFile']),
                          key=cms.string(j['mcKey'] if isMC else j['dataKey']), uncKey=cms.string(''),
                          jetIdFile=cms.string(''), jetIdType=cms.string(''), sortByPt=cms.bool(False))


def _translator(spec, src):
    t, level, mode = spec['translator'], spec['level'], spec['mode']
    src = cms.InputTag(src)
    if mode == 'pat' and level == 'reco':
        # A jet whose MiniAOD daughters were dropped can pass ptMin after JEC and JER; the back-to-back selection
        # sees it through emptyJets.
        return cms.EDProducer('PATJetToEECJetProducer', src=src, applyPuppiWeights=cms.bool(t['applyPuppiWeights']),
                              puppiValueMap=cms.InputTag(t['puppiValueMap']),
                              jetIdFile=cms.string(t['jetId']['correctionFile']),
                              jetIdType=cms.string(t['jetId']['type']), ptMin=cms.double(t['ptMin']),
                              allowNoDaughters=cms.bool(True))
    if mode == 'pat':
        return cms.EDProducer('GenJetToEECJetProducer', src=src, ptMin=cms.double(t['ptMin']))
    return cms.EDProducer('ReclusterEECJetProducer', src=src, algorithm=cms.string(t['algorithm']),
                          R=cms.double(spec['R']), jetPtMin=cms.double(t['ptMin']),
                          applyPuppiWeights=cms.bool(t['applyPuppiWeights']),
                          puppiValueMap=cms.InputTag(t['puppiValueMap']), dropAbsPdgIds=cms.vint32(*t['dropAbsPdgIds']))


def _axes(spec, src, isMC, backToBack):
    """EECJetAxisProducer for spec['axes']; recoil axes use the backToBack channels' flags and bosons, in order."""
    a = spec['axes']
    jec, jer = a.get('subjetJec'), a.get('subjetJer') if isMC else None
    keys = {'softDrop': ('beta', 'zcut', 'R0', 'corrected'), 'trimming': ('Rsub', 'fcut'), 'wta': ('algorithm',),
            'recoil': (), 'truth': ()}
    def pset(d):
        typ = {float: cms.double, bool: cms.bool, str: cms.string, int: cms.double}
        return cms.PSet(type=cms.string(d['type']), **{k: typ[type(d[k])](d[k]) for k in keys[d['type']]})
    recoil = backToBack or {}
    if any(d['type'] == 'recoil' for d in a['definitions']) and not recoil:
        raise ValueError('%s: recoil axes need the back-to-back channels' % spec['src'])
    return cms.EDProducer('EECJetAxisProducer', src=cms.InputTag(src),
                          axes=cms.VPSet(*[pset(d) for d in a['definitions']]),
                          jecFile=cms.string(jec['correctionFile'] if jec else ''),
                          jecKey=cms.string((jec['mcKey'] if isMC else jec['dataKey']) if jec else ''),
                          jerFile=cms.string(jer['correctionFile'] if jer else ''),
                          jerScaleFactorKey=cms.string(jer['scaleFactorKey'] if jer else ''),
                          jerResolutionKey=cms.string(jer['resolutionKey'] if jer else ''),
                          genSubjets=cms.InputTag(jer['genSubjets'] if jer else ''),
                          jerR=cms.double(jer['R'] if jer else 0.4),
                          jerSeedSalt=cms.uint32(jer['seedSalt'] if jer else 0),
                          rho=cms.InputTag(jec['rho'] if jec else 'fixedGridRhoFastjetAll'),
                          recoilFlags=cms.VInputTag(*[b['flag'] for b in recoil.values()]),
                          recoilObjects=cms.VInputTag(*[b['objects'] for b in recoil.values()]),
                          genParticles=cms.InputTag('prunedGenParticles' if isMC else ''),
                          truthDRMax=cms.double(spec['R']))


def backToBackFlag(label, channel):
    """Label of the bool product: `channel` passes and has a back-to-back jet in the collection `label`."""
    return label + 'BackToBack' + channel


def _backToBack(process, task, jets, vetoes, b2b, vetoDR, tableName, emptyJets, jetCuts):
    """Per channel of b2b ({channel: {flag, objects, dPhiMin, asymmetryMax, extraJetAlphaMax, extraJets: {src, ptMin,
    absEtaMax, dRJet, dRLepton}}}), BackToBackSelector on `jets` with the
    channel's veto flags, blocked by a leading jet of `emptyJets` without constituents that passes the pt, eta and ID
    `jetCuts`; returns the label of the collection of the jets selected by any channel."""
    missing = sorted(set(b2b) - set(vetoes))
    if missing:
        raise ValueError('%s: back-to-back channels %s need jet cleaning (veto flags)' % (jets, missing))
    # Not a '*Table' label: its table describes the unselected jets and is not written.
    overlap = _add(process, task, jets + 'Overlap',
                   cms.EDProducer('EECJetOverlapProducer', src=cms.InputTag(jets), channels=cms.vstring(*b2b),
                                  vetoSrcs=cms.VInputTag(*[vetoes[c] for c in b2b]), vetoDR=cms.double(vetoDR),
                                  name=cms.string(tableName)))
    for ch, b in b2b.items():
        _add(process, task, backToBackFlag(jets, ch),
             cms.EDProducer('BackToBackSelector', src=cms.InputTag(jets), vetoFlags=cms.InputTag(overlap, ch),
                            objects=cms.InputTag(b['objects']), flag=cms.InputTag(b['flag']),
                            dPhiMin=cms.double(b['dPhiMin']), asymmetryMax=cms.double(b['asymmetryMax']),
                            extraJetAlphaMax=cms.double(b['extraJetAlphaMax']),
                            extraJets=cms.InputTag(b['extraJets']['src']),
                            extraJetPtMin=cms.double(b['extraJets']['ptMin']),
                            extraJetAbsEtaMax=cms.double(b['extraJets']['absEtaMax']),
                            extraJetDRJet=cms.double(b['extraJets']['dRJet']),
                            extraJetDRLepton=cms.double(b['extraJets']['dRLepton']),
                            emptyJets=cms.InputTag(emptyJets), vetoObjects=cms.InputTag(vetoes[ch]),
                            vetoDR=cms.double(vetoDR), ptMin=cms.double(jetCuts['ptMin']),
                            absEtaMax=cms.double(jetCuts['absEtaMax']), idMask=cms.uint32(jetCuts['idMask'])))
    out = _add(process, task, jets + 'B2B',
               cms.EDProducer('EECJetMaskSelector', src=cms.InputTag(jets), channels=cms.vstring(*b2b),
                              masks=cms.VInputTag(*[cms.InputTag(backToBackFlag(jets, c), 'jets') for c in b2b])))
    _add(process, task, out + 'FlagTable',
         cms.EDProducer('EECJetFlagTableProducer', src=cms.InputTag(out), name=cms.string(tableName),
                        flags=cms.VInputTag(*[cms.InputTag(out, c) for c in b2b]),
                        columns=cms.vstring(*['b2b' + c for c in b2b]),
                        docs=cms.vstring(*['selected as the back-to-back jet of %s' % c for c in b2b])))
    return out


def _eventJets(process, label, spec, channels, writeConstituents, task):
    """Mode 'event': per channel of channels {name: {flag, leptonPtrs, boson}}, one pseudo-jet per event
    (EventEECJetProducer, label + name, table name + name) when the channel's flag passes, from spec['src'] candidates
    plus the reco candidates of translator extraSrcs (e.g. lostTracks), without the particles of that channel's selected
    leptons (reco: their source PF candidates; gen: the dressed leptons' daughters); the recoil hemisphere is the
    channel's boson's. translator constituentDetails adds the packed-candidate columns to the constituent table (reco).
    No variations, axes, cleaning flags or back-to-back selection. Returns {name: final label}."""
    for k in ('variations', 'axes', 'jec', 'jerc', 'retag'):
        if spec.get(k):
            raise ValueError('%s: %s is not available for event collections' % (label, k))
    t = spec['translator']
    if t['extraSrcs'] and spec['level'] != 'reco':
        raise ValueError('%s: extraSrcs need reco candidates' % label)
    if t['constituentDetails'] and (spec['level'] != 'reco' or not writeConstituents):
        raise ValueError('%s: constituentDetails needs reco candidates and writeConstituents' % label)
    if not channels:
        raise ValueError('%s: event collections need cleaning channels' % label)
    outs = {}
    for ch, c in channels.items():
        lab, name = label + ch, spec['table']['name'] + ch
        raw = _add(process, task, lab + 'Raw',
                   cms.EDProducer('EventEECJetProducer', src=cms.InputTag(spec['src']),
                                  extraSrcs=cms.VInputTag(*t['extraSrcs']),
                                  applyPuppiWeights=cms.bool(t['applyPuppiWeights']),
                                  puppiValueMap=cms.InputTag(t['puppiValueMap']),
                                  dropAbsPdgIds=cms.vint32(*t['dropAbsPdgIds']), absEtaMax=cms.double(t['absEtaMax']),
                                  minFromPV=cms.int32(t['minFromPV']), excludePtrs=cms.VInputTag(c['leptonPtrs']),
                                  excludeBy=cms.string('sourceCandidates' if spec['level'] == 'reco' else 'daughters'),
                                  requireFlag=cms.InputTag(c['flag']),
                                  recoilHemisphere=cms.bool(t['recoilHemisphere']),
                                  recoilFlags=cms.VInputTag(*([c['flag']] if t['recoilHemisphere'] else [])),
                                  recoilObjects=cms.VInputTag(*([c['boson']] if t['recoilHemisphere'] else []))))
        const = _add(process, task, lab + 'Const', _constSelector(raw, spec['constituentCuts']))
        out = _add(process, task, lab, _jetSelector(const, spec['jetCuts'], (), 0.0))
        _add(process, task, out + 'Table',
             cms.EDProducer('EECJetTableProducer', src=cms.InputTag(out), name=cms.string(name),
                            doc=cms.string(''), writeConstituents=cms.bool(writeConstituents),
                            precision=cms.int32(spec['table']['precision']), axisNames=cms.vstring()))
        if t['constituentDetails']:
            _add(process, task, out + 'ConstituentDetailsTable',
                 cms.EDProducer('EECConstituentPackedTableProducer', jets=cms.InputTag(out),
                                candidates=cms.VInputTag(spec['src'], *t['extraSrcs']), name=cms.string(name),
                                precision=cms.int32(spec['table']['precision'])))
        outs[ch] = out
    return outs


def setupJets(process, label, spec, isMC, vetoSrcs=None, writeConstituents=False, task=None, backToBack=None,
              eventChannels=None, b2bVariables=None):
    """Adds the nominal chain and, in MC, one chain per spec['variations'] entry; returns
    {variationName: final label}, '' = nominal.

    spec keys: level (reco|gen), mode (pat|recluster|event; event: see _eventJets), src, R, translator, jetCuts, constituentCuts, cleaningDR,
    table {name, precision, extraVariables (pat-mode reco jets only; nominal table only)}, retag {taggers, vertices,
    secondaryVertices, jecPayload, variables} (pat-mode reco jets only; the taggers run on a copy of src that only feeds
    the retag variables), jec {correctionFile, mcKey, dataKey, rho} (pat-mode reco jets only: the JEC re-applied from the
    raw momentum before the translator; the table extraVariables then see the re-corrected jets), and for reco 'pat'
    jets jerc {correctionFile, jesKey, jerScaleFactorKey,
    jerScaleFactorUncertaintyKey, jerResolutionKey, rho, genJets, jerSeedSalt} and variations {name: {type, ...}}.
    JER smearing (nominal) is applied to reco 'pat' jets in MC only.
    axes {definitions [{name, type, ...}], subjetJec {correctionFile, mcKey, dataKey, rho}, subjetJer {correctionFile,
    scaleFactorKey, resolutionKey, genSubjets, R, seedSalt} (both reco only; JER in MC only)}:
    EECJetAxisProducer on the translated nominal jets (all constituents), written as <name>* columns of the nominal
    table only.
    backToBack {channel: {flag, objects, dPhiMin, asymmetryMax}}: only the jets selected by these channels'
    BackToBackSelector (labels backToBackFlag(label, channel)) are kept, tabled and returned (nominal chain only).
    b2bVariables {channel: {flag, objects, extraJets: {src, ptMin, absEtaMax, dRJet, dRLepton}}}: no selection; the nominal
    table gets dPhi<channel>, asym<channel> and alpha<channel> columns (EECJetBackToBackVariableTableProducer) for every
    jet; needs the channel's cleaning objects in vetoSrcs.
    """
    if spec['level'] not in ('reco', 'gen') or spec['mode'] not in ('pat', 'recluster', 'event'):
        raise ValueError('%s: level must be reco|gen and mode pat|recluster|event' % label)
    if spec['mode'] == 'event':
        return _eventJets(process, label, spec, eventChannels, writeConstituents, task)
    R = spec['R']
    canJERC = spec['level'] == 'reco' and spec['mode'] == 'pat' and isMC
    jerc = spec.get('jerc')
    variations = spec.get('variations', {}) if isMC else {}
    for name, v in variations.items():
        if v['type'] in ('jes', 'jer') and not canJERC:
            raise ValueError('%s variation %s: JES/JER need reco MiniAOD jets in MC' % (label, name))
    if canJERC and jerc is None:
        raise ValueError('%s: reco MiniAOD jets in MC need a jerc block' % label)
    if backToBack and variations:
        raise ValueError('%s: back-to-back selection with jet variations is not implemented' % label)
    missing = sorted(set(b2bVariables or {}) - set(vetoSrcs or {}))
    if missing:
        raise ValueError('%s: back-to-back variables for %s need jet cleaning (veto sources)' % (label, missing))

    if spec['table'].get('extraVariables') and not (spec['level'] == 'reco' and spec['mode'] == 'pat'):
        raise ValueError('%s: table extraVariables need reco MiniAOD (pat) jets' % label)
    if spec.get('retag', {'taggers': []})['taggers'] and not (spec['level'] == 'reco' and spec['mode'] == 'pat'):
        raise ValueError('%s: retag needs reco MiniAOD (pat) jets' % label)
    if 'jec' in spec and not (spec['level'] == 'reco' and spec['mode'] == 'pat'):
        raise ValueError('%s: jec needs reco MiniAOD (pat) jets' % label)
    tagged = _retag(process, label, spec, task)
    genFlavour = None
    if spec['level'] == 'gen' and spec['mode'] == 'pat':
        # Gen-jet flavour as for NanoAOD GenJetAK8 (PhysicsTools/NanoAOD jetMC_cff), with this collection's radius.
        partons = _add(process, task, label + 'Partons',
                       cms.EDProducer('HadronAndPartonSelector', src=cms.InputTag('generator'),
                                      particles=cms.InputTag('prunedGenParticles'), partonMode=cms.string('Auto'),
                                      fullChainPhysPartons=cms.bool(True)))
        genFlavour = _add(process, task, label + 'FlavourInfos',
                          cms.EDProducer('JetFlavourClustering', jets=cms.InputTag(spec['src']),
                                         bHadrons=cms.InputTag(partons, 'bHadrons'),
                                         cHadrons=cms.InputTag(partons, 'cHadrons'),
                                         partons=cms.InputTag(partons, 'physicsPartons'),
                                         leptons=cms.InputTag(partons, 'leptons'), jetAlgorithm=cms.string('AntiKt'),
                                         rParam=cms.double(R), ghostRescaling=cms.double(1e-18),
                                         hadronFlavourHasPriority=cms.bool(False)))
    jetSrc = _add(process, task, label + 'JEC', _jec(spec, isMC)) if 'jec' in spec else spec['src']

    def tail(name, start, jc, cc):
        c = _add(process, task, label + name + 'Const', _constSelector(start, cc))
        out = _add(process, task, label + name, _jetSelector(c, jc, (), spec['cleaningDR']))
        vetoes = vetoSrcs or {}
        if backToBack and name == '':
            out = _backToBack(process, task, out, vetoes, backToBack, spec['cleaningDR'], spec['table']['name'], start, jc)
        if vetoes:
            # Jets are kept; each channel's overlap flags feed veto<ch> columns and the channel's aggregators.
            _add(process, task, out + 'VetoTable',
                 cms.EDProducer('EECJetOverlapProducer', src=cms.InputTag(out), channels=cms.vstring(*vetoes),
                                vetoSrcs=cms.VInputTag(*vetoes.values()), vetoDR=cms.double(spec['cleaningDR']),
                                name=cms.string(spec['table']['name'] + name)))
        for ch, b in (b2bVariables or {}).items() if name == '' else ():
            _add(process, task, out + 'B2BVariables' + ch + 'Table',
                 cms.EDProducer('EECJetBackToBackVariableTableProducer', src=cms.InputTag(out),
                                objects=cms.InputTag(b['objects']), flag=cms.InputTag(b['flag']),
                                extraJets=cms.InputTag(b['extraJets']['src']), vetoObjects=cms.InputTag(vetoes[ch]),
                                extraJetPtMin=cms.double(b['extraJets']['ptMin']),
                                extraJetAbsEtaMax=cms.double(b['extraJets']['absEtaMax']),
                                extraJetDRJet=cms.double(b['extraJets']['dRJet']),
                                extraJetDRLepton=cms.double(b['extraJets']['dRLepton']),
                                name=cms.string(spec['table']['name']), channel=cms.string(ch)))
        axisNames = [d['name'] for d in spec['axes']['definitions']] if name == '' and 'axes' in spec else []
        _add(process, task, out + 'Table',
             cms.EDProducer('EECJetTableProducer', src=cms.InputTag(out), name=cms.string(spec['table']['name'] + name),
                            doc=cms.string(''), writeConstituents=cms.bool(writeConstituents),
                            precision=cms.int32(spec['table']['precision']), axisNames=cms.vstring(*axisNames)))
        pset = lambda vs: cms.VPSet(*[cms.PSet(name=cms.string(v['name']), expr=cms.string(v['expr']),
                                               type=cms.string(v['type']), doc=cms.string(v['doc']),
                                               precision=cms.int32(v['precision'])) for v in vs if isMC or not v['mcOnly']])
        if name == '' and spec['level'] == 'gen' and spec['mode'] == 'pat':
            _add(process, task, out + 'MCTable',
                 cms.EDProducer('EECGenJetMCTableProducer', src=cms.InputTag(out),
                                jetFlavourInfos=cms.InputTag(genFlavour), genParticles=cms.InputTag('prunedGenParticles'),
                                name=cms.string(spec['table']['name']), dRMax=cms.double(R)))
        extra = spec['table'].get('extraVariables', [])
        taggedVars = spec['retag']['variables'] if tagged else []
        if name == '' and (extra or taggedVars):
            _add(process, task, out + 'ExtTable',
                 cms.EDProducer('EECJetExtensionTableProducer', src=cms.InputTag(out), jets=cms.InputTag(jetSrc),
                                name=cms.string(spec['table']['name']), variables=pset(extra),
                                taggedJets=cms.InputTag(tagged or ''), taggedVariables=pset(taggedVars)))
        return out

    def jer(name, src, direction):
        return _add(process, task, label + name + 'JER', _jerc(src, R, jerc, 'jer', direction))

    def translate(name, src):
        return _add(process, task, label + name + 'Raw', _translator(spec, src))

    nominalStart = translate('', jer('', jetSrc, 'nominal') if canJERC else jetSrc)
    # Variations start from the jets before the axes, so their tables carry no axis columns.
    nominalAxes = (_add(process, task, label + 'Axes', _axes(spec, nominalStart, isMC, backToBack)) if 'axes' in spec
                   else nominalStart)
    result = {'': tail('', nominalAxes, spec['jetCuts'], spec['constituentCuts'])}

    for name, v in variations.items():
        v = dict(v)
        t = v.pop('type')
        if t == 'jes':
            j = _add(process, task, label + name + 'JES', _jerc(jetSrc, R, jerc, 'jes', v['direction']))
            start = translate(name, jer(name, j, 'nominal'))
        elif t == 'jer':
            start = translate(name, jer(name, jetSrc, v['direction']))
        elif t == 'constScale':
            start = _add(process, task, label + name + 'Var',
                         _variation(nominalStart, t, categories=v['categories'], scale=v['scale']))
        elif t == 'constDrop':
            start = _add(process, task, label + name + 'Var',
                         _variation(nominalStart, t, categories=v['categories'],
                                    dropProbability=v['dropProbability'], seedSalt=v['seedSalt']))
        elif t == 'cuts':
            jc = dict(spec['jetCuts'], **v.get('jetCuts', {}))
            cc = dict(spec['constituentCuts'], **v.get('constituentCuts', {}))
            result[name] = tail(name, nominalStart, jc, cc)
            continue
        else:
            raise ValueError('%s variation %s: unknown type %s' % (label, name, t))
        result[name] = tail(name, start, spec['jetCuts'], spec['constituentCuts'])
    return result
