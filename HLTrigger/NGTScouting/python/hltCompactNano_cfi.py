import FWCore.ParameterSet.Config as cms
from PhysicsTools.NanoAOD.common_cff import *
from PhysicsTools.NanoAOD.simpleBeamspotFlatTableProducer_cfi import simpleBeamspotFlatTableProducer

from HLTrigger.NGTScouting.hltTracks_cfi import hltGeneralTrackTable, hltGeneralTrackExtTable

########################################################################################
# Compact track / PF-candidate tables for the NGT scouting NANO (NANO:@NGTScouting).
#
# 1. Do not store what can be recomputed:
#    - the reference point (vx, vy, vz) and the impact parameters w.r.t. the origin (dXY, dZ)
#      follow from dxyBS, dzBS, phi, eta and the beam spot (stored once per event in hltBeamSpot):
#        vx  = x0 - dxyBS sin(phi),  vy = y0 + dxyBS cos(phi),  vz = z0 + dzBS
#        dXY = -vx sin(phi) + vy cos(phi),  dZ = vz - (vx cos(phi) + vy sin(phi)) sinh(eta)
#      so dxyBS / dzBS get 12 / 16 mantissa bits instead of 7;
#    - t0 (always 0 without the MTD);
#    - the PF candidate mass and charge.
# 2. Match the precision to the resolution: track eta, phi at 16 bits, chi2 at 8 bits, small integers.
# 3. Fold the charged PF candidates into their track (hltPFCandidateTrackFoldingTable): the track
#    table gets pfPdgId and pfPtRatio, hltPFCandidate only holds the candidates NOT on a track.
# 4. Add the track -> primary vertex link: hltGeneralTrack_vertexIndex (-1 if none) and
#    hltGeneralTrack_inFit (weight in the vertex fit >= 0.5).
# 5. Add the track covariance where it is needed: the general tracks of the first N primary
#    vertices and of the PF muon candidates (hltGeneralTrackCov, N = maxVertices = 5), and every
#    muon track (hltMuonCov, row i <-> hltMuon row i).
#
# The full candidate list can be rebuilt with HLTrigger/NGTScouting/test/compactNanoTools.py.
########################################################################################

hltBeamSpotTable = simpleBeamspotFlatTableProducer.clone(
    src = cms.InputTag("hltOnlineBeamSpot"),
    name = cms.string("hltBeamSpot"),
    doc = cms.string("hltOnlineBeamSpot: the point (x0, y0, z0) the track dxyBS and dzBS refer to"),
    variables = cms.PSet(
        x0 = Var("x0()", float, doc = "beam spot x (cm)", precision = -1),
        y0 = Var("y0()", float, doc = "beam spot y (cm)", precision = -1),
        z0 = Var("z0()", float, doc = "beam spot z (cm)", precision = -1),
    ),
)

hltGeneralTrackCompactTable = hltGeneralTrackTable.clone(
    doc = "HLT General Track information (compact: reference point and dXY/dZ from dxyBS, dzBS and hltBeamSpot)",
    variables = cms.PSet(
        pt = Var("pt()", "float", doc = "p_T (GeV)"),
        eta = Var("eta()", "float", doc = "#eta", precision = 16),
        phi = Var("phi()", "float", doc = "#phi (rad)", precision = 16),
        charge = Var("charge()", "int16", doc = "charge"),
        nPixelHits = Var("hitPattern().numberOfValidPixelHits()", "uint8", doc = "number of valid pixel hits"),
        nTrkLays = Var("hitPattern().trackerLayersWithMeasurement()", "uint8", doc = "number of tracker layers with measurement"),
        chi2 = Var("chi2()", "float", doc = "Track chi2", precision = 8),
        ndof = Var("ndof()", "float", doc = "Number of degrees of freedom"),
    )
)

hltGeneralTrackCompactExtTable = hltGeneralTrackExtTable.clone(
    precision = 12,     # dxyBS
    precisionDz = cms.int32(16),
)

hltPFCandidateTrackFoldingTable = cms.EDProducer("HLTPFCandidateTrackFoldingTableProducer",
    candidates = cms.InputTag("hltParticleFlowTmp"),
    tracks = cms.InputTag("hltGeneralTracks"),
    trackTableName = cms.string("hltGeneralTrack"),
    candidateTableName = cms.string("hltPFCandidate"),
    maxDeltaEta = cms.double(1e-3),
    maxDeltaPhi = cms.double(1e-3),
    ptRatioPrecision = cms.int32(-1),
    candidatePtPrecision = cms.int32(12),
    candidateEtaPhiPrecision = cms.int32(12),
    skipNonExistingSrc = cms.bool(True),
)

# Track -> primary vertex link, two extension columns of hltGeneralTrack
hltGeneralTrackVertexLinkTable = cms.EDProducer("HLTTrackVertexLinkTableProducer",
    tracks = cms.InputTag("hltGeneralTracks"),
    vertices = cms.InputTag("hltOfflinePrimaryVertices"),
    tableName = cms.string("hltGeneralTrack"),
    minFitWeight = cms.double(0.5),
    skipNonExistingSrc = cms.bool(True),
)

# Covariance of the tracks of the first maxVertices primary vertices and of the PF muon candidates
# (Cholesky form, see the plugin). One row per selected track; trackIndex points to the hltGeneralTrack row.
hltGeneralTrackCovTable = cms.EDProducer("HLTTrackCovarianceTableProducer",
    tracks = cms.InputTag("hltGeneralTracks"),
    vertices = cms.InputTag("hltOfflinePrimaryVertices"),
    pfCandidates = cms.InputTag("hltParticleFlowTmp"),
    selectAll = cms.bool(False),
    tableName = cms.string("hltGeneralTrackCov"),
    maxVertices = cms.uint32(5),
    minTrackWeight = cms.double(0.),
    sigmaPrecision = cms.int32(12),
    diagPrecision = cms.int32(12),
    diagFloor = cms.double(1e-3),
    skipNonExistingSrc = cms.bool(True),
)

# Covariance of every muon track (hltPhase2L3MuonIdTracks, the hltMuon table), in the muon order
hltMuonCovTable = hltGeneralTrackCovTable.clone(
    tracks = "hltPhase2L3MuonIdTracks",
    pfCandidates = "",
    selectAll = True,
    tableName = "hltMuonCov",
)

hltCompactTrackAndPFCandidateTables = cms.Sequence(
    hltBeamSpotTable
    + hltGeneralTrackCompactTable
    + hltGeneralTrackCompactExtTable
    + hltPFCandidateTrackFoldingTable
    + hltGeneralTrackVertexLinkTable
    + hltGeneralTrackCovTable
    + hltMuonCovTable
)
