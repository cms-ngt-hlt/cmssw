#!/usr/bin/env python3
"""Helpers for the compact NGT scouting NANO (NANO:@NGTScouting, see python/hltCompactNano_cfi.py).

In the compact layout
  - hltGeneralTrack has no vx, vy, vz, dXY, dZ, t0: they follow from dxyBS, dzBS, eta, phi and the
    one-row hltBeamSpot table (x0, y0, z0);
  - the charged PF candidates on a general track are folded into it (hltGeneralTrack_pfPdgId != 0,
    hltGeneralTrack_pfPtRatio); hltPFCandidate only holds the candidates that are not on a track;
  - hltGeneralTrack_vertexIndex / _inFit link each track to its primary vertex (hltPrimaryVertex row);
  - hltGeneralTrackCov holds the covariance of the tracks of the first N primary vertices and of the
    PF muon candidates, as C = S L L^T S (see unpack_covariance); trackIndex points to the
    hltGeneralTrack row. hltMuonCov holds the covariance of every muon track, row i <-> hltMuon row i.

Functions work on numpy arrays of ONE event, so they can be used from a PyROOT event loop
(np.asarray(event.hltGeneralTrack_dxyBS)) as well as from uproot.

Run as a script to compare a compact file with a full one written from the same events:
  python3 compactNanoTools.py compact.root full.root [--events N]
(needs uproot and awkward; the full file is e.g. NANO:@Phase2HLT or NANO:@NGTScoutingVal)
"""

import argparse
import sys

import numpy as np

# masses assumed for the rebuilt charged candidates (the stored candidate mass is dropped)
_MASS = {11: 0.000511, 13: 0.105658, 211: 0.139570}


def track_reference_point(dxyBS, dzBS, eta, phi, x0, y0, z0):
    """Return vx, vy, vz, dXY, dZ (w.r.t. the origin) of the tracks.

    The reference point of a general track is its point of closest approach to the beam spot in the
    transverse plane, so two impact parameters w.r.t. the beam spot define it."""
    dxyBS, dzBS, eta, phi = (np.asarray(a, dtype=np.float64) for a in (dxyBS, dzBS, eta, phi))
    sphi, cphi = np.sin(phi), np.cos(phi)
    vx = x0 - dxyBS * sphi
    vy = y0 + dxyBS * cphi
    vz = z0 + dzBS
    dXY = -vx * sphi + vy * cphi
    dZ = vz - (vx * cphi + vy * sphi) * np.sinh(eta)
    return vx, vy, vz, dXY, dZ


def rebuild_pf_candidates(trk_pt, trk_eta, trk_phi, trk_charge, trk_pfPdgId, trk_pfPtRatio,
                          cand_pt, cand_eta, cand_phi, cand_pdgId):
    """Return the full PF candidate list as a dict of arrays:
    pt, eta, phi, pdgId, charge, mass, trackIndex (-1 for candidates not on a track).

    The folded (charged, on-track) candidates come first, in track order, then the others.
    The original candidate order is not recoverable; the mass is the nominal one for e, mu, pi
    and 0 for everything else."""
    trk_pfPdgId = np.asarray(trk_pfPdgId)
    onTrack = np.nonzero(trk_pfPdgId != 0)[0]
    cand_pdgId = np.asarray(cand_pdgId)

    pt = np.concatenate([np.asarray(trk_pt)[onTrack] * np.asarray(trk_pfPtRatio)[onTrack], cand_pt])
    eta = np.concatenate([np.asarray(trk_eta)[onTrack], cand_eta])
    phi = np.concatenate([np.asarray(trk_phi)[onTrack], cand_phi])
    pdgId = np.concatenate([trk_pfPdgId[onTrack], cand_pdgId]).astype(np.int32)
    # charge of the folded candidates is the track charge; for the others it follows from pdgId
    charge = np.concatenate([np.asarray(trk_charge)[onTrack], _charge_from_pdgId(cand_pdgId)]).astype(np.int32)
    mass = np.array([_MASS.get(abs(int(p)), 0.0) for p in pdgId], dtype=np.float64)
    trackIndex = np.concatenate([onTrack, np.full(len(cand_pdgId), -1)]).astype(np.int32)
    return dict(pt=pt, eta=eta, phi=phi, pdgId=pdgId, charge=charge, mass=mass, trackIndex=trackIndex)


# ----------------------------------------------------------------------------------------------
# track covariance (hltGeneralTrackCov), parameters (q/p, lambda, phi, dxy, dsz)
# ----------------------------------------------------------------------------------------------

COV_OFFDIAG = [(i, j) for i in range(1, 5) for j in range(i)]  # l10, l20, l21, l30, ... l43
COV_SCALE = 32767.0


def _round_mantissa(x, bits):
    """Same rounding as MiniFloatConverter::reduceMantissaToNbitsRounding (bits < 0: untouched)."""
    x = np.atleast_1d(np.asarray(x, dtype=np.float32))
    if bits < 0 or bits >= 23:
        return x
    shift = np.uint32(23 - bits)
    mask = np.uint32((0xFFFFFFFF >> int(shift)) << int(shift))
    test = np.uint32(1 << (int(shift) - 1))
    maxn = np.uint32((1 << bits) - 2)
    i32 = x.view(np.uint32).copy()
    mant = (i32 & np.uint32(0x007FFFFF)) >> shift
    mant = np.where(mant < maxn, mant + np.uint32(1), mant).astype(np.uint32)
    up = (i32 & np.uint32(0xFF800000)) | (mant << shift)
    out = np.where((i32 & test) != 0, up, i32 & mask).astype(np.uint32)
    return out.view(np.float32)


def pack_covariance(cov, sigmaBits=12, diagBits=12, diagFloor=1e-3):
    """Python mirror of HLTTrackCovarianceTableProducer::pack, for one 5x5 matrix.
    Returns s (5), d (4), l (10 int16) as stored in the table."""
    cov = np.asarray(cov, dtype=np.float64)
    var = np.diag(cov)
    s = np.where(var > 0, np.sqrt(np.clip(var, 0, None)), 0.0)
    r = np.eye(5)
    for i in range(5):
        for j in range(5):
            if i != j and s[i] > 0 and s[j] > 0:
                r[i, j] = cov[i, j] / (s[i] * s[j])
    L = np.zeros((5, 5))
    for i in range(5):
        for j in range(i):
            L[i, j] = np.clip((r[i, j] - np.dot(L[i, :j], L[j, :j])) / L[j, j], -1, 1)
        d2 = r[i, i] - np.dot(L[i, :i], L[i, :i])
        L[i, i] = max(np.sqrt(d2) if d2 > 0 else 0.0, diagFloor)
    d = np.array([L[i, i] for i in range(1, 5)])
    l = np.array([np.round(np.clip(L[i, j], -1, 1) * COV_SCALE) for i, j in COV_OFFDIAG]).astype(np.int16)
    return _round_mantissa(s, sigmaBits), _round_mantissa(d, diagBits), l


def unpack_covariance(s, d, l):
    """Rebuild the covariance matrices from the hltGeneralTrackCov columns.

    s: (n, 5) uncertainties s0..s4; d: (n, 4) diagonal d1..d4; l: (n, 10) l10, l20, l21, ... l43.
    Returns an (n, 5, 5) array. Order of the parameters: q/p, lambda, phi, dxy, dsz."""
    s = np.atleast_2d(np.asarray(s, dtype=np.float64))
    d = np.atleast_2d(np.asarray(d, dtype=np.float64))
    l = np.atleast_2d(np.asarray(l, dtype=np.float64))
    n = s.shape[0]
    L = np.zeros((n, 5, 5))
    L[:, 0, 0] = 1.0
    for k in range(4):
        L[:, k + 1, k + 1] = d[:, k]
    for k, (i, j) in enumerate(COV_OFFDIAG):
        L[:, i, j] = l[:, k] / COV_SCALE
    R = L @ np.transpose(L, (0, 2, 1))
    return s[:, :, None] * R * s[:, None, :]


def covariance_columns(arrays, i, table="hltGeneralTrackCov"):
    """(s, d, l) of event i from a dict of <table>_* arrays (uproot, library='np')."""
    s = np.stack([arrays[f"{table}_s{k}"][i] for k in range(5)], axis=1)
    d = np.stack([arrays[f"{table}_d{k}"][i] for k in range(1, 5)], axis=1)
    l = np.stack([arrays[f"{table}_l{a}{b}"][i] for a, b in COV_OFFDIAG], axis=1)
    return s, d, l


def _n_not_positive_definite(s, d, l):
    if len(s) == 0:
        return 0
    eig = np.linalg.eigvalsh(unpack_covariance(s, d, l))
    return int(np.sum(eig.min(axis=1) <= 0))


def _charge_from_pdgId(pdgId):
    """PF pdgId convention: 211 is pi+, 11 is e-, 13 is mu-; neutrals (22, 130, 1, 2) have charge 0."""
    pdgId = np.asarray(pdgId)
    a = np.abs(pdgId)
    q = np.zeros(len(pdgId), dtype=np.int32)
    q[a == 211] = np.sign(pdgId[a == 211])
    lep = (a == 11) | (a == 13)
    q[lep] = -np.sign(pdgId[lep])
    return q


# ----------------------------------------------------------------------------------------------
# closure check: compact file against a full file written from the same events
# ----------------------------------------------------------------------------------------------

def _closure(compact, full, maxEvents):
    import uproot

    tc = uproot.open(compact)["Events"]
    tf = uproot.open(full)["Events"]
    keyc = tc.arrays(["run", "luminosityBlock", "event"], library="np")
    keyf = tf.arrays(["run", "luminosityBlock", "event"], library="np")
    indexf = {k: i for i, k in enumerate(zip(keyf["run"], keyf["luminosityBlock"], keyf["event"]))}

    c = tc.arrays(filter_name=["hltGeneralTrack_*", "hltPFCandidate_*", "hltBeamSpot_*", "hltGeneralTrackCov_*",
                               "hltMuonCov_*", "nhltMuon", "hltPrimaryVertex_nTracks"],
                  library="np")
    hasCov = "hltGeneralTrackCov_s0" in c
    hasMuCov = "hltMuonCov_s0" in c
    hasLink = "hltGeneralTrack_vertexIndex" in c
    nCov = nCovBad = nMuCov = nMuCovBad = nVtx = nVtxBad = 0
    f = tf.arrays(filter_name=["hltGeneralTrack_*", "hltPFCandidate_*"], library="np")

    nEv = nBadRef = nBadCand = 0
    worstRef = 0.0
    for ic, k in enumerate(zip(keyc["run"], keyc["luminosityBlock"], keyc["event"])):
        if k not in indexf:
            continue
        jf = indexf[k]
        if maxEvents and nEv >= maxEvents:
            break
        nEv += 1

        if len(c["hltGeneralTrack_pt"][ic]) != len(f["hltGeneralTrack_pt"][jf]):
            # the two files do not hold the same tracks: nothing else can be compared
            nBadRef += 1
            nBadCand += 1
            continue

        vx, vy, vz, dXY, dZ = track_reference_point(
            c["hltGeneralTrack_dxyBS"][ic], c["hltGeneralTrack_dzBS"][ic],
            c["hltGeneralTrack_eta"][ic], c["hltGeneralTrack_phi"][ic],
            c["hltBeamSpot_x0"][ic], c["hltBeamSpot_y0"][ic], c["hltBeamSpot_z0"][ic])
        d = max((np.max(np.abs(a - f["hltGeneralTrack_" + n][jf]), initial=0.0)
                 for a, n in ((vx, "vx"), (vy, "vy"), (vz, "vz"))), default=0.0)
        worstRef = max(worstRef, d)
        nBadRef += int(d > 1e-3)

        nTrk = len(c["hltGeneralTrack_pt"][ic])
        if hasCov:
            # every matrix positive definite, every track index valid and used once
            idx = np.asarray(c["hltGeneralTrackCov_trackIndex"][ic])
            if len(idx):
                nCov += len(idx)
                nCovBad += _n_not_positive_definite(*covariance_columns(c, ic))
                if idx.min() < 0 or idx.max() >= nTrk or len(np.unique(idx)) != len(idx):
                    nCovBad += 1
        if hasMuCov:
            # one matrix per muon, all positive definite
            nMu = int(c["nhltMuon"][ic]) if "nhltMuon" in c else len(c["hltMuonCov_s0"][ic])
            nMuCov += len(c["hltMuonCov_s0"][ic])
            nMuCovBad += _n_not_positive_definite(*covariance_columns(c, ic, "hltMuonCov"))
            nMuCovBad += int(len(c["hltMuonCov_s0"][ic]) != nMu)
        if hasLink and "hltPrimaryVertex_nTracks" in c:
            # the tracks flagged inFit reproduce the vertex nTracks (stored as uint8 in NANO)
            vidx = np.asarray(c["hltGeneralTrack_vertexIndex"][ic])
            fit = np.asarray(c["hltGeneralTrack_inFit"][ic]) != 0
            nt = np.asarray(c["hltPrimaryVertex_nTracks"][ic]).astype(np.int64)
            counts = np.bincount(vidx[fit & (vidx >= 0)], minlength=len(nt))[:len(nt)]
            nVtx += len(nt)
            nVtxBad += int(np.sum((counts % 256) != (nt % 256)))
            nVtxBad += int(np.any(vidx >= len(nt)))

        rebuilt = rebuild_pf_candidates(
            c["hltGeneralTrack_pt"][ic], c["hltGeneralTrack_eta"][ic], c["hltGeneralTrack_phi"][ic],
            c["hltGeneralTrack_charge"][ic], c["hltGeneralTrack_pfPdgId"][ic], c["hltGeneralTrack_pfPtRatio"][ic],
            c["hltPFCandidate_pt"][ic], c["hltPFCandidate_eta"][ic], c["hltPFCandidate_phi"][ic],
            c["hltPFCandidate_pdgId"][ic])
        if len(rebuilt["pt"]) != len(f["hltPFCandidate_pt"][jf]):
            nBadCand += 1
            continue
        # compare as sorted lists: the candidate order is not kept
        for var, tol in (("pt", 1e-3), ("eta", 2e-3), ("phi", 2e-3)):
            a = np.sort(rebuilt[var])
            b = np.sort(np.asarray(f["hltPFCandidate_" + var][jf], dtype=np.float64))
            if np.any(np.abs(a - b) > tol * np.maximum(1.0, np.abs(b))):
                nBadCand += 1
                break

    print(f"events compared                         : {nEv}")
    print(f"worst reference-point difference (cm)   : {worstRef:.3g}  (events above 1e-3 cm: {nBadRef})")
    print(f"events whose rebuilt candidates differ  : {nBadCand}")
    if hasCov:
        print(f"track covariances checked               : {nCov}, not positive definite or bad index: {nCovBad}")
        nBadCand += nCovBad
    if hasMuCov:
        print(f"muon covariances checked                : {nMuCov}, not positive definite or wrong count: {nMuCovBad}")
        nBadCand += nMuCovBad
    if hasLink:
        print(f"vertices checked (inFit tracks = nTracks): {nVtx}, mismatches: {nVtxBad}")
        nBadCand += nVtxBad
    if nEv == 0:
        print("no event in common between the two files")
        return 1
    return 0 if (nBadRef == 0 and nBadCand == 0) else 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("compact", help="NANO file written with NANO:@NGTScouting")
    parser.add_argument("full", help="NANO file with the full track and PF candidate tables, same events")
    parser.add_argument("--events", type=int, default=0, help="max number of events to compare (0 = all)")
    args = parser.parse_args()
    sys.exit(_closure(args.compact, args.full, args.events))
