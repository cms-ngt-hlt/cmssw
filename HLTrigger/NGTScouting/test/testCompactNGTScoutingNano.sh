#!/bin/bash
#
# Test of the compact NGT scouting NANO (NANO:@NGTScouting, python/hltCompactNano_cfi.py):
#   step2: re-run the HLT (NGTScouting menu), write the compact NANO and an EDM file with every product
#   step3: from the same EDM file, write the full NANO tables (NANO:@Phase2HLT) as the reference
#   checks:
#     - the compact NANO has the new columns (vertex link, hltGeneralTrackCov, hltMuonCov) and not the dropped ones
#     - closure: recomputed track reference point and rebuilt PF candidates against the full NANO
#       (compactNanoTools.py, needs uproot); covariances positive definite, valid track indices
#     - size report: bytes per event of the track and PF candidate branches in the two files
#
# Usage: testCompactNGTScoutingNano.sh [unitTest]

function die { echo $1: status $2 ;  exit $2; }

# input source
UNITFILE="/store/relval/CMSSW_20_0_0_pre1/RelValTTbar_14TeV/GEN-SIM-DIGI-RAW/PU_150X_mcRun4_realistic_v1_STD_D121_RegeneratedGS_PU-v1/2590000/0033230b-a131-453a-95c0-fe14d5027d1f.root"
LOCALPATH='/eos/cms/store/relval/CMSSW_20_0_0_pre1/RelValTTbar_14TeV/GEN-SIM-DIGI-RAW/PU_150X_mcRun4_realistic_v1_STD_D121_RegeneratedGS_PU-v1/2590000/'

if [[ "$1" == "unitTest" ]]; then
    echo "Running in UNIT TEST mode"
    ALL_FILES="$UNITFILE"
    NEVENTS=10
    NTHREADS=4
else
    echo "Input source: |${LOCALPATH}|"
    LOCALFILES=$(ls ${LOCALPATH})
    ALL_FILES=""
    for f in ${LOCALFILES[@]}; do
        ALL_FILES+="file:${LOCALPATH}/${f},"
    done
    ALL_FILES="${ALL_FILES%?}"  # drop last comma
    NEVENTS=100
    NTHREADS=24
fi

echo "Discovered files: $ALL_FILES"

# directory of this script (SCRAM_TEST_PATH when run by scram b runtests)
TESTDIR="${SCRAM_TEST_PATH:-$(cd "$(dirname "$0")" && pwd)}"

## Step 2: reHLT + compact NANO; the EDM file keeps only the products of this process (HLTX) for step 3
cmsDriver.py step2 -s L1P2GT,HLT:NGTScouting,NANO:@NGTScouting \
	     --conditions auto:phase2_realistic_T35 \
	     --datatier GEN-SIM-DIGI-RAW-HLTDEBUG,NANOAODSIM \
	     -n ${NEVENTS} \
	     --eventcontent FEVTDEBUGHLT,NANOAODSIM \
	     --geometry ExtendedRun4D110 \
	     --era Phase2C17I13M9 \
	     --procModifier alpaka,ngtScouting \
	     --filein $ALL_FILES \
	     --nThreads ${NTHREADS} \
	     --process HLTX \
	     --fileout file:step2.root \
	     --customise_commands='process.hltTriggerObjP4Table.triggerEvent=cms.InputTag("hltTriggerSummaryAOD","","@currentProcess"); process.FEVTDEBUGHLToutput.outputCommands = ["drop *", "keep *_*_*_HLTX"]' \
	     --inputCommands='keep *, drop *_hlt*_*_HLT, drop triggerTriggerFilterObjectWithRefs_l1t*_*_HLT' \
	     --python_filename step2_compactNano.py || die "cmsRun step2_compactNano.py failed" $?

## Step 3: full NANO tables from the same HLT products (reference for the closure)
cmsDriver.py step3 -s NANO:@Phase2HLT \
	     --conditions auto:phase2_realistic_T35 \
	     --datatier NANOAODSIM \
	     -n -1 \
	     --eventcontent NANOAODSIM \
	     --geometry ExtendedRun4D110 \
	     --era Phase2C17I13M9 \
	     --procModifier alpaka,ngtScouting \
	     --filein file:step2.root \
	     --nThreads ${NTHREADS} \
	     --process NANO \
	     --fileout file:step3_fullNano.root \
	     --customise_commands='process.hltTriggerObjP4Table.triggerEvent=cms.InputTag("hltTriggerSummaryAOD","","HLTX")' \
	     --python_filename step3_fullNano.py || die "cmsRun step3_fullNano.py failed" $?

COMPACT=step2_inNANOAODSIM.root
FULL=step3_fullNano.root

## Check the content of the compact NANO, and report the sizes
python3 - "$COMPACT" "$FULL" <<'@EOF' || die "compact NANO content check failed" $?
import sys
import ROOT

compact, full = sys.argv[1], sys.argv[2]
fc, ff = ROOT.TFile.Open(compact), ROOT.TFile.Open(full)
tc, tf = fc.Get("Events"), ff.Get("Events")
bc = {b.GetName() for b in tc.GetListOfBranches()}
bf = {b.GetName() for b in tf.GetListOfBranches()}

errors = []
for b in ("hltGeneralTrack_pfPdgId", "hltGeneralTrack_pfPtRatio", "hltGeneralTrack_dxyBS", "hltGeneralTrack_dzBS",
          "hltBeamSpot_x0", "hltBeamSpot_y0", "hltBeamSpot_z0", "hltPFCandidate_pt", "hltPFCandidate_pdgId",
          "hltGeneralTrackCov_trackIndex", "hltGeneralTrackCov_s0", "hltGeneralTrackCov_d4",
          "hltGeneralTrackCov_l43", "hltGeneralTrack_vertexIndex", "hltGeneralTrack_inFit",
          "hltMuonCov_s0", "hltMuonCov_d1", "hltMuonCov_l10"):
    if b not in bc:
        errors.append(f"missing in the compact NANO: {b}")
for b in ("hltGeneralTrack_vx", "hltGeneralTrack_vy", "hltGeneralTrack_vz", "hltGeneralTrack_dXY",
          "hltGeneralTrack_dZ", "hltGeneralTrack_t0", "hltPFCandidate_mass", "hltPFCandidate_charge",
          "hltPFCandidate_trackIndex", "hltGeneralTrackCov_vertexIndex", "hltMuonCov_trackIndex"):
    if b in bc:
        errors.append(f"should not be in the compact NANO: {b}")
for b in ("hltGeneralTrack_vx", "hltPFCandidate_mass", "hltPFCandidate_trackIndex"):
    if b not in bf:
        errors.append(f"missing in the full NANO: {b}")

nc, nf = tc.GetEntries(), tf.GetEntries()
if nc == 0:
    errors.append("the compact NANO has no events")

def bytesPerEvent(tree, prefixes, n):
    tot = 0
    for b in tree.GetListOfBranches():
        if any(b.GetName().startswith(p) for p in prefixes):
            tot += b.GetZipBytes("*")
    return tot / max(n, 1)

def meanOf(tree, expr):
    n = tree.Draw(expr, "", "goff")
    return sum(tree.GetV1()[i] for i in range(n)) / n if n > 0 else 0.

if nc and nf:
    # averages per event: the full file may hold more events (no DST selection in step 3)
    candsCompact = meanOf(tc, "nhltPFCandidate")
    candsFull = meanOf(tf, "nhltPFCandidate")
    print(f"PF candidates per event, kept apart in compact NANO : {candsCompact:.1f}")
    print(f"PF candidates per event, full NANO                  : {candsFull:.1f}")
    if not candsCompact < candsFull:
        errors.append("no PF candidate was folded into a track")

    print(f"{'compressed bytes / event':32s} {'compact':>10s} {'full':>10s}")
    for label, prefixes in (("hltGeneralTrack", ("hltGeneralTrack_", "nhltGeneralTrack")),
                            ("hltPFCandidate", ("hltPFCandidate_", "nhltPFCandidate")),
                            ("hltBeamSpot", ("hltBeamSpot_",)),
                            ("hltGeneralTrackCov", ("hltGeneralTrackCov_", "nhltGeneralTrackCov")),
                            ("hltMuonCov", ("hltMuonCov_", "nhltMuonCov"))):
        print(f"{label:32s} {bytesPerEvent(tc, prefixes, nc):10.0f} {bytesPerEvent(tf, prefixes, nf):10.0f}")
    print(f"{'Events tree, all branches':32s} {tc.GetZipBytes() / nc:10.0f} {tf.GetZipBytes() / nf:10.0f}")

for e in errors:
    print("ERROR:", e)
sys.exit(1 if errors else 0)
@EOF

## Closure: recompute / rebuild from the compact NANO and compare with the full one
if python3 -c 'import uproot' 2>/dev/null; then
    python3 "${TESTDIR}/compactNanoTools.py" "$COMPACT" "$FULL" || die "compact NANO closure failed" $?
else
    echo "WARNING: uproot not available, closure check skipped"
fi

echo "compact NGT scouting NANO test passed"
