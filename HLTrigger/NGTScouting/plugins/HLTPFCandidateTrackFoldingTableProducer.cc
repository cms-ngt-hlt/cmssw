// HLTPFCandidateTrackFoldingTableProducer
//
// Removes the redundancy between the PF candidates and the general tracks in the NGT scouting NANO.
// A charged PF candidate that sits on a general track is "folded" into that track: only what the
// track cannot tell is stored, as two extension columns of the track table
//   pfPdgId   : pdgId of the PF candidate on the track, 0 if none
//   pfPtRatio : candidate pt / track pt (exactly 1 for most candidates, compresses to almost nothing)
// The candidate's eta and phi are those of the track, its charge follows from pfPdgId.
// All the other candidates (neutrals, HF, the few charged ones without a usable general track) are
// written with their own kinematics in a second, independent table.
//
// A candidate is folded only if
//   - its trackRef points into the very same hltGeneralTracks product (PF muons may point elsewhere),
//   - its direction is the one of the track within maxDeltaEta / maxDeltaPhi,
//   - no other candidate has already been folded into that track.
//
// Lost with respect to the full hltPFCandidate table: the candidate mass and the candidate order.

#include <cmath>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "DataFormats/Math/interface/deltaPhi.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "DataFormats/ParticleFlowCandidate/interface/PFCandidate.h"
#include "DataFormats/ParticleFlowCandidate/interface/PFCandidateFwd.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/TrackReco/interface/TrackFwd.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"

class HLTPFCandidateTrackFoldingTableProducer : public edm::global::EDProducer<> {
public:
  explicit HLTPFCandidateTrackFoldingTableProducer(const edm::ParameterSet&);
  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions);

private:
  void produce(edm::StreamID, edm::Event&, const edm::EventSetup&) const override;

  const edm::EDGetTokenT<reco::PFCandidateCollection> candsToken_;
  const edm::EDGetTokenT<reco::TrackCollection> tracksToken_;
  const std::string trackTableName_;
  const std::string candTableName_;
  const double maxDeltaEta_;
  const double maxDeltaPhi_;
  const int ptRatioPrecision_;
  const int candPtPrecision_;
  const int candEtaPhiPrecision_;
  const bool skipNonExistingSrc_;
};

HLTPFCandidateTrackFoldingTableProducer::HLTPFCandidateTrackFoldingTableProducer(const edm::ParameterSet& params)
    : candsToken_(consumes(params.getParameter<edm::InputTag>("candidates"))),
      tracksToken_(consumes(params.getParameter<edm::InputTag>("tracks"))),
      trackTableName_(params.getParameter<std::string>("trackTableName")),
      candTableName_(params.getParameter<std::string>("candidateTableName")),
      maxDeltaEta_(params.getParameter<double>("maxDeltaEta")),
      maxDeltaPhi_(params.getParameter<double>("maxDeltaPhi")),
      ptRatioPrecision_(params.getParameter<int>("ptRatioPrecision")),
      candPtPrecision_(params.getParameter<int>("candidatePtPrecision")),
      candEtaPhiPrecision_(params.getParameter<int>("candidateEtaPhiPrecision")),
      skipNonExistingSrc_(params.getParameter<bool>("skipNonExistingSrc")) {
  produces<nanoaod::FlatTable>(trackTableName_);
  produces<nanoaod::FlatTable>(candTableName_);
}

void HLTPFCandidateTrackFoldingTableProducer::produce(edm::StreamID,
                                                      edm::Event& iEvent,
                                                      const edm::EventSetup&) const {
  const auto candsHandle = iEvent.getHandle(candsToken_);
  const auto tracksHandle = iEvent.getHandle(tracksToken_);

  if (!skipNonExistingSrc_) {
    // dereference to throw the usual ProductNotFound exception
    (void)*candsHandle;
    (void)*tracksHandle;
  }

  const size_t nTracks = tracksHandle.isValid() ? tracksHandle->size() : 0;

  // per-track extension columns
  std::vector<int16_t> pfPdgId(nTracks, 0);
  std::vector<float> pfPtRatio(nTracks, 0.f);

  // candidates that are not folded
  std::vector<float> pt, eta, phi;
  std::vector<int16_t> pdgId;

  size_t nFolded = 0;
  if (candsHandle.isValid()) {
    const auto& cands = *candsHandle;
    pt.reserve(cands.size());
    eta.reserve(cands.size());
    phi.reserve(cands.size());
    pdgId.reserve(cands.size());

    const edm::ProductID tracksId = tracksHandle.isValid() ? tracksHandle.id() : edm::ProductID();

    for (const auto& cand : cands) {
      bool folded = false;
      const reco::TrackRef& trk = cand.trackRef();
      if (tracksHandle.isValid() && trk.isNonnull() && trk.id() == tracksId) {
        const size_t key = trk.key();
        const reco::Track& track = (*tracksHandle)[key];
        if (pfPdgId[key] == 0 && track.pt() > 0. && std::abs(cand.eta() - track.eta()) < maxDeltaEta_ &&
            std::abs(reco::deltaPhi(cand.phi(), track.phi())) < maxDeltaPhi_) {
          pfPdgId[key] = static_cast<int16_t>(cand.pdgId());
          pfPtRatio[key] = static_cast<float>(cand.pt() / track.pt());
          folded = true;
          ++nFolded;
        }
      }
      if (!folded) {
        pt.push_back(cand.pt());
        eta.push_back(cand.eta());
        phi.push_back(cand.phi());
        pdgId.push_back(static_cast<int16_t>(cand.pdgId()));
      }
    }
  } else if (skipNonExistingSrc_) {
    edm::LogWarning("HLTPFCandidateTrackFoldingTableProducer") << "PF candidate collection not found";
  }

  LogDebug("HLTPFCandidateTrackFoldingTableProducer")
      << nFolded << " candidates folded into " << nTracks << " tracks, " << pt.size() << " kept apart";

  auto trackTable = std::make_unique<nanoaod::FlatTable>(nTracks, trackTableName_, false, /*extension*/ true);
  trackTable->addColumn<int16_t>(
      "pfPdgId", pfPdgId, "pdgId of the PF candidate on this track (its charge is the track charge), 0 if none");
  trackTable->addColumn<float>(
      "pfPtRatio", pfPtRatio, "pt of the PF candidate on this track / track pt, 0 if none", ptRatioPrecision_);

  auto candTable = std::make_unique<nanoaod::FlatTable>(pt.size(), candTableName_, false, /*extension*/ false);
  candTable->setDoc(
      "HLT PF candidates NOT on a general track (the charged ones on a track are folded into " + trackTableName_ +
      ": pfPdgId, pfPtRatio)");
  candTable->addColumn<float>("pt", pt, "p_T (GeV)", candPtPrecision_);
  candTable->addColumn<float>("eta", eta, "#eta", candEtaPhiPrecision_);
  candTable->addColumn<float>("phi", phi, "#phi (rad)", candEtaPhiPrecision_);
  candTable->addColumn<int16_t>("pdgId", pdgId, "PDG code assigned by the event reconstruction; charge follows");

  iEvent.put(std::move(trackTable), trackTableName_);
  iEvent.put(std::move(candTable), candTableName_);
}

void HLTPFCandidateTrackFoldingTableProducer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("candidates", edm::InputTag("hltParticleFlowTmp"));
  desc.add<edm::InputTag>("tracks", edm::InputTag("hltGeneralTracks"));
  desc.add<std::string>("trackTableName", "hltGeneralTrack")
      ->setComment("name of the (already existing) track table the extension columns are added to");
  desc.add<std::string>("candidateTableName", "hltPFCandidate")
      ->setComment("name of the table of the candidates that are not folded");
  desc.add<double>("maxDeltaEta", 1e-3)->setComment("max |eta(cand) - eta(track)| to fold a candidate");
  desc.add<double>("maxDeltaPhi", 1e-3)->setComment("max |dphi(cand, track)| to fold a candidate");
  desc.add<int>("ptRatioPrecision", -1)->setComment("mantissa bits of pfPtRatio, -1 = full");
  desc.add<int>("candidatePtPrecision", 12)->setComment("mantissa bits of pt of the non-folded candidates");
  desc.add<int>("candidateEtaPhiPrecision", 12)
      ->setComment("mantissa bits of eta and phi of the non-folded candidates");
  desc.add<bool>("skipNonExistingSrc", true);
  descriptions.addWithDefaultLabel(desc);
}

DEFINE_FWK_MODULE(HLTPFCandidateTrackFoldingTableProducer);
