// HLTTrackVertexLinkTableProducer
//
// Track -> primary vertex link, as two extension columns of the track table (one value per track):
//   vertexIndex : index of the vertex the track belongs to (row of hltPrimaryVertex), -1 if none
//   inFit       : 1 if the weight of the track in that vertex fit is >= minFitWeight (default 0.5)
// A track is in at most one vertex, so one index per track is the whole relation. Should a track
// appear in several vertices, the one where it has the largest weight is kept.

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/TrackReco/interface/TrackFwd.h"
#include "DataFormats/VertexReco/interface/Vertex.h"
#include "DataFormats/VertexReco/interface/VertexFwd.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"

class HLTTrackVertexLinkTableProducer : public edm::global::EDProducer<> {
public:
  explicit HLTTrackVertexLinkTableProducer(const edm::ParameterSet&);
  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions);

private:
  void produce(edm::StreamID, edm::Event&, const edm::EventSetup&) const override;

  const edm::EDGetTokenT<reco::TrackCollection> tracksToken_;
  const edm::EDGetTokenT<reco::VertexCollection> verticesToken_;
  const std::string tableName_;
  const double minFitWeight_;
  const bool skipNonExistingSrc_;
};

HLTTrackVertexLinkTableProducer::HLTTrackVertexLinkTableProducer(const edm::ParameterSet& params)
    : tracksToken_(consumes(params.getParameter<edm::InputTag>("tracks"))),
      verticesToken_(consumes(params.getParameter<edm::InputTag>("vertices"))),
      tableName_(params.getParameter<std::string>("tableName")),
      minFitWeight_(params.getParameter<double>("minFitWeight")),
      skipNonExistingSrc_(params.getParameter<bool>("skipNonExistingSrc")) {
  produces<nanoaod::FlatTable>(tableName_);
}

void HLTTrackVertexLinkTableProducer::produce(edm::StreamID, edm::Event& iEvent, const edm::EventSetup&) const {
  const auto tracksHandle = iEvent.getHandle(tracksToken_);
  const auto verticesHandle = iEvent.getHandle(verticesToken_);
  if (!skipNonExistingSrc_) {
    (void)*tracksHandle;
    (void)*verticesHandle;
  }

  const size_t nTracks = tracksHandle.isValid() ? tracksHandle->size() : 0;
  std::vector<int16_t> vertexIndex(nTracks, -1);
  std::vector<uint8_t> inFit(nTracks, 0);
  std::vector<float> bestWeight(nTracks, -1.f);

  if (tracksHandle.isValid() && verticesHandle.isValid()) {
    const edm::ProductID tracksId = tracksHandle.id();
    const auto& vertices = *verticesHandle;
    size_t nForeign = 0;
    for (size_t iv = 0; iv < vertices.size(); ++iv) {
      const reco::Vertex& vtx = vertices[iv];
      for (auto it = vtx.tracks_begin(); it != vtx.tracks_end(); ++it) {
        if (it->id() != tracksId) {
          ++nForeign;
          continue;
        }
        const size_t key = it->key();
        if (key >= nTracks)
          continue;
        const float w = vtx.trackWeight(*it);
        if (w > bestWeight[key]) {
          bestWeight[key] = w;
          vertexIndex[key] = static_cast<int16_t>(iv);
          inFit[key] = (w >= minFitWeight_) ? 1 : 0;
        }
      }
    }
    if (nForeign > 0)
      edm::LogWarning("HLTTrackVertexLinkTableProducer")
          << nForeign << " vertex tracks do not point to the input track collection and are skipped";
  } else if (skipNonExistingSrc_) {
    edm::LogWarning("HLTTrackVertexLinkTableProducer") << "track or vertex collection not found";
  }

  auto table = std::make_unique<nanoaod::FlatTable>(nTracks, tableName_, false, /*extension*/ true);
  table->addColumn<int16_t>("vertexIndex", vertexIndex, "index of the primary vertex of the track, -1 if none");
  table->addColumn<uint8_t>(
      "inFit", inFit, "1 if the weight of the track in the vertex fit is >= " + std::to_string(minFitWeight_));
  iEvent.put(std::move(table), tableName_);
}

void HLTTrackVertexLinkTableProducer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("tracks", edm::InputTag("hltGeneralTracks"));
  desc.add<edm::InputTag>("vertices", edm::InputTag("hltOfflinePrimaryVertices"));
  desc.add<std::string>("tableName", "hltGeneralTrack")->setComment("name of the track table to extend");
  desc.add<double>("minFitWeight", 0.5)->setComment("minimum weight in the vertex fit for inFit = 1");
  desc.add<bool>("skipNonExistingSrc", true);
  descriptions.addWithDefaultLabel(desc);
}

DEFINE_FWK_MODULE(HLTTrackVertexLinkTableProducer);
