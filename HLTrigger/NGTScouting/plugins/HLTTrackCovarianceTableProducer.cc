// HLTTrackCovarianceTableProducer
//
// Writes the covariance matrix of a selection of tracks. Two modes:
//  - selectAll = false (general tracks): the tracks attached to the first N primary vertices
//    (N = maxVertices, rows 0..N-1 of hltPrimaryVertex), plus, if pfCandidates is set, the tracks of
//    the PF muon candidates. One row per selected track; trackIndex is the row of the track table.
//  - selectAll = true (e.g. the muon tracks): every track, in the order of the collection, so that
//    row i of this table belongs to row i of the track table; no trackIndex column.
//
// The 5x5 covariance of the track parameters (q/p, lambda, phi, dxy, dsz) is stored as
//     C = S * L * L^T * S
// S = diag(s0..s4) holds the five uncertainties, L is the Cholesky factor of the correlation matrix:
//   s0..s4      float, sigmaPrecision mantissa bits
//   d1..d4      the diagonal of L (L00 = 1 is implied), float, diagPrecision bits, never below diagFloor
//   l10 .. l43  the 10 off-diagonal elements of L, int16 fixed point: value = l / 32767
// Whatever the rounding, L * L^T is positive definite, which rounded plain elements are not.
// (Layout "s12d12o16f10" of the NGT scouting EDM-format study.)

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "DataFormats/ParticleFlowCandidate/interface/PFCandidate.h"
#include "DataFormats/ParticleFlowCandidate/interface/PFCandidateFwd.h"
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

class HLTTrackCovarianceTableProducer : public edm::global::EDProducer<> {
public:
  explicit HLTTrackCovarianceTableProducer(const edm::ParameterSet&);
  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions);

private:
  static constexpr int kN = 5;
  static constexpr int kNOffDiag = kN * (kN - 1) / 2;
  static constexpr float kOffDiagScale = 32767.f;

  struct Packed {
    std::array<float, kN> s;
    std::array<float, kN - 1> d;
    std::array<int16_t, kNOffDiag> l;
  };

  void produce(edm::StreamID, edm::Event&, const edm::EventSetup&) const override;
  Packed pack(const reco::Track&) const;

  const edm::EDGetTokenT<reco::TrackCollection> tracksToken_;
  const edm::EDGetTokenT<reco::VertexCollection> verticesToken_;
  const edm::EDGetTokenT<reco::PFCandidateCollection> candsToken_;
  const bool useCands_;
  const bool selectAll_;
  const std::string tableName_;
  const unsigned int maxVertices_;
  const double minTrackWeight_;
  const int sigmaPrecision_;
  const int diagPrecision_;
  const double diagFloor_;
  const bool skipNonExistingSrc_;
};

HLTTrackCovarianceTableProducer::HLTTrackCovarianceTableProducer(const edm::ParameterSet& params)
    : tracksToken_(consumes(params.getParameter<edm::InputTag>("tracks"))),
      verticesToken_(params.getParameter<bool>("selectAll")
                         ? edm::EDGetTokenT<reco::VertexCollection>()
                         : consumes<reco::VertexCollection>(params.getParameter<edm::InputTag>("vertices"))),
      candsToken_(params.getParameter<bool>("selectAll") ||
                          params.getParameter<edm::InputTag>("pfCandidates").label().empty()
                      ? edm::EDGetTokenT<reco::PFCandidateCollection>()
                      : consumes<reco::PFCandidateCollection>(params.getParameter<edm::InputTag>("pfCandidates"))),
      useCands_(!params.getParameter<edm::InputTag>("pfCandidates").label().empty()),
      selectAll_(params.getParameter<bool>("selectAll")),
      tableName_(params.getParameter<std::string>("tableName")),
      maxVertices_(params.getParameter<unsigned int>("maxVertices")),
      minTrackWeight_(params.getParameter<double>("minTrackWeight")),
      sigmaPrecision_(params.getParameter<int>("sigmaPrecision")),
      diagPrecision_(params.getParameter<int>("diagPrecision")),
      diagFloor_(params.getParameter<double>("diagFloor")),
      skipNonExistingSrc_(params.getParameter<bool>("skipNonExistingSrc")) {
  produces<nanoaod::FlatTable>(tableName_);
}

HLTTrackCovarianceTableProducer::Packed HLTTrackCovarianceTableProducer::pack(const reco::Track& track) const {
  Packed out;

  // uncertainties and correlation matrix
  std::array<double, kN> s;
  for (int i = 0; i < kN; ++i) {
    const double var = track.covariance(i, i);
    s[i] = var > 0. ? std::sqrt(var) : 0.;
    out.s[i] = static_cast<float>(s[i]);
  }
  double r[kN][kN];
  for (int i = 0; i < kN; ++i)
    for (int j = 0; j < kN; ++j)
      r[i][j] = (i == j) ? 1. : ((s[i] > 0. && s[j] > 0.) ? track.covariance(i, j) / (s[i] * s[j]) : 0.);

  // Cholesky factor of the correlation matrix, the diagonal never below diagFloor
  double L[kN][kN] = {};
  for (int i = 0; i < kN; ++i) {
    for (int j = 0; j < i; ++j) {
      double sum = r[i][j];
      for (int k = 0; k < j; ++k)
        sum -= L[i][k] * L[j][k];
      L[i][j] = std::clamp(sum / L[j][j], -1., 1.);
    }
    double diag2 = r[i][i];
    for (int k = 0; k < i; ++k)
      diag2 -= L[i][k] * L[i][k];
    L[i][i] = std::max(diag2 > 0. ? std::sqrt(diag2) : 0., diagFloor_);
  }

  for (int i = 1; i < kN; ++i)
    out.d[i - 1] = static_cast<float>(L[i][i]);
  int n = 0;
  for (int i = 1; i < kN; ++i)
    for (int j = 0; j < i; ++j)
      out.l[n++] = static_cast<int16_t>(std::lround(std::clamp(L[i][j], -1., 1.) * kOffDiagScale));
  return out;
}

void HLTTrackCovarianceTableProducer::produce(edm::StreamID, edm::Event& iEvent, const edm::EventSetup&) const {
  const auto tracksHandle = iEvent.getHandle(tracksToken_);
  if (!skipNonExistingSrc_)
    (void)*tracksHandle;

  std::vector<int16_t> trackIndex;
  if (tracksHandle.isValid() && selectAll_) {
    trackIndex.resize(tracksHandle->size());
    for (size_t i = 0; i < trackIndex.size(); ++i)
      trackIndex[i] = static_cast<int16_t>(i);
  } else if (tracksHandle.isValid()) {
    const auto& tracks = *tracksHandle;
    const edm::ProductID tracksId = tracksHandle.id();
    std::vector<bool> taken(tracks.size(), false);
    auto take = [&](size_t key) {
      if (key < tracks.size() && !taken[key]) {
        taken[key] = true;
        trackIndex.push_back(static_cast<int16_t>(key));
      }
    };

    // tracks of the first maxVertices vertices
    const auto verticesHandle = iEvent.getHandle(verticesToken_);
    if (!skipNonExistingSrc_)
      (void)*verticesHandle;
    if (verticesHandle.isValid()) {
      const auto& vertices = *verticesHandle;
      size_t nForeign = 0;
      const size_t nVtx = std::min<size_t>(maxVertices_, vertices.size());
      for (size_t iv = 0; iv < nVtx; ++iv) {
        const reco::Vertex& vtx = vertices[iv];
        for (auto it = vtx.tracks_begin(); it != vtx.tracks_end(); ++it) {
          if (it->id() != tracksId) {
            ++nForeign;
            continue;
          }
          if (vtx.trackWeight(*it) >= minTrackWeight_)
            take(it->key());
        }
      }
      if (nForeign > 0)
        edm::LogWarning("HLTTrackCovarianceTableProducer")
            << nForeign << " vertex tracks do not point to the input track collection and are skipped";
    }

    // tracks of the PF muon candidates
    if (useCands_) {
      const auto candsHandle = iEvent.getHandle(candsToken_);
      if (!skipNonExistingSrc_)
        (void)*candsHandle;
      if (candsHandle.isValid()) {
        for (const auto& cand : *candsHandle) {
          if (std::abs(cand.pdgId()) != 13)
            continue;
          const reco::TrackRef& trk = cand.trackRef();
          if (trk.isNonnull() && trk.id() == tracksId)
            take(trk.key());
        }
      }
    }
  } else if (skipNonExistingSrc_) {
    edm::LogWarning("HLTTrackCovarianceTableProducer") << "track collection not found";
  }

  const size_t nRows = trackIndex.size();
  std::array<std::vector<float>, kN> s;
  std::array<std::vector<float>, kN - 1> d;
  std::array<std::vector<int16_t>, kNOffDiag> l;
  for (auto& v : s)
    v.resize(nRows);
  for (auto& v : d)
    v.resize(nRows);
  for (auto& v : l)
    v.resize(nRows);
  for (size_t row = 0; row < nRows; ++row) {
    const Packed p = pack((*tracksHandle)[trackIndex[row]]);
    for (int i = 0; i < kN; ++i)
      s[i][row] = p.s[i];
    for (int i = 0; i < kN - 1; ++i)
      d[i][row] = p.d[i];
    for (int i = 0; i < kNOffDiag; ++i)
      l[i][row] = p.l[i];
  }

  auto table = std::make_unique<nanoaod::FlatTable>(nRows, tableName_, false, false);
  const std::string what = selectAll_ ? std::string("Covariance of every track, row i <-> row i of the track table")
                                      : "Covariance of the tracks of the first " + std::to_string(maxVertices_) +
                                            " primary vertices" + (useCands_ ? " and of the PF muon candidates" : "");
  table->setDoc(what +
                ", parameters (q/p, lambda, phi, dxy, dsz): C = S L L^T S, S = diag(s0..s4), "
                "L lower triangular with L00 = 1, Lii = d_i, Lij = l_ij / 32767");
  if (!selectAll_)
    table->addColumn<int16_t>("trackIndex", trackIndex, "index of the track in the track table");
  static const char* const sNames[kN] = {"s0", "s1", "s2", "s3", "s4"};
  static const char* const sDocs[kN] = {"uncertainty of q/p", "uncertainty of lambda", "uncertainty of phi",
                                        "uncertainty of dxy", "uncertainty of dsz"};
  for (int i = 0; i < kN; ++i)
    table->addColumn<float>(sNames[i], s[i], sDocs[i], sigmaPrecision_);
  for (int i = 1; i < kN; ++i)
    table->addColumn<float>("d" + std::to_string(i),
                            d[i - 1],
                            "diagonal element L" + std::to_string(i) + std::to_string(i) +
                                " of the Cholesky factor of the correlation matrix",
                            diagPrecision_);
  int n = 0;
  for (int i = 1; i < kN; ++i)
    for (int j = 0; j < i; ++j, ++n) {
      const std::string ij = std::to_string(i) + std::to_string(j);
      table->addColumn<int16_t>(
          "l" + ij, l[n], "element L" + ij + " of the Cholesky factor of the correlation matrix, times 32767");
    }

  iEvent.put(std::move(table), tableName_);
}

void HLTTrackCovarianceTableProducer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("tracks", edm::InputTag("hltGeneralTracks"));
  desc.add<edm::InputTag>("vertices", edm::InputTag("hltOfflinePrimaryVertices"));
  desc.add<edm::InputTag>("pfCandidates", edm::InputTag(""))
      ->setComment("if set, also store the tracks of the PF muon candidates (|pdgId| == 13)");
  desc.add<bool>("selectAll", false)
      ->setComment("store every track in collection order (no trackIndex); vertices and pfCandidates are ignored");
  desc.add<std::string>("tableName", "hltGeneralTrackCov");
  desc.add<unsigned int>("maxVertices", 5)->setComment("store the tracks of the first maxVertices vertices");
  desc.add<double>("minTrackWeight", 0.)->setComment("minimum weight of the track in the vertex fit");
  desc.add<int>("sigmaPrecision", 12)->setComment("mantissa bits of the uncertainties s0..s4");
  desc.add<int>("diagPrecision", 12)->setComment("mantissa bits of the diagonal d1..d4 of the Cholesky factor");
  desc.add<double>("diagFloor", 1e-3)->setComment("minimum value of the diagonal of the Cholesky factor");
  desc.add<bool>("skipNonExistingSrc", true);
  descriptions.addWithDefaultLabel(desc);
}

DEFINE_FWK_MODULE(HLTTrackCovarianceTableProducer);
