#include "Offline/TrkHitReco/inc/DBSStereoClusterer.hh"
#include "Offline/ConfigTools/inc/ConfigFileLookupPolicy.hh"
#include "Offline/TrkHitReco/inc/TrainBkgDiag.hxx"

#include <algorithm>
#include <fstream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
#include <limits>


namespace mu2e
{
  DBSStereoClusterer::DBSStereoClusterer(const std::optional<Config> config) :
    DBSminExpand_     (config.value().DBSminN()),
    deltaTime_        (config.value().hitDeltaTime()),
    deltaZ_           (config.value().hitDeltaZ()),
    deltaXY2_         (config.value().hitDeltaXY()*config.value().hitDeltaXY()),
    minClusterHits_   (config.value().minClusterHits()),
    bkgmask_          (config.value().bkgmsk()),
    sigmask_          (config.value().sigmsk()),
    testflag_         (config.value().testflag()),
    kerasW_           (config.value().kerasWeights()),
    kerasNorm_        (config.value().kerasNorm()),
    diag_             (config.value().diag())
  {
  }


  //---------------------------------------------------------------------------------------
  void DBSStereoClusterer::init() {
    ConfigFileLookupPolicy configFile;

    auto kerasWgtsFile = configFile(kerasW_);
    sofiePtr_          = std::make_shared<TMVA_SOFIE_TrainBkgDiag::Session>(kerasWgtsFile);

    static const std::array<std::string,7> kFeatureNames = {
      "crho","zdiff","phidiff","nsh","rmscrho","rmsctime","rmscphi"
    };
    std::map<std::string,size_t> nameToIdx;
    for (size_t i = 0; i < kFeatureNames.size(); ++i) nameToIdx[kFeatureNames[i]] = i;

    auto normFile = configFile(kerasNorm_);
    std::ifstream fin(normFile);
    if (!fin.is_open())
      throw std::runtime_error("DBSStereoClusterer: cannot open normalization file: " + normFile);

    std::string name; float mean, std;
    while (fin >> name >> mean >> std) {
      auto it = nameToIdx.find(name);
      if (it != nameToIdx.end()) {
        normMean_[it->second] = mean;
        normStd_ [it->second] = (std > 0.f ? std : 1.f);
      }
    }
  }


  //----------------------------------------------------------------------------------------------------------
  void DBSStereoClusterer::findClusters(BkgClusterCollection& clusters, const ComboHitCollection& chcol)
  {
     if (chcol.empty()) return;

     std::vector<unsigned> idx;
     idx.reserve(chcol.size());
     for (size_t ich = 0; ich < chcol.size(); ++ich) {
       if (testflag_ && (!chcol[ich].flag().hasAllProperties(sigmask_) || chcol[ich].flag().hasAnyProperty(bkgmask_))) continue;
       idx.emplace_back(ich);
     }

     // Sort hits downstream-to-upstream (station descending), then by time ascending
     // within each station.  This mirrors DeltaFinder's seed-linking direction
     // (for (int is=kNStations-1; is>=0; is--)) so that DBSCAN cluster seeds
     // naturally form at the downstream end and expand upstream.
     std::sort(idx.begin(), idx.end(), [&chcol](unsigned i, unsigned j) {
       int si = chcol[i].strawId().station();
       int sj = chcol[j].strawId().station();
       if (si != sj) return si > sj;                        // downstream first
       return chcol[i].correctedTime() < chcol[j].correctedTime();
     });

     // Build per-station block boundaries in idx.
     // Because idx is sorted (station desc, time asc), hits of the same station
     // form a contiguous, time-sorted block — enabling O(log(N/S)) binary search
     // within each station in findNeighbors rather than an O(N) linear scan.
     StationBounds stBounds;
     stBounds.fill({0, 0});
     if (!idx.empty()) {
       size_t blockStart = 0;
       int    curStation = static_cast<int>(chcol[idx[0]].strawId().station());
       for (size_t j = 1; j <= idx.size(); ++j) {
         int s = (j < idx.size()) ? static_cast<int>(chcol[idx[j]].strawId().station()) : -1;
         if (s != curStation) {
           if (curStation >= 0 && curStation < kMaxStations)
             stBounds[curStation] = {blockStart, j};
           blockStart  = j;
           curStation  = s;
         }
       }
     }

     const unsigned        noiseID(chcol.size()+1u);
     const unsigned        unprocessedID(chcol.size()+2u);
     unsigned              currentClusterID(0);
     std::vector<unsigned> inspect;
     inspect.reserve(idx.size());
     std::vector<unsigned> hitToCluster(idx.size(), unprocessedID);
     std::vector<unsigned> neighbors;
     neighbors.reserve(256);
     clusters.reserve(std::max(16UL, idx.size()/10));
     unsigned nNeighbors = 0;

     for (size_t i = 0; i < idx.size(); ++i) {
       if (hitToCluster[i] != unprocessedID) continue;

       nNeighbors = findNeighbors(i, idx, chcol, stBounds, neighbors);
       if (nNeighbors < DBSminExpand_) {
         hitToCluster[i] = noiseID;
         continue;
       }

       hitToCluster[i] = currentClusterID;
       BkgCluster thisCluster;
       thisCluster.addHit(idx[i]);
       inspect.clear();
       for (const auto& j : neighbors) inspect.push_back(j);

       while (!inspect.empty()) {
         auto j = inspect.back();
         inspect.pop_back();

         if (hitToCluster[j] == noiseID) {
           hitToCluster[j] = currentClusterID;
           thisCluster.addHit(idx[j]);
         }
         if (hitToCluster[j] != unprocessedID) continue;

         hitToCluster[j] = currentClusterID;
         thisCluster.addHit(idx[j]);

         nNeighbors = findNeighbors(j, idx, chcol, stBounds, neighbors);
         if (nNeighbors >= DBSminExpand_) {
           for (const auto& k : neighbors) {
             if (hitToCluster[k] == unprocessedID || hitToCluster[k] == noiseID)
               inspect.push_back(k);
           }
         }
       }
       if (thisCluster.hits().size() >= minClusterHits_) {
         clusters.push_back(std::move(thisCluster));
         ++currentClusterID;
       }
     }

     for (auto& cluster : clusters) calculateCluster(cluster, chcol);
  }


  //---------------------------------------------------------------------------------------
  // Neighbor search using per-station binary search on corrected time.
  // Complexity: O(S * log(N/S) + k) where S = number of stations, k = neighbors found.
  // For Mu2e with S=18 (36 planes / 2) this is effectively O(log N + k), matching the original
  // DBSClusterer while preserving the downstream-to-upstream hit ordering.
  unsigned DBSStereoClusterer::findNeighbors(unsigned ihit, const std::vector<unsigned>& idx,
                                              const ComboHitCollection& chcol,
                                              const StationBounds& stBounds,
                                              std::vector<unsigned>& neighbors)
  {
    neighbors.clear();
    const auto& hit0 = chcol[idx[ihit]];
    float time0  = hit0.correctedTime();
    float x0     = hit0.pos().x();
    float y0     = hit0.pos().y();
    float z0     = hit0.pos().z();
    float minTime = time0 - deltaTime_;
    float maxTime = time0 + deltaTime_;
    unsigned nNeighbors = 0;
    if (hit0.nStrawHits() > 0) nNeighbors = hit0.nStrawHits() - 1;

    // Loop over all stations; hits within a station form a contiguous time-sorted
    // block in idx so std::partition_point gives the entry point in O(log(N/S)).
    for (int s = 0; s < kMaxStations; ++s) {
      auto [sbegin, send] = stBounds[s];
      if (sbegin >= send) continue;

      // Binary search for the first hit in this station with time >= minTime
      auto it_lo = std::partition_point(idx.begin() + sbegin, idx.begin() + send,
                                        [&chcol, minTime](unsigned i) {
                                          return chcol[i].correctedTime() < minTime;
                                        });

      for (auto it = it_lo; it != idx.begin() + send; ++it) {
        const auto& hitj = chcol[*it];
        if (hitj.correctedTime() > maxTime) break;
        size_t j = static_cast<size_t>(it - idx.begin());
        if (j == ihit) continue;
        if (std::abs(hitj.pos().z() - z0) > deltaZ_) continue;
        float dx = hitj.pos().x() - x0;
        float dy = hitj.pos().y() - y0;
        if (dx*dx + dy*dy <= deltaXY2_) {
          neighbors.emplace_back(j);
          nNeighbors += hitj.nStrawHits();
        }
      }
    }
    return nNeighbors;
  }


  //---------------------------------------------------------------------------------------
  float DBSStereoClusterer::distance(const BkgCluster& cluster, const ComboHit& hit) const
  {
    float psep_x = hit.pos().x() - cluster.pos().x();
    float psep_y = hit.pos().y() - cluster.pos().y();
    return sqrt(psep_x*psep_x + psep_y*psep_y);
  }


  //---------------------------------------------------------------------------------------
  void DBSStereoClusterer::calculateCluster(BkgCluster& cluster, const ComboHitCollection& chcol)
  {
    if (cluster.hits().empty()) { cluster.time(0.0f); cluster.pos(XYZVectorF(0.0f,0.0f,0.0f)); return; }
    if (cluster.hits().size() == 1) {
      int idx = cluster.hits().at(0);
      cluster.time(chcol[idx].correctedTime());
      cluster.edep(chcol[idx].energyDep());
      cluster.pos(XYZVectorF(chcol[idx].pos().x(), chcol[idx].pos().y(), chcol[idx].pos().z()));
      XYZVectorF hitpos(chcol[idx].pos().x(), chcol[idx].pos().y(), chcol[idx].pos().z());
      cluster.addHitPosition(hitpos);
      return;
    }
    float sumWeight(0), cx(0), cy(0), ctime(0), cz(0), cedep(0);
    for (auto& hitIdx : cluster.hits()) {
      float weight      = chcol[hitIdx].nStrawHits();
      XYZVectorF hitpos = chcol[hitIdx].pos();
      cluster.addHitPosition(hitpos);
      ctime     += chcol[hitIdx].correctedTime() * weight;
      cx        += hitpos.x() * weight;
      cy        += hitpos.y() * weight;
      cz        += hitpos.z() * weight;
      cedep     += chcol[hitIdx].energyDep() * weight;
      sumWeight += weight;
    }
    cx    /= sumWeight;
    cy    /= sumWeight;
    ctime /= sumWeight;
    cz    /= sumWeight;
    cedep /= sumWeight;
    cluster.time(ctime);
    cluster.pos(XYZVectorF(cx, cy, cz));
    cluster.edep(cedep);
  }


  //---------------------------------------------------------------------------------------
  void DBSStereoClusterer::classifyCluster(BkgCluster& cluster, const ComboHitCollection& chcol)
  {
    if (cluster.hits().size() < 2) {
      cluster.setKerasQ(0.0);
      return;
    }
    double sqrSumDeltaTime(0.), sqrSumDeltaX(0.), sqrSumDeltaY(0.), sqrSumDeltaPhi(0.);
    unsigned nhits(0);
    float zmin = std::numeric_limits<float>::max();
    float zmax = -std::numeric_limits<float>::max();
    float phimin = std::numeric_limits<float>::max();
    float phimax = -std::numeric_limits<float>::max();
    float phiclust = cluster.pos().phi();
    if (phiclust >  M_PI) phiclust -= 2*M_PI;
    if (phiclust < -M_PI) phiclust += 2*M_PI;
    unsigned nchits = cluster.hits().size();
    for (const auto& chit : cluster.hits()) {
      const auto& hit = chcol[chit];
      nhits += hit.nStrawHits();
      float hZ = hit.pos().Z();
      if (hZ < zmin) zmin = hZ;
      if (hZ > zmax) zmax = hZ;
      float dx = hit.pos().x() - cluster.pos().x();
      float dy = hit.pos().y() - cluster.pos().y();
      float dt = hit.correctedTime() - cluster.time();
      sqrSumDeltaX    += dx*dx;
      sqrSumDeltaY    += dy*dy;
      sqrSumDeltaTime += dt*dt;
      float phihit = hit.phi();
      float dphi_rel = phihit - phiclust;
      if (dphi_rel >  M_PI) dphi_rel -= 2*M_PI;
      if (dphi_rel < -M_PI) dphi_rel += 2*M_PI;
      if (dphi_rel < phimin) phimin = dphi_rel;
      if (dphi_rel > phimax) phimax = dphi_rel;
      sqrSumDeltaPhi  += dphi_rel*dphi_rel;
    }

    std::array<float,7> kerasvars;
    kerasvars[0] = cluster.pos().Rho();
    kerasvars[1] = zmax - zmin;
    kerasvars[2] = phimax - phimin;
    kerasvars[3] = nhits;
    kerasvars[4] = std::sqrt((sqrSumDeltaX + sqrSumDeltaY) / nchits);
    kerasvars[5] = std::sqrt(sqrSumDeltaTime / nchits);
    kerasvars[6] = std::sqrt(sqrSumDeltaPhi / nchits);

    std::array<float,7> rawvars = kerasvars;
    for (size_t i = 0; i < kerasvars.size(); ++i)
      kerasvars[i] = (kerasvars[i] - normMean_[i]) / normStd_[i];

    std::vector<float> kerasout = sofiePtr_->infer(kerasvars.data());
    cluster.setKerasQ(kerasout[0]);
    if (diag_ > 0)
      std::cout << "[DBSStereoClusterer] kerasvars crho=" << rawvars[0]
                << " zdiff=" << rawvars[1] << " phidiff=" << rawvars[2]
                << " nsh=" << rawvars[3] << " rmscrho=" << rawvars[4]
                << " rmsctime=" << rawvars[5] << " rmscphi=" << rawvars[6]
                << " kerasQ=" << kerasout[0] << std::endl;
  }

}
