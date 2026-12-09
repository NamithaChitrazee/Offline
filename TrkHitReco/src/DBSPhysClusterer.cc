#include "Offline/TrkHitReco/inc/DBSPhysClusterer.hh"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>


namespace mu2e
{
  DBSPhysClusterer::DBSPhysClusterer(const std::optional<Config> config) :
    DBSminExpand_   (config.value().DBSminN()),
    deltaTime_      (config.value().hitDeltaTime()),
    deltaZ_         (config.value().hitDeltaZ()),
    deltaXY2_       (config.value().hitDeltaXY() * config.value().hitDeltaXY()),
    minClusterHits_ (config.value().minClusterHits()),
    maxZdiff_       (config.value().maxZdiff()),
    maxPhiDiff_     (config.value().maxPhiDiff()),
    maxRMSTime_     (config.value().maxRMSTime()),
    minNsh_         (config.value().minNsh()),
    bkgmask_        (config.value().bkgmsk()),
    sigmask_        (config.value().sigmsk()),
    testflag_       (config.value().testflag()),
    diag_           (config.value().diag())
  {
  }


  void DBSPhysClusterer::init() {}


  //----------------------------------------------------------------------------------------------------------
  void DBSPhysClusterer::findClusters(BkgClusterCollection& clusters, const ComboHitCollection& chcol)
  {
    if (chcol.empty()) return;

    std::vector<unsigned> idx;
    idx.reserve(chcol.size());
    for (size_t ich = 0; ich < chcol.size(); ++ich) {
      if (testflag_ && (!chcol[ich].flag().hasAllProperties(sigmask_) || chcol[ich].flag().hasAnyProperty(bkgmask_)))
        continue;
      idx.emplace_back(ich);
    }

    std::sort(idx.begin(), idx.end(), [&chcol](auto i, auto j){
      return chcol[i].correctedTime() < chcol[j].correctedTime();
    });

    const unsigned unprocessedID(chcol.size() + 2u);
    const unsigned noiseID(chcol.size() + 1u);
    unsigned       currentClusterID(0);

    std::vector<unsigned> inspect;
    inspect.reserve(idx.size());
    std::vector<unsigned> hitToCluster(idx.size(), unprocessedID);
    std::vector<unsigned> neighbors;
    neighbors.reserve(256);
    clusters.reserve(std::max(16UL, idx.size() / 10));

    for (size_t i = 0; i < idx.size(); ++i) {
      if (hitToCluster[i] != unprocessedID) continue;

      unsigned nNeighbors = findNeighbors(i, idx, chcol, neighbors);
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

        nNeighbors = findNeighbors(j, idx, chcol, neighbors);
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


  //----------------------------------------------------------------------------------------------------------
  unsigned DBSPhysClusterer::findNeighbors(unsigned ihit, const std::vector<unsigned>& idx,
                                           const ComboHitCollection& chcol, std::vector<unsigned>& neighbors)
  {
    neighbors.clear();
    const auto& hit0 = chcol[idx[ihit]];
    float time0 = hit0.correctedTime();
    float x0    = hit0.pos().x();
    float y0    = hit0.pos().y();
    float z0    = hit0.pos().z();

    unsigned nNeighbors = 0;
    if (hit0.nStrawHits() > 0) nNeighbors = hit0.nStrawHits() - 1;

    float minTime = time0 - deltaTime_;
    auto it_start = std::partition_point(idx.begin(), idx.end(), [&chcol, minTime](unsigned i){
      return chcol[i].correctedTime() < minTime;
    });
    size_t istart = std::distance(idx.begin(), it_start);

    for (size_t j = istart; j < idx.size(); ++j) {
      if (j == ihit) continue;
      const auto& hitj = chcol[idx[j]];
      float dt = hitj.correctedTime() - time0;
      if (dt > deltaTime_) break;
      if (std::abs(hitj.pos().z() - z0) > deltaZ_) continue;
      float dx = hitj.pos().x() - x0;
      float dy = hitj.pos().y() - y0;
      if ((dx * dx + dy * dy) <= deltaXY2_) {
        neighbors.emplace_back(j);
        nNeighbors += hitj.nStrawHits();
      }
    }
    return nNeighbors;
  }


  //----------------------------------------------------------------------------------------------------------
  float DBSPhysClusterer::distance(const BkgCluster& cluster, const ComboHit& hit) const
  {
    float dx = hit.pos().x() - cluster.pos().x();
    float dy = hit.pos().y() - cluster.pos().y();
    return std::sqrt(dx * dx + dy * dy);
  }


  //----------------------------------------------------------------------------------------------------------
  void DBSPhysClusterer::calculateCluster(BkgCluster& cluster, const ComboHitCollection& chcol)
  {
    if (cluster.hits().empty()) {
      cluster.time(0.0f);
      cluster.pos(XYZVectorF(0.0f, 0.0f, 0.0f));
      return;
    }
    if (cluster.hits().size() == 1) {
      int idx = cluster.hits().at(0);
      cluster.time(chcol[idx].correctedTime());
      cluster.edep(chcol[idx].energyDep());
      cluster.pos(XYZVectorF(chcol[idx].pos().x(), chcol[idx].pos().y(), chcol[idx].pos().z()));
      cluster.addHitPosition(XYZVectorF(chcol[idx].pos().x(), chcol[idx].pos().y(), chcol[idx].pos().z()));
      return;
    }

    float sumWeight(0), cx(0), cy(0), cz(0), ctime(0), cedep(0);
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
    cz    /= sumWeight;
    ctime /= sumWeight;
    cedep /= sumWeight;
    cluster.time(ctime);
    cluster.pos(XYZVectorF(cx, cy, cz));
    cluster.edep(cedep);
  }


  //----------------------------------------------------------------------------------------------------------
  // Classify a cluster as background using physics cuts on cluster geometry
  // and timing.  Sets kerasQ = 1.0 for background, 0.0 otherwise, so the
  // existing FlagBkgHits threshold (kerasQuality > 0.5) works unchanged.
  //
  // Background (delta-electron / Compton) clusters are compact in z and phi
  // and time-coherent.  Thresholds derived from makeSTH cluster-property
  // distributions (FBH_DBSCAN slide 8).
  void DBSPhysClusterer::classifyCluster(BkgCluster& cluster, const ComboHitCollection& chcol)
  {
    if (cluster.hits().size() < 2) {
      cluster.setKerasQ(0.0);
      return;
    }

    unsigned nchits = cluster.hits().size();
    unsigned nsh    = 0;
    float zmin      =  std::numeric_limits<float>::max();
    float zmax      = -std::numeric_limits<float>::max();
    float phiclust  = cluster.pos().phi();
    float phimin    =  std::numeric_limits<float>::max();
    float phimax    = -std::numeric_limits<float>::max();
    double sqrSumDT = 0.0;

    for (const auto& chit : cluster.hits()) {
      const auto& hit = chcol[chit];
      nsh += hit.nStrawHits();

      float hz = hit.pos().Z();
      if (hz < zmin) zmin = hz;
      if (hz > zmax) zmax = hz;

      float dphi = hit.phi() - phiclust;
      if (dphi >  M_PI) dphi -= 2 * M_PI;
      if (dphi < -M_PI) dphi += 2 * M_PI;
      if (dphi < phimin) phimin = dphi;
      if (dphi > phimax) phimax = dphi;

      float dt = hit.correctedTime() - cluster.time();
      sqrSumDT += dt * dt;
    }

    float zdiff    = zmax - zmin;
    float phidiff  = phimax - phimin;
    float rmsctime = std::sqrt(sqrSumDT / nchits);

    bool isBkg = (nsh >= minNsh_)
              && (zdiff    < maxZdiff_)
              && (phidiff  < maxPhiDiff_)
              && (rmsctime < maxRMSTime_);

    cluster.setKerasQ(isBkg ? 1.0f : 0.0f);

    if (diag_ > 0)
      std::cout << "[DBSPhysClusterer] nsh=" << nsh
                << " zdiff=" << zdiff << " phidiff=" << phidiff
                << " rmsctime=" << rmsctime
                << " isBkg=" << isBkg << std::endl;
  }

}
