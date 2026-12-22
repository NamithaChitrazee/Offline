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
    deltaZ2Threshold_(config.value().deltaZ2Threshold()),
    minNsh_         (config.value().minNsh()),
    bkgmask_        (config.value().bkgmsk()),
    sigmask_        (config.value().sigmsk()),
    testflag_       (config.value().testflag()),
    cleanClusters_  (config.value().cleanClusters()),
    cleanDistance_  (config.value().cleanDistance()),
    minNSHSingle_   (config.value().minNSHSingle()),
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

    unsigned nDroppedClusters = 0, nDroppedHits = 0, nNoiseHits = 0;

    for (size_t i = 0; i < idx.size(); ++i) {
      if (hitToCluster[i] != unprocessedID) continue;

      unsigned nNeighbors = findNeighbors(i, idx, chcol, neighbors);
      if (nNeighbors < DBSminExpand_) {
        hitToCluster[i] = noiseID;
        ++nNoiseHits;
        continue;
      }

      hitToCluster[i] = currentClusterID;
      BkgCluster thisCluster(XYZVectorF(0,0,0), 0.0f, BkgCluster::spatial);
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
      } else {
        ++nDroppedClusters;
        nDroppedHits += thisCluster.hits().size();
      }
    }

    if (diag_ > 0)
      std::cout << "[DBSPhysClusterer] event summary: kept=" << clusters.size()
                << " droppedClusters=" << nDroppedClusters
                << " droppedHits=" << nDroppedHits
                << " noiseHits=" << nNoiseHits
                << " totalInput=" << idx.size() << std::endl;

    for (auto& cluster : clusters) {
      calculateCluster(cluster, chcol);
      classifyCluster(cluster, chcol);
    }

    if (cleanClusters_) {
      cleanClusters(clusters, chcol);
    }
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
  // Classify a cluster as background using delta_z2.
  // Sets kerasQ = 1.0 for background, 0.0 otherwise.
  //
  // Background (delta-electron / Compton) clusters have small extent in z.
  // Threshold: deltaZ2 > DeltaZ2Threshold indicates background cluster
  void DBSPhysClusterer::classifyCluster(BkgCluster& cluster, const ComboHitCollection& chcol)
  {
    if (cluster.hits().size() < 2) {
      ++nSmallClusters_;
      for (const auto& chit : cluster.hits()) {
        nSmallClusterHits_ += chcol[chit].nStrawHits();
      }
      if (diag_ > 0)
        std::cout << "[DBSPhysClusterer] Small cluster (size < 2) with "
                  << cluster.hits().size() << " combo hits, "
                  << "total straw hits = ";
      unsigned hitSum = 0;
      for (const auto& chit : cluster.hits()) {
        hitSum += chcol[chit].nStrawHits();
      }
      if (diag_ > 0)
        std::cout << hitSum << std::endl;
      if (diag_ > 0) {
        for (const auto& chit : cluster.hits()) {
          const auto& hit = chcol[chit];
          std::cout << "[DBSPhysClusterer::classifyCluster] Small cluster hit: "
                    << "qual=" << hit.qual()
                    << " nStrawHits=" << hit.nStrawHits()
                    << " wVar=" << hit.wVar() << std::endl;
        }
      }
      cluster.setKerasQ(0.0);
      return;
    }

    std::vector<float> z_hits;
    z_hits.reserve(cluster.hits().size());
    for (const auto& chit : cluster.hits()) {
      const auto& hit = chcol[chit];
      z_hits.push_back(hit.pos().z());
    }

    std::sort(z_hits.begin(), z_hits.end());
    float deltaZ2 = std::abs(z_hits.back() - z_hits.front());
    bool isBkg = deltaZ2 > deltaZ2Threshold_;

    cluster.setKerasQ(isBkg ? 1.0f : 0.0f);

    if (diag_ > 0)
      std::cout << "[DBSPhysClusterer] deltaZ2=" << deltaZ2
                << " threshold=" << deltaZ2Threshold_
                << " isBkg=" << isBkg << std::endl;
  }


  //----------------------------------------------------------------------------------------------------------
  // Clean up single-hit clusters: veto those with high nStrawHits or merge with nearby multi-hit clusters.
  // For each single-hit cluster:
  // - If nStrawHits > minNSHSingle, mark it as background and keep it as a vetoed cluster
  // - Otherwise, find the closest multi-hit cluster within cleanDistance_ and merge if found
  void DBSPhysClusterer::cleanClusters(BkgClusterCollection& clusters, const ComboHitCollection& chcol)
  {
    std::vector<size_t> singleHitIndices;
    singleHitIndices.reserve(clusters.size());

    // Find all single-hit clusters
    for (size_t i = 0; i < clusters.size(); ++i) {
      if (clusters[i].hits().size() == 1) {
        singleHitIndices.push_back(i);
      }
    }

    unsigned nMerged = 0;
    unsigned nVetoed = 0;

    // Process each single-hit cluster
    for (size_t si : singleHitIndices) {
      BkgCluster& singleCluster = clusters[si];
      unsigned hitIdx = singleCluster.hits().at(0);
      const auto& hit = chcol[hitIdx];

      // Check if this single-hit cluster should be vetoed based on nStrawHits
      if (hit.nStrawHits() > minNSHSingle_) {
        // Mark as background and keep as vetoed cluster
        singleCluster.setKerasQ(1.0f);
        ++nVetoed;
        nVetoedSingleHits_ += hit.nStrawHits();
        ++nVetoedSingleHitClusters_;

        if (diag_ > 0)
          std::cout << "[DBSPhysClusterer::cleanClusters] Vetoed single-hit cluster (hit " << hitIdx
                    << ") with nStrawHits=" << hit.nStrawHits() << " > " << minNSHSingle_ << std::endl;
        continue;
      }

      // Find the closest multi-hit cluster for merging
      float minDist = cleanDistance_;
      size_t closestMultiIdx = std::numeric_limits<size_t>::max();

      for (size_t mi = 0; mi < clusters.size(); ++mi) {
        if (mi == si) continue; // Skip the single-hit cluster itself
        if (clusters[mi].hits().size() <= 1) continue; // Only consider multi-hit clusters

        const auto& multiCluster = clusters[mi];
        float dx = hit.pos().x() - multiCluster.pos().x();
        float dy = hit.pos().y() - multiCluster.pos().y();
        float dz = hit.pos().z() - multiCluster.pos().z();
        float dist = std::sqrt(dx * dx + dy * dy + dz * dz);

        if (dist < minDist) {
          minDist = dist;
          closestMultiIdx = mi;
        }
      }

      // If a close multi-hit cluster was found, merge the hit into it
      if (closestMultiIdx != std::numeric_limits<size_t>::max()) {
        clusters[closestMultiIdx].addHit(hitIdx);
        ++nMerged;

        if (diag_ > 0)
          std::cout << "[DBSPhysClusterer::cleanClusters] Merged single-hit cluster (hit " << hitIdx
                    << ") into multi-hit cluster at distance " << minDist << " mm" << std::endl;
      }
    }

    // Remove empty single-hit clusters by erasing them from the collection
    clusters.erase(
      std::remove_if(clusters.begin(), clusters.end(),
        [](const BkgCluster& cluster) { return cluster.hits().empty(); }),
      clusters.end()
    );

    // Recalculate cluster properties after merging
    for (auto& cluster : clusters) {
      calculateCluster(cluster, chcol);
    }

    if (diag_ > 0) {
      std::cout << "[DBSPhysClusterer::cleanClusters] Merged " << nMerged << " single-hit clusters, "
                << "vetoed " << nVetoed << " single-hit clusters with nStrawHits > " << minNSHSingle_ << std::endl;
    }
  }

}
