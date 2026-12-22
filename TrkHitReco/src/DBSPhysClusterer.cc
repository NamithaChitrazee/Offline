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
    minQual_        (config.value().minQual()),
    cleanClusters2_ (config.value().cleanClusters2()),
    mergeDeltaTime_ (config.value().mergeDeltaTime()),
    mergePhiAngle_  (config.value().mergePhiAngle() * M_PI / 180.0f),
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
    }

    std::sort(clusters.begin(), clusters.end(), [](const BkgCluster& a, const BkgCluster& b){
      return a.time() < b.time();
    });

    if (cleanClusters2_) {
      cleanClusters2(clusters, chcol);
    }

    for (auto& cluster : clusters) {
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
  // Sets kerasQ = 1.0 for clusters with size >= 2.
  // For clusters with size < 2, let cleanClusters() handle them.
  void DBSPhysClusterer::classifyCluster(BkgCluster& cluster, const ComboHitCollection& chcol)
  {
    if (cluster.hits().size() < 2) {
      ++nSmallClusters_;
      for (const auto& chit : cluster.hits()) {
        nSmallClusterHits_ += chcol[chit].nStrawHits();
      }
      return;
    }

    cluster.setKerasQ(1.0f);
  }


  //----------------------------------------------------------------------------------------------------------
  // Post-clustering merge: merge nearby clusters based on time and azimuthal angle proximity.
  // For each cluster, check if the next cluster (in time order) is close enough to merge.
  // Merging criteria: Δt < mergeDeltaTime_ AND Δφ < mergePhiAngle_
  void DBSPhysClusterer::cleanClusters2(BkgClusterCollection& clusters, const ComboHitCollection& chcol)
  {
    if (clusters.size() < 2) return;

    std::vector<bool> merged(clusters.size(), false);
    int nMerges = 0;

    for (size_t i = 0; i < clusters.size(); ++i) {
      if (merged[i]) continue;

      BkgCluster& cluster_i = clusters[i];
      float time_i = cluster_i.time();
      float x_i = cluster_i.pos().x();
      float y_i = cluster_i.pos().y();
      float phi_i = std::atan2(y_i, x_i);

      // Check all subsequent clusters within time window
      for (size_t j = i + 1; j < clusters.size(); ++j) {
        if (merged[j]) continue;

        BkgCluster& cluster_j = clusters[j];
        float time_j = cluster_j.time();
        float dt = time_j - time_i;

        // Break if time difference exceeds threshold (clusters are sorted by time)
        if (dt > mergeDeltaTime_) break;

        float x_j = cluster_j.pos().x();
        float y_j = cluster_j.pos().y();
        float phi_j = std::atan2(y_j, x_j);

        // Compute azimuthal angle difference (normalized to [0, pi])
        float dphi = phi_j - phi_i;
        dphi = std::abs(std::atan2(std::sin(dphi), std::cos(dphi)));

        // Merge if both time and phi criteria are met
        if (dt <= mergeDeltaTime_ && dphi <= mergePhiAngle_) {
          // Merge cluster_j into cluster_i
          for (const auto& hit_idx : cluster_j.hits()) {
            cluster_i.addHit(hit_idx);
          }
          for (const auto& hit_pos : cluster_j.hitposition()) {
            cluster_i.addHitPosition(hit_pos);
          }

          // Recalculate merged cluster properties
          calculateCluster(cluster_i, chcol);

          merged[j] = true;
          ++nMerges;

          if (diag_ > 0)
            std::cout << "[DBSPhysClusterer::cleanClusters2] Merged cluster " << j << " into cluster " << i
                      << " (dt=" << dt << " ns, dphi=" << (dphi * 180.0f / M_PI) << " deg)"
                      << " — new cluster has " << cluster_i.hits().size() << " hits" << std::endl;
        }
      }
    }

    // Remove merged clusters from the collection (in reverse order to maintain indices)
    for (int i = clusters.size() - 1; i >= 0; --i) {
      if (merged[i]) {
        clusters.erase(clusters.begin() + i);
      }
    }

    if (diag_ > 0 && nMerges > 0)
      std::cout << "[DBSPhysClusterer::cleanClusters2] Total merges: " << nMerges << std::endl;
  }


  //----------------------------------------------------------------------------------------------------------
  // Clean up single-hit clusters: veto those with high nStrawHits or low quality.
  // For each single-hit cluster:
  // - If nStrawHits > minNSHSingle OR qual < minQual, mark it as background and keep it as a vetoed cluster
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

    unsigned nVetoed = 0;

    // Process each single-hit cluster
    for (size_t si : singleHitIndices) {
      BkgCluster& singleCluster = clusters[si];
      unsigned hitIdx = singleCluster.hits().at(0);
      const auto& hit = chcol[hitIdx];

      bool vetoByNSH = hit.nStrawHits() > minNSHSingle_;
      bool vetoByQual = hit.qual() < minQual_;

      // Veto if either condition is met
      if (vetoByNSH || vetoByQual) {
        // Mark as background and keep as vetoed cluster
        singleCluster.setKerasQ(1.0f);
        ++nVetoed;
        nVetoedSingleHits_ += hit.nStrawHits();
        ++nVetoedSingleHitClusters_;

        if (diag_ > 0) {
          std::cout << "[DBSPhysClusterer::cleanClusters] Vetoed single-hit cluster (hit " << hitIdx << "):";
          if (vetoByNSH)
            std::cout << " nStrawHits=" << hit.nStrawHits() << " > " << minNSHSingle_;
          if (vetoByQual) {
            if (vetoByNSH) std::cout << " AND";
            std::cout << " qual=" << hit.qual() << " < " << minQual_;
          }
          std::cout << std::endl;
        }
      }
    }

    if (diag_ > 0) {
      std::cout << "[DBSPhysClusterer::cleanClusters] Vetoed " << nVetoed << " single-hit clusters"
                << " (nStrawHits > " << minNSHSingle_ << " OR qual < " << minQual_ << ")" << std::endl;
    }
  }

}
