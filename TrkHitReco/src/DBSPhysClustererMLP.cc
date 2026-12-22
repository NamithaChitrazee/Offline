#include "Offline/TrkHitReco/inc/DBSPhysClustererMLP.hh"
#include "Offline/ConfigTools/inc/ConfigFileLookupPolicy.hh"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <vector>


namespace mu2e
{
  DBSPhysClustererMLP::DBSPhysClustererMLP(const std::optional<Config> config) :
    DBSminExpand_      (config.value().DBSminN()),
    deltaTime_         (config.value().hitDeltaTime()),
    deltaZ_            (config.value().hitDeltaZ()),
    deltaXY2_          (config.value().hitDeltaXY() * config.value().hitDeltaXY()),
    minClusterHits_    (config.value().minClusterHits()),
    cleanupDeltaTime_  (config.value().cleanupDeltaTime()),
    cleanupDeltaPhi_   (config.value().cleanupDeltaPhi() * M_PI / 180.0f),
    kerasW_            (config.value().kerasWeights()),
    kerasNorm_         (config.value().kerasNorm()),
    useMLQuality_      (config.value().useMLQuality()),
    kerasQuality_      (config.value().kerasQuality()),
    bkgmask_           (config.value().bkgmsk()),
    sigmask_           (config.value().sigmsk()),
    testflag_          (config.value().testflag()),
    diag_              (config.value().diag())
  {
  }


  void DBSPhysClustererMLP::init() {
    if (!useMLQuality_) return;

    ConfigFileLookupPolicy configFile;

    // Load SOFIE keras model
    auto kerasWgtsFile = configFile(kerasW_);
    sofiePtr_ = std::make_shared<TMVA_SOFIE_TrainBkgDiagMLP::Session>(kerasWgtsFile);

    // Load z-score normalization constants
    // Expected format (one line per feature): <name> <mean> <std>
    // Order must match kerasvars: qual, uVar, vVar, wireRes, hcostRes, nStrawHits
    static const std::array<std::string, 6> kFeatureNames = {
      "qual", "uVar", "vVar", "wireRes", "hcostRes", "nStrawHits"
    };
    std::map<std::string, size_t> nameToIdx;
    for (size_t i = 0; i < kFeatureNames.size(); ++i) nameToIdx[kFeatureNames[i]] = i;

    auto normFile = configFile(kerasNorm_);
    std::ifstream fin(normFile);
    if (!fin.is_open())
      throw std::runtime_error("DBSPhysClustererMLP: cannot open normalization file: " + normFile);

    std::string name;
    float mean, std_val;
    while (fin >> name >> mean >> std_val) {
      auto it = nameToIdx.find(name);
      if (it != nameToIdx.end()) {
        normMean_[it->second] = mean;
        normStd_[it->second] = (std_val > 0.f ? std_val : 1.f);
      }
    }

    if (diag_ > 0) {
      std::cout << "[DBSPhysClustererMLP::init] Loaded SOFIE model from " << kerasWgtsFile << std::endl;
      std::cout << "[DBSPhysClustererMLP::init] Loaded normalization from " << normFile << std::endl;
    }
  }


  //----------------------------------------------------------------------------------------------------------
  void DBSPhysClustererMLP::findClusters(BkgClusterCollection& clusters, const ComboHitCollection& chcol)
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
      std::cout << "[DBSPhysClustererMLP] event summary: kept=" << clusters.size()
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

    cleanupSingleHits(clusters, chcol);

    for (auto& cluster : clusters) {
      calculateCluster(cluster, chcol);
      classifyCluster(cluster, chcol);
    }
  }


  //----------------------------------------------------------------------------------------------------------
  unsigned DBSPhysClustererMLP::findNeighbors(unsigned ihit, const std::vector<unsigned>& idx,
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
  float DBSPhysClustererMLP::distance(const BkgCluster& cluster, const ComboHit& hit) const
  {
    float dx = hit.pos().x() - cluster.pos().x();
    float dy = hit.pos().y() - cluster.pos().y();
    return std::sqrt(dx * dx + dy * dy);
  }


  //----------------------------------------------------------------------------------------------------------
  void DBSPhysClustererMLP::calculateCluster(BkgCluster& cluster, const ComboHitCollection& chcol)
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
  void DBSPhysClustererMLP::cleanupSingleHits(BkgClusterCollection& clusters, const ComboHitCollection& chcol)
  {
    std::vector<size_t> singleIdxInCollection;
    std::vector<BkgCluster*> multiHitClusters;

    for (size_t i = 0; i < clusters.size(); ++i) {
      if (clusters[i].hits().size() == 1) {
        singleIdxInCollection.push_back(i);
      } else {
        multiHitClusters.push_back(&clusters[i]);
      }
    }

    std::vector<size_t> mergedIndices;

    for (size_t idx : singleIdxInCollection) {
      BkgCluster& singleCluster = clusters[idx];
      int singleHitIdx = singleCluster.hits()[0];
      const ComboHit& singleHit = chcol[singleHitIdx];
      float singleTime = singleHit.correctedTime();
      float singlePhi = std::atan2(singleHit.pos().y(), singleHit.pos().x());

      bool matched = false;
      for (auto& multiCluster : multiHitClusters) {
        for (int hitIdx : multiCluster->hits()) {
          const ComboHit& hit = chcol[hitIdx];
          float dt = std::abs(hit.correctedTime() - singleTime);
          if (dt > cleanupDeltaTime_) continue;

          float hitPhi = std::atan2(hit.pos().y(), hit.pos().x());
          float dphi = hitPhi - singlePhi;
          dphi = std::abs(std::atan2(std::sin(dphi), std::cos(dphi)));
          if (dphi > cleanupDeltaPhi_) continue;

          multiCluster->addHit(singleHitIdx);
          singleCluster.hits().clear();
          mergedIndices.push_back(idx);
          matched = true;
          break;
        }
        if (matched) break;
      }
    }

    std::sort(mergedIndices.rbegin(), mergedIndices.rend());
    for (size_t idx : mergedIndices) {
      clusters.erase(clusters.begin() + idx);
    }

    if (diag_ > 1 && !mergedIndices.empty()) {
      std::cout << "[DBSPhysClustererMLP::cleanupSingleHits] merged " << mergedIndices.size()
                << " single-hit clusters into multi-hit clusters" << std::endl;
    }
  }


  //----------------------------------------------------------------------------------------------------------
  void DBSPhysClustererMLP::classifyCluster(BkgCluster& cluster, const ComboHitCollection& chcol)
  {
    // Multi-hit clusters: keras quality = 1.0 (background)
    if (cluster.hits().size() > 2) {
      cluster.setKerasQ(1.0f);
      return;
    }

    // Single-hit clusters: use ML if enabled, otherwise default to 0.0 (signal)
    if (cluster.hits().size() == 1 && useMLQuality_ && sofiePtr_) {
      classifyMLSingleHits(cluster, chcol);
    } else {
      cluster.setKerasQ(0.0f);
    }
  }


  //----------------------------------------------------------------------------------------------------------
  void DBSPhysClustererMLP::classifyMLSingleHits(BkgCluster& cluster, const ComboHitCollection& chcol)
  {
    if (cluster.hits().empty()) {
      cluster.setKerasQ(0.0f);
      return;
    }

    int hitIdx = cluster.hits()[0];
    const ComboHit& hit = chcol[hitIdx];

    // Extract features: qual, uVar, vVar, wireRes, hcostRes, nStrawHits
    std::array<float, 6> kerasvars;
    kerasvars[0] = hit.qual();
    kerasvars[1] = hit.uVar();
    kerasvars[2] = hit.vVar();
    kerasvars[3] = hit.wireRes();
    kerasvars[4] = hit.hcostRes();
    kerasvars[5] = static_cast<float>(hit.nStrawHits());

    // Apply z-score normalization
    std::array<float, 6> normalized;
    for (size_t i = 0; i < 6; ++i) {
      normalized[i] = (kerasvars[i] - normMean_[i]) / normStd_[i];
    }

    // Run inference
    std::vector<float> kerasout = sofiePtr_->infer(normalized.data());
    cluster.setKerasQ(kerasout[0]);

    if (diag_ > 1) {
      std::cout << "[DBSPhysClustererMLP::classifyMLSingleHits]"
                << " qual=" << kerasvars[0]
                << " uVar=" << kerasvars[1]
                << " vVar=" << kerasvars[2]
                << " wireRes=" << kerasvars[3]
                << " hcostRes=" << kerasvars[4]
                << " nStrawHits=" << kerasvars[5]
                << " kerasQ=" << kerasout[0] << std::endl;
    }
  }



}
