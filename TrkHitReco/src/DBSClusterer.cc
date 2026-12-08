#include "Offline/TrkHitReco/inc/DBSClusterer.hh"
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
  DBSClusterer::DBSClusterer(const std::optional<Config> config) :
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
    absorbDeltaTime_  (config.value().absorbDeltaTime()),
    absorbDeltaZ_     (config.value().absorbDeltaZ()),
    absorbDeltaXY2_   (config.value().absorbDeltaXY()*config.value().absorbDeltaXY()),
    diag_             (config.value().diag())
  {
  }


  //---------------------------------------------------------------------------------------
  void DBSClusterer::init() {
    ConfigFileLookupPolicy configFile;

    // Load SOFIE keras model
    auto kerasWgtsFile = configFile(kerasW_);
    sofiePtr_          = std::make_shared<TMVA_SOFIE_TrainBkgDiag::Session>(kerasWgtsFile);

    // Load z-score normalization constants
    // Expected format (one line per feature): <name> <mean> <std>
    // Order must match kerasvars: crho, zdiff, phidiff, nsh, rmscrho, rmsctime, rmscphi
    static const std::array<std::string,7> kFeatureNames = {
      "crho","zdiff","phidiff","nsh","rmscrho","rmsctime","rmscphi"
    };
    std::map<std::string,size_t> nameToIdx;
    for (size_t i = 0; i < kFeatureNames.size(); ++i) nameToIdx[kFeatureNames[i]] = i;

    auto normFile = configFile(kerasNorm_);
    std::ifstream fin(normFile);
    if (!fin.is_open())
      throw std::runtime_error("DBSClusterer: cannot open normalization file: " + normFile);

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
  void DBSClusterer::findClusters(BkgClusterCollection& clusters, const ComboHitCollection& chcol)
  {
     if (chcol.empty()) return;

     std::vector<unsigned> idx; // list of combo hit IDs
     idx.reserve(chcol.size());
     for (size_t ich=0;ich<chcol.size();++ich) {
       if (testflag_ && (!chcol[ich].flag().hasAllProperties(sigmask_) || chcol[ich].flag().hasAnyProperty(bkgmask_))) continue;
       idx.emplace_back(ich);
     }
     // Sort combo hits which are not flagged as background according to their corrected Time
     std::sort(idx.begin(),idx.end(),[&chcol](auto i, auto j){
       return chcol[i].correctedTime() < chcol[j].correctedTime();
     });

     const unsigned        noiseID(chcol.size()+1u);
     const unsigned        unprocessedID(chcol.size()+2u);
     unsigned              currentClusterID(0);
     // Using DFS(stack) instead of BFS(queue)
     // For DBSCAN, cluster membership of core points is invariant,
     // but traversal order may affect assignment of border points
     // in rare ambiguous cases. This change was validated to not
     // impact physics performance while improving cache locality.
     std::vector<unsigned> inspect;
     inspect.reserve(idx.size());
     std::vector<unsigned> hitToCluster(idx.size(),unprocessedID); // number of combohits used for clustering, cluster ID
     std::vector<unsigned> neighbors;
     neighbors.reserve(256);
     clusters.reserve(std::max(16UL, idx.size()/10));
     unsigned nNeighbors = 0;
     for (size_t i=0;i<idx.size();++i) {
       // If a point has already been assigned to a cluster, continue
       if ( hitToCluster[i] != unprocessedID) continue;

       // If the neighborhood is too sparse, assign it to noise
       nNeighbors = findNeighbors(i, idx, chcol, neighbors);
       if (nNeighbors < DBSminExpand_) {
         hitToCluster[i] = noiseID;
         continue;
       }

       hitToCluster[i] = currentClusterID;
       BkgCluster thisCluster;
       thisCluster.addHit(idx[i]);
       // Extend the cluster by adding/expanding around neighbors
       inspect.clear();
       for (const auto& j : neighbors) inspect.push_back(j);

       while (!inspect.empty()){
         auto j = inspect.back();
         inspect.pop_back();

         if (hitToCluster[j] == noiseID) {
           hitToCluster[j] = currentClusterID;
           thisCluster.addHit(idx[j]);
         }
         if (hitToCluster[j] != unprocessedID) continue;

         hitToCluster[j] = currentClusterID;
         thisCluster.addHit(idx[j]);

         nNeighbors = findNeighbors(j,idx,chcol,neighbors);
         if (nNeighbors >= DBSminExpand_){
           for (const auto& k : neighbors) {
             if (hitToCluster[k] == unprocessedID || hitToCluster[k] == noiseID)
               inspect.push_back(k);
           }
         }
       }
       if (thisCluster.hits().size() >= minClusterHits_){
         clusters.push_back(std::move(thisCluster));
         ++currentClusterID;
       }
     }
     // Calculate the cluster properties
     for (auto& cluster : clusters) calculateCluster(cluster, chcol);
     if (diag_ > 0) {
       unsigned nSmall(0), nStrawHitsSmall(0);
       for (const auto& cluster : clusters) {
         if (cluster.hits().size() < 3) {
           ++nSmall;
           unsigned nsh(0);
           float zmin( std::numeric_limits<float>::max()), zmax(-std::numeric_limits<float>::max());
           float phiclust = cluster.pos().phi();
           float phimin( std::numeric_limits<float>::max()), phimax(-std::numeric_limits<float>::max());
           float sqrSumDX(0.), sqrSumDY(0.), sqrSumDT(0.), sqrSumDPhi(0.);
           unsigned nchits = cluster.hits().size();
           for (auto idx : cluster.hits()) {
             const auto& hit = chcol[idx];
             nsh += hit.nStrawHits();
             nStrawHitsSmall += hit.nStrawHits();
             float hz = hit.pos().Z();
             if (hz < zmin) zmin = hz;
             if (hz > zmax) zmax = hz;
             float dx = hit.pos().x() - cluster.pos().x();
             float dy = hit.pos().y() - cluster.pos().y();
             sqrSumDX += dx*dx; sqrSumDY += dy*dy;
             sqrSumDT += std::pow(hit.correctedTime() - cluster.time(), 2);
             float dphi = hit.phi() - phiclust;
             if (dphi >  M_PI) dphi -= 2*M_PI;
             if (dphi < -M_PI) dphi += 2*M_PI;
             if (dphi < phimin) phimin = dphi;
             if (dphi > phimax) phimax = dphi;
             sqrSumDPhi += dphi*dphi;
           }
           std::cout << "[DBSClusterer] small cluster kerasvars"
                     << " crho="     << cluster.pos().Rho()
                     << " zdiff="    << (nchits > 1 ? zmax - zmin : 0.f)
                     << " phidiff="  << (nchits > 1 ? phimax - phimin : 0.f)
                     << " nsh="      << nsh
                     << " rmscrho="  << std::sqrt((sqrSumDX + sqrSumDY) / nchits)
                     << " rmsctime=" << std::sqrt(sqrSumDT / nchits)
                     << " rmscphi="  << std::sqrt(sqrSumDPhi / nchits) << std::endl;
         }
       }
       std::cout << "[DBSClusterer] small clusters (kerasQ=0.0): nclusters=" << nSmall
                 << " nStrawHits=" << nStrawHitsSmall << std::endl;
     }
     absorbSmallClusters(clusters, chcol);
  }

  //---------------------------------------------------------------------------------------
  // Find the neighbors of given a point - can use any suitable distance function
  unsigned DBSClusterer::findNeighbors(unsigned ihit, const std::vector<unsigned>& idx, const ComboHitCollection& chcol, std::vector<unsigned>& neighbors)
  {
    neighbors.clear();
    const auto& hit0 = chcol[idx[ihit]];
    float time0 = hit0.correctedTime();
    float x0    = hit0.pos().x();
    float y0    = hit0.pos().y();
    float z0    = hit0.pos().z();
    unsigned   nNeighbors = 0;
    if (hit0.nStrawHits() > 0) nNeighbors = hit0.nStrawHits() - 1;
    float minTime = time0 - deltaTime_;
    // Use binary search for O(log N) entry into the time-sorted index vector.
    // idx[i] contains the hit index; chcol[idx[i]] is sorted by correctedTime.
    auto it_start = std::partition_point(idx.begin(), idx.end(), [&chcol, minTime](unsigned i){
      return chcol[i].correctedTime() < minTime;
    });
    size_t istart = std::distance(idx.begin(),it_start);
    for (size_t j = istart; j < idx.size(); ++j){
      if (j == ihit) continue;
      const auto& hitj = chcol[idx[j]];
      float dt = hitj.correctedTime() - time0;
      if (dt > deltaTime_) break;
      // Time is constrained by partition_point (backward) and the break (forward)
      // Now check Spatial constraints
      if (std::abs(hitj.pos().z() - z0) > deltaZ_) continue;
      float dx = hitj.pos().x() - x0;
      float dy = hitj.pos().y() - y0;
      float distsq = (dx*dx) + (dy*dy);
      if (distsq <= deltaXY2_){
        neighbors.emplace_back(j);
        nNeighbors += hitj.nStrawHits();
      }
    }
    return nNeighbors;
  }


  //---------------------------------------------------------------------------------------
  // This is only used for diagnosis at this point
  float DBSClusterer::distance(const BkgCluster& cluster, const ComboHit& hit) const
  {
    float psep_x = hit.pos().x()-cluster.pos().x();
    float psep_y = hit.pos().y()-cluster.pos().y();
    return sqrt(psep_x*psep_x+psep_y*psep_y);
  }


  //---------------------------------------------------------------------------------------
  void DBSClusterer::calculateCluster(BkgCluster& cluster, const ComboHitCollection& chcol)
  {
    if (cluster.hits().empty()) {cluster.time(0.0f);cluster.pos(XYZVectorF(0.0f,0.0f,0.0f));return;}
    if (cluster.hits().size()==1) {
      int idx = cluster.hits().at(0);
      cluster.time(chcol[idx].correctedTime());
      cluster.edep(chcol[idx].energyDep());
      cluster.pos(XYZVectorF(chcol[idx].pos().x(),chcol[idx].pos().y(),chcol[idx].pos().z()));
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
  void DBSClusterer::classifyCluster(BkgCluster& cluster, const ComboHitCollection& chcol){

    // Code logic to classify cluster with MVA
    // Clusters with less than 3 combo hits have a default keras quality of 0.0
    // and they are not flagged as background clusters
    if(cluster.hits().size() < 2) {
      cluster.setKerasQ(0.0);
      return;
    }
    // find averages
    double sqrSumDeltaTime(0.),sqrSumDeltaX(0.), sqrSumDeltaY(0.), sqrSumDeltaPhi(0.);
    unsigned nhits(0);
    float zmin = std::numeric_limits<float>::max();
    float zmax = -std::numeric_limits<float>::max();
    float phimin = std::numeric_limits<float>::max();
    float phimax = -std::numeric_limits<float>::max();
    float phiclust = cluster.pos().phi();
    if(phiclust > M_PI) phiclust -=2*M_PI;
    if(phiclust < -M_PI) phiclust +=2*M_PI;
    // Safe: Clusters with < 3 hits are returned earlier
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
      float dphi_rel = phihit- phiclust;
      if(dphi_rel > M_PI)  dphi_rel -= 2*M_PI;
      if(dphi_rel < -M_PI) dphi_rel += 2*M_PI;
      if(dphi_rel < phimin) phimin = dphi_rel;
      if(dphi_rel > phimax) phimax = dphi_rel;
      sqrSumDeltaPhi  += dphi_rel*dphi_rel;
    }
    // Fill mva input variables (order must match training: crho, zdiff, phidiff, nsh, rmscrho, rmsctime, rmscphi)
    // nsh = total straw hit count, matching the BkgDiag branch of the same name used to produce training data.
    std::array<float,7> kerasvars;
    kerasvars[0] = cluster.pos().Rho();                              // crho
    kerasvars[1] = zmax - zmin;                                      // zdiff
    kerasvars[2] = phimax - phimin;                                  // phidiff
    kerasvars[3] = nhits;                                            // nsh
    kerasvars[4] = std::sqrt((sqrSumDeltaX+sqrSumDeltaY)/nchits);  // rmscrho
    kerasvars[5] = std::sqrt(sqrSumDeltaTime/nchits);               // rmsctime
    kerasvars[6] = std::sqrt(sqrSumDeltaPhi/nchits);                // rmscphi

    // Apply z-score normalization using training-set statistics
    std::array<float,7> rawvars = kerasvars;
    for (size_t i = 0; i < kerasvars.size(); ++i)
      kerasvars[i] = (kerasvars[i] - normMean_[i]) / normStd_[i];

    std::vector<float> kerasout = sofiePtr_->infer(kerasvars.data());
    cluster.setKerasQ(kerasout[0]);
    if (diag_ > 0)
      std::cout << "[DBSClusterer] kerasvars crho=" << rawvars[0]
                << " zdiff=" << rawvars[1] << " phidiff=" << rawvars[2]
                << " nsh=" << rawvars[3] << " rmscrho=" << rawvars[4]
                << " rmsctime=" << rawvars[5] << " rmscphi=" << rawvars[6]
                << " kerasQ=" << kerasout[0] << std::endl;
  }


  //---------------------------------------------------------------------------------------
  void DBSClusterer::absorbSmallClusters(BkgClusterCollection& clusters, const ComboHitCollection& chcol)
  {
    std::vector<size_t> largeIdx, smallIdx;
    for (size_t i = 0; i < clusters.size(); ++i) {
      if (clusters[i].hits().size() >= 3) largeIdx.push_back(i);
      else                                smallIdx.push_back(i);
    }
    if (largeIdx.empty() || smallIdx.empty()) return;

    std::vector<bool> absorbed(clusters.size(), false);
    std::vector<bool> modified(clusters.size(), false);

    for (auto si : smallIdx) {
      const auto& sc = clusters[si];
      float bestDist2 = std::numeric_limits<float>::max();
      size_t bestLi   = largeIdx[0];
      bool   found    = false;

      for (auto li : largeIdx) {
        const auto& lc = clusters[li];
        float dt = std::abs(sc.time() - lc.time());
        if (dt > absorbDeltaTime_) continue;
        float dz = std::abs(sc.pos().z() - lc.pos().z());
        if (dz > absorbDeltaZ_) continue;
        float dx   = sc.pos().x() - lc.pos().x();
        float dy   = sc.pos().y() - lc.pos().y();
        float dxy2 = dx*dx + dy*dy;
        if (dxy2 > absorbDeltaXY2_) continue;
        float d2 = (dt/absorbDeltaTime_)*(dt/absorbDeltaTime_)
                 + (dz/absorbDeltaZ_)*(dz/absorbDeltaZ_)
                 + dxy2/absorbDeltaXY2_;
        if (d2 < bestDist2) { bestDist2 = d2; bestLi = li; found = true; }
      }

      if (found) {
        for (auto h : sc.hits()) clusters[bestLi].addHit(h);
        absorbed[si]    = true;
        modified[bestLi] = true;
      }
    }

    // Recalculate properties of large clusters that received new hits
    for (auto li : largeIdx) {
      if (!modified[li]) continue;
      clusters[li].hitposition().clear();
      calculateCluster(clusters[li], chcol);
    }

    if (diag_ > 0) {
      unsigned nAbsorbed = 0;
      for (auto si : smallIdx) nAbsorbed += absorbed[si] ? 1 : 0;
      std::cout << "[DBSClusterer] absorbSmallClusters: absorbed " << nAbsorbed
                << " of " << smallIdx.size() << " small clusters" << std::endl;
    }

    // Remove absorbed clusters
    BkgClusterCollection remaining;
    remaining.reserve(clusters.size());
    for (size_t i = 0; i < clusters.size(); ++i) {
      if (!absorbed[i]) remaining.push_back(std::move(clusters[i]));
    }
    clusters = std::move(remaining);
  }

}
