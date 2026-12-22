#ifndef DBSPhysClusterer_HH
#define DBSPhysClusterer_HH

//
// DBSCAN clustering with physics-based cuts (no neural network).
//
// Uses DBSCAN density clustering to find hit clusters, then classifies
// them as background via simple cuts on cluster geometry and timing.
// Designed for stereo-hit (makeSTH) input.
//
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Sequence.h"
#include "Offline/RecoDataProducts/inc/StrawDigi.hh"
#include "Offline/TrkHitReco/inc/BkgClusterer.hh"

#include <string>

namespace mu2e {

  class DBSPhysClusterer : public BkgClusterer
  {
    public:

      struct Config
      {
        using Name    = fhicl::Name;
        using Comment = fhicl::Comment;
        fhicl::Atom<unsigned>         DBSminN{          Name("DBSminExpand"),     Comment("Min neighbor straw-hit count for DBSCAN core point") };
        fhicl::Atom<float>            hitDeltaTime{     Name("DeltaTime"),        Comment("Max corrected-time difference between hits [ns]") };
        fhicl::Atom<float>            hitDeltaZ{        Name("DeltaZ"),           Comment("Max Z difference between hits [mm]") };
        fhicl::Atom<float>            hitDeltaXY{       Name("DeltaXY"),          Comment("Max XY distance between hits [mm]") };
        fhicl::Atom<unsigned>         minClusterHits{   Name("MinClusterHits"),   Comment("Min combo hits to keep a cluster") };
        fhicl::Atom<float>            deltaZ2Threshold{ Name("DeltaZ2Threshold"), Comment("DeltaZ2 threshold for background classification [mm]") };
        fhicl::Atom<unsigned>         minNsh{           Name("MinNsh"),           Comment("Min straw hits for background classification") };
        fhicl::Sequence<std::string>  bkgmsk{           Name("BackgroundMask"),   Comment("Bkg hit selection mask") };
        fhicl::Sequence<std::string>  sigmsk{           Name("SignalMask"),       Comment("Signal hit selection mask") };
        fhicl::Atom<bool>             testflag{         Name("TestFlag"),         Comment("Test hit flags") };
        fhicl::Atom<bool>             cleanClusters{    Name("CleanClusters"),    Comment("Merge single-hit clusters with nearby multi-hit clusters"), false };
        fhicl::Atom<float>            cleanDistance{    Name("CleanDistance"),    Comment("Max distance for merging single-hit clusters [mm]"), 100.0f };
        fhicl::Atom<unsigned>         minNSHSingle{     Name("MinNSHSingle"),     Comment("Min nStrawHits for single-hit cluster veto (veto if > this value)"), 10 };
        fhicl::Atom<float>            minQual{          Name("MinQual"),          Comment("Max qual for single-hit cluster veto as background (veto if < this value)"), 0.01f };
        fhicl::Atom<bool>             cleanClusters2{   Name("CleanClusters2"),   Comment("Post-clustering merge of nearby clusters by time and phi"), false };
        fhicl::Atom<float>            mergeDeltaTime{   Name("MergeDeltaTime"),   Comment("Max time difference for post-clustering merge [ns]"), 10.0f };
        fhicl::Atom<float>            mergePhiAngle{    Name("MergePhiAngle"),    Comment("Max azimuthal angle difference for post-clustering merge [degrees]"), 10.0f };
        fhicl::Atom<int>              diag{             Name("Diag"),             Comment("Diagnosis level"), 0 };
      };

      DBSPhysClusterer(const std::optional<Config> config);
      virtual ~DBSPhysClusterer() {};

      void          init           ();
      virtual void  findClusters   (BkgClusterCollection& clusters, const ComboHitCollection& shcol);
      virtual void  classifyCluster(BkgCluster& cluster,            const ComboHitCollection& chcol);
      virtual float distance       (const BkgCluster& cluster,      const ComboHit& hit) const;

    private:
      unsigned findNeighbors    (unsigned ihit, const std::vector<unsigned>& idx,
                                 const ComboHitCollection& chcol, std::vector<unsigned>& neighbors);
      void     calculateCluster (BkgCluster& cluster, const ComboHitCollection& chcol);
      void     cleanClusters    (BkgClusterCollection& clusters, const ComboHitCollection& chcol);
      void     cleanClusters2   (BkgClusterCollection& clusters, const ComboHitCollection& chcol);

      unsigned      DBSminExpand_;
      float         deltaTime_;
      float         deltaZ_;
      float         deltaXY2_;
      unsigned      minClusterHits_;
      float         deltaZ2Threshold_;
      unsigned      minNsh_;
      StrawHitFlag  bkgmask_;
      StrawHitFlag  sigmask_;
      bool          testflag_;
      bool          cleanClusters_;
      float         cleanDistance_;
      unsigned      minNSHSingle_;
      float         minQual_;
      bool          cleanClusters2_;
      float         mergeDeltaTime_;
      float         mergePhiAngle_;
      int           diag_;
      mutable unsigned nSmallClusters_ = 0;
      mutable unsigned nSmallClusterHits_ = 0;
      mutable unsigned nVetoedSingleHits_ = 0;
      mutable unsigned nVetoedSingleHitClusters_ = 0;
  };
}

#endif
