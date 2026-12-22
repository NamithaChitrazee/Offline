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
        fhicl::Sequence<std::string>  bkgmsk{           Name("BackgroundMask"),   Comment("Bkg hit selection mask") };
        fhicl::Sequence<std::string>  sigmsk{           Name("SignalMask"),       Comment("Signal hit selection mask") };
        fhicl::Atom<bool>             testflag{         Name("TestFlag"),         Comment("Test hit flags") };
        fhicl::Atom<float>            cleanupDeltaTime{ Name("CleanupDeltaTime"), Comment("Max time diff for single-hit to multi-hit merge [ns]"), 5.0f };
        fhicl::Atom<float>            cleanupDeltaPhi{  Name("CleanupDeltaPhi"),  Comment("Max azimuthal angle diff for single-hit to multi-hit merge [degrees]"), 5.0f };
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
      void     cleanupSingleHits(BkgClusterCollection& clusters, const ComboHitCollection& chcol);

      unsigned      DBSminExpand_;
      float         deltaTime_;
      float         deltaZ_;
      float         deltaXY2_;
      unsigned      minClusterHits_;
      float         cleanupDeltaTime_;
      float         cleanupDeltaPhi_;
      StrawHitFlag  bkgmask_;
      StrawHitFlag  sigmask_;
      bool          testflag_;
      int           diag_;
  };
}

#endif
