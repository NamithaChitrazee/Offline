#ifndef DBSStereoClusterer_HH
#define DBSStereoClusterer_HH

//
// DBScan clustering on stereo ComboHits.
// Hits are sorted downstream-to-upstream (by station descending, then time)
// before DBSCAN expansion, mirroring DeltaFinder's seed-linking direction.
// absorbSmallClusters is intentionally removed.
//
//  Based on DBSClusterer by Bertrand Echenard (2025) CIT
//
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Sequence.h"
#include "Offline/RecoDataProducts/inc/StrawDigi.hh"
#include "Offline/TrkHitReco/inc/BkgClusterer.hh"

#include <string>


//Inference class
namespace TMVA_SOFIE_TrainBkgDiag {
  class Session;
}


namespace mu2e {

  class DBSStereoClusterer : public BkgClusterer
  {
    public:

      struct Config
      {
        using Name    = fhicl::Name;
        using Comment = fhicl::Comment;
        fhicl::Atom<unsigned>         DBSminN{          Name("DBSminExpand"),     Comment("Min number neighbors for DBScan algo") };
        fhicl::Atom<float>            hitDeltaTime{     Name("DeltaTime"),        Comment("Max time difference between hits") };
        fhicl::Atom<float>            hitDeltaZ{        Name("DeltaZ"),           Comment("Max Z difference between hits") };
        fhicl::Atom<float>            hitDeltaXY{       Name("DeltaXY"),          Comment("Max XY difference between hits") };
        fhicl::Atom<unsigned>         minClusterHits{   Name("MinClusterHits"),   Comment("Min number hits in cluster") };
        fhicl::Sequence<std::string>  bkgmsk{           Name("BackgroundMask"),   Comment("Bkg hit selection mask") };
        fhicl::Sequence<std::string>  sigmsk{           Name("SignalMask"),       Comment("Signal hit selection mask") };
        fhicl::Atom<bool>             testflag{         Name("TestFlag"),         Comment("Test hit flags") };
        fhicl::Atom<std::string>      kerasWeights{     Name("KerasWeights"),     Comment("Weights for keras model") };
        fhicl::Atom<std::string>      kerasNorm{        Name("KerasNorm"),        Comment("Z-score normalization constants for keras inputs") };
        fhicl::Atom<int>              diag{             Name("Diag"),             Comment("Diagnosis level"),0 };
      };


      DBSStereoClusterer(const std::optional<Config> config);
      virtual ~DBSStereoClusterer() {};

      void          init        ();
      virtual void  findClusters   (BkgClusterCollection& clusters, const ComboHitCollection& shcol);
      virtual void  classifyCluster(BkgCluster& cluster,            const ComboHitCollection& chcol);
      virtual float distance       (const BkgCluster& cluster,      const ComboHit& hit) const;


    private:
      // Per-station block boundaries in the downstream-to-upstream sorted idx array.
      // stationBounds_[s] = {first, one_past_last} for station s.
      // Sized to 20 — a safe upper bound for Mu2e stations (actual kNStations = 18, i.e. 36 planes / 2).
      static constexpr int kMaxStations = 20;
      using StationBounds = std::array<std::pair<size_t,size_t>, kMaxStations>;

      unsigned findNeighbors    (unsigned ihit, const std::vector<unsigned>& idx, const ComboHitCollection& chcol,
                                 const StationBounds& stBounds, std::vector<unsigned>& neighbors);
      void     calculateCluster (BkgCluster& cluster, const ComboHitCollection& chcol);

      unsigned                DBSminExpand_;
      float                   deltaTime_;
      float                   deltaZ_;
      float                   deltaXY2_;
      unsigned                minClusterHits_;
      StrawHitFlag            bkgmask_;
      StrawHitFlag            sigmask_;
      bool                    testflag_;
      std::string             kerasW_;
      std::string             kerasNorm_;
      int                     diag_;
      std::array<float,7>     normMean_{};
      std::array<float,7>     normStd_ {1.f,1.f,1.f,1.f,1.f,1.f,1.f};
      std::shared_ptr<TMVA_SOFIE_TrainBkgDiag::Session> sofiePtr_;
  };
}

#endif
