#ifndef DBSClusterer_HH
#define DBSClusterer_HH

//
// DBScan clustering
//
//  Bertrand Echenard (2025) CIT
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

  class DBSClusterer : public BkgClusterer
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
        fhicl::Atom<float>            absorbDeltaTime{  Name("AbsorbDeltaTime"),  Comment("Max time diff for small cluster absorption into large clusters") };
        fhicl::Atom<float>            absorbDeltaZ{     Name("AbsorbDeltaZ"),     Comment("Max Z diff for small cluster absorption into large clusters") };
        fhicl::Atom<float>            absorbDeltaXY{    Name("AbsorbDeltaXY"),    Comment("Max XY diff for small cluster absorption into large clusters") };
        fhicl::Atom<int>              diag{             Name("Diag"),             Comment("Diagnosis level"),0 };
      };


      DBSClusterer(const std::optional<Config> config);
      virtual ~DBSClusterer() {};

      void          init        ();
      virtual void  findClusters   (BkgClusterCollection& clusters, const ComboHitCollection& shcol);
      virtual void  classifyCluster(BkgCluster& cluster,            const ComboHitCollection& chcol);
      virtual float distance       (const BkgCluster& cluster,      const ComboHit& hit) const;


    private:
      unsigned findNeighbors       (unsigned ihit, const std::vector<unsigned>& idx, const ComboHitCollection& chcol, std::vector<unsigned>& neighbors);
      void     calculateCluster    (BkgCluster& cluster, const ComboHitCollection& chcol);
      void     absorbSmallClusters (BkgClusterCollection& clusters, const ComboHitCollection& chcol);

      unsigned                DBSminExpand_;
      float                   deltaTime_;
      float                   deltaZ_;
      float                   deltaXY2_;
      unsigned                minClusterHits_;
      float                   absorbDeltaTime_;
      float                   absorbDeltaZ_;
      float                   absorbDeltaXY2_;
      StrawHitFlag            bkgmask_;
      StrawHitFlag            sigmask_;
      bool                    testflag_;
      std::string             kerasW_;
      std::string             kerasNorm_;
      int                     diag_;
      std::array<float,7>     normMean_{};  // z-score means  (default 0 = no shift)
      std::array<float,7>     normStd_ {1.f,1.f,1.f,1.f,1.f,1.f,1.f}; // z-score stds (default 1 = no scale)
      std::shared_ptr<TMVA_SOFIE_TrainBkgDiag::Session> sofiePtr_;
  };
}

#endif
