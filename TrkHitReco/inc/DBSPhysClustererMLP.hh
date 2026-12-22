#ifndef DBSPhysClustererMLP_HH
#define DBSPhysClustererMLP_HH

//
// DBSCAN clustering with physics-based cuts and ML-based single-hit cleanup.
// Uses geometric cleanup on single-hit clusters matched to multi-hit clusters.
// Optionally uses SOFIE-based ML to classify remaining single-hit clusters.
// Designed for stereo-hit (makeSTH) input.
//
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Sequence.h"
#include "Offline/RecoDataProducts/inc/StrawDigi.hh"
#include "Offline/TrkHitReco/inc/BkgClusterer.hh"
#include "Offline/TrkHitReco/inc/TrainBkgDiagMLP.hxx"

#include <string>
#include <memory>
#include <array>

namespace mu2e {

  class DBSPhysClustererMLP : public BkgClusterer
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
        fhicl::Atom<std::string>      kerasWeights{     Name("KerasWeights"),     Comment("Path to SOFIE keras model weights file"), "Offline/TrkHitReco/data/TrainBkgDiagMLP.dat" };
        fhicl::Atom<std::string>      kerasNorm{        Name("KerasNorm"),        Comment("Path to keras normalization constants file"), "Offline/TrkHitReco/data/TrainBkgDiagMLPNorm.dat" };
        fhicl::Atom<bool>             useMLQuality{     Name("UseMLQuality"),     Comment("Use ML to assign keras quality to single-hit clusters"), true };
        fhicl::Atom<float>            kerasQuality{     Name("KerasQuality"),     Comment("Keras quality cut for background classification"), 0.5f };
        fhicl::Atom<int>              diag{             Name("Diag"),             Comment("Diagnosis level"), 0 };
      };

      DBSPhysClustererMLP(const std::optional<Config> config);
      virtual ~DBSPhysClustererMLP() {};

      void          init           ();
      virtual void  findClusters   (BkgClusterCollection& clusters, const ComboHitCollection& shcol);
      virtual void  classifyCluster(BkgCluster& cluster,            const ComboHitCollection& chcol);
      virtual float distance       (const BkgCluster& cluster,      const ComboHit& hit) const;

    private:
      unsigned findNeighbors    (unsigned ihit, const std::vector<unsigned>& idx,
                                 const ComboHitCollection& chcol, std::vector<unsigned>& neighbors);
      void     calculateCluster (BkgCluster& cluster, const ComboHitCollection& chcol);
      void     cleanupSingleHits(BkgClusterCollection& clusters, const ComboHitCollection& chcol);
      void     classifyMLSingleHits(BkgCluster& cluster, const ComboHitCollection& chcol);

      unsigned      DBSminExpand_;
      float         deltaTime_;
      float         deltaZ_;
      float         deltaXY2_;
      unsigned      minClusterHits_;
      float         cleanupDeltaTime_;
      float         cleanupDeltaPhi_;
      std::string   kerasW_;
      std::string   kerasNorm_;
      bool          useMLQuality_;
      float         kerasQuality_;
      std::shared_ptr<TMVA_SOFIE_TrainBkgDiagMLP::Session> sofiePtr_;
      std::array<float, 6> normMean_;
      std::array<float, 6> normStd_;
      StrawHitFlag  bkgmask_;
      StrawHitFlag  sigmask_;
      bool          testflag_;
      int           diag_;
  };
}

#endif
