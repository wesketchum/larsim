////////////////////////////////////////////////////////////////////////
// PointDepositSource: test producer for checking photon-propagation models.
// Puts one sim::SimEnergyDeposit per event at a configured point, with a configured
// number of scintillation photons, so that PDFastSimPAR/PVS can be run on a point
// source with negligible Poisson noise.
//
// fhicl: Points: [ [x, y, z], ... ] (cm; event i uses point i, cycling)
//        NumPhotons (int, default 1e9), ScintYieldRatio (fast fraction, default 1),
//        Time (ns, default 0)
// Product: std::vector<sim::SimEnergyDeposit> (instance "")
////////////////////////////////////////////////////////////////////////

#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "cetlib_except/exception.h"
#include "fhiclcpp/ParameterSet.h"
#include "lardataobj/Simulation/SimEnergyDeposit.h"

#include <memory>
#include <vector>

namespace evgen {

  class PointDepositSource : public art::EDProducer {
  public:
    explicit PointDepositSource(fhicl::ParameterSet const& p);
    void produce(art::Event& e) override;

  private:
    std::vector<std::vector<double>> fPoints;
    int fNumPhotons;
    double fYieldRatio;
    double fTime;
    unsigned long fCount = 0;
  };

  PointDepositSource::PointDepositSource(fhicl::ParameterSet const& p)
    : EDProducer{p}
    , fPoints{p.get<std::vector<std::vector<double>>>("Points")}
    , fNumPhotons{p.get<int>("NumPhotons", 1000000000)}
    , fYieldRatio{p.get<double>("ScintYieldRatio", 1.0)}
    , fTime{p.get<double>("Time", 0.)}
  {
    if (fPoints.empty()) throw cet::exception("PointDepositSource") << "no Points\n";
    for (auto const& pt : fPoints)
      if (pt.size() != 3) throw cet::exception("PointDepositSource") << "point needs x y z\n";
    produces<std::vector<sim::SimEnergyDeposit>>();
  }

  void PointDepositSource::produce(art::Event& e)
  {
    auto const& pt = fPoints[fCount++ % fPoints.size()];
    geo::Point_t const p{pt[0], pt[1], pt[2]};
    auto out = std::make_unique<std::vector<sim::SimEnergyDeposit>>();
    // energy is irrelevant to the photon models; 1 MeV keeps edeposit/nphot finite
    out->emplace_back(fNumPhotons, 0, fYieldRatio, 1.0, p, p, fTime, fTime, 1, 11, 1);
    e.put(std::move(out));
  }

} // namespace evgen

DEFINE_ART_MODULE(evgen::PointDepositSource)
