////////////////////////////////////////////////////////////////////////
// OpticalVoxelSource: describes, for each event, which voxel of a photon-library grid
// is lit and with how many optical photons. It makes no particles: the Geant4 primary
// generator larg4 OpticalVoxelGunAction reads this description and makes the photons,
// and PhotonLibraryCounter reads it to know the voxel and the number generated.
//
// Product: std::vector<double> (instance "" ), layout
//   [0] voxel id  [1] photons  [2..7] xmin xmax ymin ymax zmin zmax (cm)
//   [8] energy mean (eV)  [9] energy sigma (eV)  [10] emission time (ns)
//
// fhicl:
//   NX NY NZ, XMin XMax YMin YMax ZMin ZMax : voxel grid (id = ix + NX*(iy + NY*iz))
//   Voxels: [ ... ]  or  VoxelRange: [first, last] (inclusive)
//   PhotonsPerEvent, EventsPerVoxel : photons of one voxel = PhotonsPerEvent * EventsPerVoxel
//   EnergyMean (eV, 9.7), EnergySigma (eV, 0.25), Time (ns, 0)
// Event i of the job lights voxel list[i / EventsPerVoxel]; after the last voxel it stops
// with an exception if there are more events than configured (no silent wrap-around).
////////////////////////////////////////////////////////////////////////

#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "cetlib_except/exception.h"
#include "fhiclcpp/ParameterSet.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

#include <memory>
#include <vector>

namespace evgen {

  class OpticalVoxelSource : public art::EDProducer {
  public:
    explicit OpticalVoxelSource(fhicl::ParameterSet const& p);
    void produce(art::Event& e) override;

  private:
    int fNX, fNY, fNZ;
    double fXMin, fXMax, fYMin, fYMax, fZMin, fZMax;
    std::vector<long> fVoxels;
    unsigned long fPhotonsPerEvent;
    unsigned long fEventsPerVoxel;
    double fEnergyMean, fEnergySigma, fTime;
    unsigned long fEventCount = 0;
  };

  OpticalVoxelSource::OpticalVoxelSource(fhicl::ParameterSet const& p)
    : EDProducer{p}
    , fNX{p.get<int>("NX")}
    , fNY{p.get<int>("NY")}
    , fNZ{p.get<int>("NZ")}
    , fXMin{p.get<double>("XMin")}
    , fXMax{p.get<double>("XMax")}
    , fYMin{p.get<double>("YMin")}
    , fYMax{p.get<double>("YMax")}
    , fZMin{p.get<double>("ZMin")}
    , fZMax{p.get<double>("ZMax")}
    , fPhotonsPerEvent{p.get<unsigned long>("PhotonsPerEvent")}
    , fEventsPerVoxel{p.get<unsigned long>("EventsPerVoxel", 1)}
    , fEnergyMean{p.get<double>("EnergyMean", 9.7)}
    , fEnergySigma{p.get<double>("EnergySigma", 0.25)}
    , fTime{p.get<double>("Time", 0.)}
  {
    if (p.has_key("Voxels"))
      fVoxels = p.get<std::vector<long>>("Voxels");
    else {
      auto const r = p.get<std::vector<long>>("VoxelRange");
      if (r.size() != 2 || r[1] < r[0])
        throw cet::exception("OpticalVoxelSource") << "VoxelRange must be [first, last]\n";
      for (long v = r[0]; v <= r[1]; ++v)
        fVoxels.push_back(v);
    }
    long const nvox = long(fNX) * fNY * fNZ;
    for (long v : fVoxels)
      if (v < 0 || v >= nvox)
        throw cet::exception("OpticalVoxelSource") << "voxel " << v << " outside the grid\n";
    if (fEventsPerVoxel == 0) throw cet::exception("OpticalVoxelSource") << "EventsPerVoxel 0\n";
    produces<std::vector<double>>();
  }

  void OpticalVoxelSource::produce(art::Event& e)
  {
    unsigned long const k = fEventCount++ / fEventsPerVoxel;
    if (k >= fVoxels.size())
      throw cet::exception("OpticalVoxelSource")
        << "event " << fEventCount << " but only " << fVoxels.size() << " voxels x "
        << fEventsPerVoxel << " events configured\n";
    long const v = fVoxels[k];
    long const ix = v % fNX, iy = (v / fNX) % fNY, iz = v / (long(fNX) * fNY);
    double const dx = (fXMax - fXMin) / fNX, dy = (fYMax - fYMin) / fNY, dz = (fZMax - fZMin) / fNZ;
    auto out = std::make_unique<std::vector<double>>(std::vector<double>{
      double(v), double(fPhotonsPerEvent),
      fXMin + ix * dx, fXMin + (ix + 1) * dx,
      fYMin + iy * dy, fYMin + (iy + 1) * dy,
      fZMin + iz * dz, fZMin + (iz + 1) * dz,
      fEnergyMean, fEnergySigma, fTime});
    mf::LogInfo("OpticalVoxelSource") << "event " << e.id().event() << ": voxel " << v << ", "
                                      << fPhotonsPerEvent << " photons";
    e.put(std::move(out));
  }

} // namespace evgen

DEFINE_ART_MODULE(evgen::OpticalVoxelSource)
