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
//   Voxels: [ ... ]  or  VoxelRange: [first, last] (inclusive)  or  VoxelRuns (grid job mode, below)
//   PhotonsPerEvent, EventsPerVoxel : photons of one voxel = PhotonsPerEvent * EventsPerVoxel
//   EnergyMean (eV, 9.7), EnergySigma (eV, 0.25), Time (ns, 0)
//   XClip: [xmin, xmax] (cm, optional): the box of every voxel is cut to this range in x, so that
//          voxels cut by the liquid surface or the floor are generated only in the liquid
// Event i of the job lights voxel list[i / EventsPerVoxel]; after the last voxel it stops
// with an exception if there are more events than configured (no silent wrap-around).
//
// Grid job mode (VoxelRuns given): the voxel list is a list of runs [first id, last id, photons per
// voxel] of consecutive ids, in library order. A voxel with P photons takes P / PhotonsPerEvent events
// (P must be a multiple of PhotonsPerEvent). The library's events are numbered 0, 1, ... along the list.
// A job is a block of EventsPerJob consecutive events; its block number comes from the job counter,
// which the grid jobscript sets as the subrun (source.firstSubRun):
//     block = BlockMap[subrun - FirstCounter]   if BlockMap is given,
//     block = subrun - FirstCounter             otherwise.
// The job's k-th event (k from 0) is library event FirstEvent + block * EventsPerJob + k (FirstEvent, default 0,
// lets a workflow take one family of the list with its own EventsPerJob). A job past the end of the
// list stops with an exception.
////////////////////////////////////////////////////////////////////////

#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "cetlib_except/exception.h"
#include "fhiclcpp/ParameterSet.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

#include <algorithm>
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
    bool fClip = false;
    double fClipMin = 0., fClipMax = 0.;
    unsigned long fEventCount = 0;

    // grid job mode
    bool fJobMode = false;
    unsigned long fEventsPerJob = 0;
    long fFirstCounter = 1;
    unsigned long fFirstEvent = 0;
    std::vector<long> fBlockMap;
    std::vector<long> fRunFirst, fRunLast;
    std::vector<unsigned long> fRunEventsPerVoxel, fRunStartEvent; // start: library event of the run's first voxel
    unsigned long fTotalEvents = 0;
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
    long const nvox = long(fNX) * fNY * fNZ;
    auto const clip = p.get<std::vector<double>>("XClip", {});
    if (!clip.empty()) {
      if (clip.size() != 2 || clip[1] <= clip[0])
        throw cet::exception("OpticalVoxelSource") << "XClip must be [xmin, xmax]\n";
      fClip = true;
      fClipMin = clip[0];
      fClipMax = clip[1];
    }
    if (fEventsPerVoxel == 0) throw cet::exception("OpticalVoxelSource") << "EventsPerVoxel 0\n";
    if (fPhotonsPerEvent == 0) throw cet::exception("OpticalVoxelSource") << "PhotonsPerEvent 0\n";

    if (p.has_key("VoxelRuns")) {
      fJobMode = true;
      fEventsPerJob = p.get<unsigned long>("EventsPerJob");
      fFirstCounter = p.get<long>("FirstCounter", 1);
      fFirstEvent = p.get<unsigned long>("FirstEvent", 0);
      fBlockMap = p.get<std::vector<long>>("BlockMap", {});
      if (fEventsPerJob == 0) throw cet::exception("OpticalVoxelSource") << "EventsPerJob 0\n";
      unsigned long ev = 0;
      for (auto const& r : p.get<std::vector<std::vector<long>>>("VoxelRuns")) {
        if (r.size() != 3 || r[1] < r[0] || r[0] < 0 || r[1] >= nvox || r[2] <= 0 ||
            static_cast<unsigned long>(r[2]) % fPhotonsPerEvent != 0)
          throw cet::exception("OpticalVoxelSource")
            << "bad run [first, last, photons]; photons must be a multiple of PhotonsPerEvent\n";
        unsigned long const epv = static_cast<unsigned long>(r[2]) / fPhotonsPerEvent;
        fRunFirst.push_back(r[0]);
        fRunLast.push_back(r[1]);
        fRunEventsPerVoxel.push_back(epv);
        fRunStartEvent.push_back(ev);
        ev += epv * static_cast<unsigned long>(r[1] - r[0] + 1);
      }
      fTotalEvents = ev;
      mf::LogInfo("OpticalVoxelSource")
        << "grid job mode: " << fRunFirst.size() << " runs, " << fTotalEvents << " library events, "
        << fEventsPerJob << " events per job, " << (fTotalEvents + fEventsPerJob - 1) / fEventsPerJob
        << " blocks";
    }
    else {
      if (p.has_key("Voxels"))
        fVoxels = p.get<std::vector<long>>("Voxels");
      else {
        auto const r = p.get<std::vector<long>>("VoxelRange");
        if (r.size() != 2 || r[1] < r[0])
          throw cet::exception("OpticalVoxelSource") << "VoxelRange must be [first, last]\n";
        for (long v = r[0]; v <= r[1]; ++v)
          fVoxels.push_back(v);
      }
      for (long v : fVoxels)
        if (v < 0 || v >= nvox)
          throw cet::exception("OpticalVoxelSource") << "voxel " << v << " outside the grid\n";
    }
    produces<std::vector<double>>();
  }

  void OpticalVoxelSource::produce(art::Event& e)
  {
    long v = 0;
    if (fJobMode) {
      long const key = static_cast<long>(e.id().subRun()) - fFirstCounter;
      long block = key;
      if (!fBlockMap.empty()) {
        if (key < 0 || key >= static_cast<long>(fBlockMap.size()))
          throw cet::exception("OpticalVoxelSource")
            << "job counter " << e.id().subRun() << " is outside BlockMap (" << fBlockMap.size()
            << " entries, first counter " << fFirstCounter << ")\n";
        block = fBlockMap[key];
      }
      if (block < 0) throw cet::exception("OpticalVoxelSource") << "negative block\n";
      unsigned long const g =
        fFirstEvent + static_cast<unsigned long>(block) * fEventsPerJob + fEventCount++;
      if (g >= fTotalEvents)
        throw cet::exception("OpticalVoxelSource")
          << "library event " << g << " (block " << block << ") is beyond the list (" << fTotalEvents
          << " events)\n";
      std::size_t const r =
        std::upper_bound(fRunStartEvent.begin(), fRunStartEvent.end(), g) - fRunStartEvent.begin() - 1;
      v = fRunFirst[r] + static_cast<long>((g - fRunStartEvent[r]) / fRunEventsPerVoxel[r]);
    }
    else {
      unsigned long const k = fEventCount++ / fEventsPerVoxel;
      if (k >= fVoxels.size())
        throw cet::exception("OpticalVoxelSource")
          << "event " << fEventCount << " but only " << fVoxels.size() << " voxels x "
          << fEventsPerVoxel << " events configured\n";
      v = fVoxels[k];
    }
    long const ix = v % fNX, iy = (v / fNX) % fNY, iz = v / (long(fNX) * fNY);
    double const dx = (fXMax - fXMin) / fNX, dy = (fYMax - fYMin) / fNY, dz = (fZMax - fZMin) / fNZ;
    double x0 = fXMin + ix * dx, x1 = fXMin + (ix + 1) * dx;
    if (fClip) {
      x0 = std::max(x0, fClipMin);
      x1 = std::min(x1, fClipMax);
      if (x1 <= x0)
        throw cet::exception("OpticalVoxelSource") << "voxel " << v << " has no liquid inside XClip\n";
    }
    auto out = std::make_unique<std::vector<double>>(std::vector<double>{
      double(v), double(fPhotonsPerEvent),
      x0, x1,
      fYMin + iy * dy, fYMin + (iy + 1) * dy,
      fZMin + iz * dz, fZMin + (iz + 1) * dz,
      fEnergyMean, fEnergySigma, fTime});
    mf::LogInfo("OpticalVoxelSource") << "event " << e.id().event() << ": voxel " << v << ", "
                                      << fPhotonsPerEvent << " photons";
    e.put(std::move(out));
  }

} // namespace evgen

DEFINE_ART_MODULE(evgen::OpticalVoxelSource)
