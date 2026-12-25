////////////////////////////////////////////////////////////////////////
// PhotonLibraryCounter: counts, per (voxel, optical detector), the photons of a
// photon-library build job and their arrival times, and writes counts together with
// the number of photons generated, so that statistics and merging of jobs are exact.
//
// Inputs per event:
//   SourceTag (std::vector<double>, OpticalVoxelSource layout): voxel id, photons, voxel box
//   PhotonTag (std::vector<sim::SimPhotons>, the direct-light collection of PhotonHitConverter)
// A voxel may span several events and several jobs: counts and photons add up.
//
// Output (TFileService, directory of the module label), written at end of job:
//   PhotonLibraryCounts: Voxel, OpChannel, Count, TMin, SumT, SumT2, SumLogD, SumLogD2, DelayHist[NBins]
//     times in ns since emission; delay D = t - straight-line time, straight-line time =
//     (distance from voxel centre to the nearest point of the detector's volume) / GroupVelocity;
//     SumLogD uses log(max(D, DelayFloor)); DelayHist bins edges DelayBinEdges (last bin open)
//   PhotonLibraryVoxels: Voxel, NGenerated
//   PhotonLibraryMetadata: Key, Value (strings): grid, group velocity, delay binning,
//     GDML name, the text of the optical parameter file, and any extra Metadata entries
//
// fhicl: SourceTag ("generator"), PhotonTag ("pdconv"), GroupVelocity (cm/ns, 13.0),
//        DelayBinEdges ([0,1,2,4,8,16,32,64,128] ns), DelayFloor (0.1 ns),
//        OpticalParamsFile (""; found on FW_SEARCH_PATH), GDML (""), Metadata ({} key: value)
////////////////////////////////////////////////////////////////////////

#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "art_root_io/TFileService.h"
#include "canvas/Utilities/InputTag.h"
#include "cetlib/search_path.h"
#include "cetlib_except/exception.h"
#include "fhiclcpp/ParameterSet.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

#include "larcore/Geometry/Geometry.h"
#include "larcorealg/Geometry/CryostatGeo.h"
#include "larcorealg/Geometry/GeometryCore.h"
#include "larcorealg/Geometry/OpDetGeo.h"
#include "lardataobj/Simulation/SimPhotons.h"

#include "TGeoBBox.h"
#include "TTree.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace phot {

  class PhotonLibraryCounter : public art::EDAnalyzer {
  public:
    explicit PhotonLibraryCounter(fhicl::ParameterSet const& p);
    void analyze(art::Event const& e) override;
    void endJob() override;

  private:
    struct Entry {
      long count = 0;
      float tmin = 1e30f;
      double sumT = 0., sumT2 = 0., sumLogD = 0., sumLogD2 = 0.;
      std::vector<int> hist;
    };

    art::InputTag fSourceTag, fPhotonTag;
    double fGroupVelocity;
    std::vector<double> fEdges;
    double fDelayFloor;
    std::string fOpticalParamsFile, fGDML;
    std::vector<std::pair<std::string, std::string>> fExtraMeta;

    std::map<std::pair<int, int>, Entry> fEntries;
    std::map<int, double> fGenerated;
    std::map<int, std::array<double, 6>> fBoxes; // box the photons of the voxel were generated in (cm)
    std::vector<double> fGrid; // box of the last voxel seen, for the metadata
    unsigned long fEvents = 0;

    double straightLineDistance(geo::OpDetGeo const& od, geo::Point_t const& p) const;
  };

  PhotonLibraryCounter::PhotonLibraryCounter(fhicl::ParameterSet const& p)
    : EDAnalyzer{p}
    , fSourceTag{p.get<art::InputTag>("SourceTag", "generator")}
    , fPhotonTag{p.get<art::InputTag>("PhotonTag", "pdconv")}
    , fGroupVelocity{p.get<double>("GroupVelocity", 13.0)}
    , fEdges{p.get<std::vector<double>>("DelayBinEdges", {0, 1, 2, 4, 8, 16, 32, 64, 128})}
    , fDelayFloor{p.get<double>("DelayFloor", 0.1)}
    , fOpticalParamsFile{p.get<std::string>("OpticalParamsFile", "")}
    , fGDML{p.get<std::string>("GDML", "")}
  {
    auto const meta = p.get<fhicl::ParameterSet>("Metadata", fhicl::ParameterSet{});
    for (auto const& k : meta.get_names())
      fExtraMeta.emplace_back(k, meta.get<std::string>(k));
    consumes<std::vector<double>>(fSourceTag);
    consumes<std::vector<sim::SimPhotons>>(fPhotonTag);
  }

  double PhotonLibraryCounter::straightLineDistance(geo::OpDetGeo const& od,
                                                    geo::Point_t const& p) const
  {
    auto const loc = od.toLocalCoords(p);
    auto const* box = dynamic_cast<TGeoBBox const*>(od.Shape());
    if (!box) return std::hypot(loc.X(), loc.Y(), loc.Z()); // distance to centre
    double const dx = std::max(0., std::abs(loc.X()) - box->GetDX());
    double const dy = std::max(0., std::abs(loc.Y()) - box->GetDY());
    double const dz = std::max(0., std::abs(loc.Z()) - box->GetDZ());
    return std::sqrt(dx * dx + dy * dy + dz * dz);
  }

  void PhotonLibraryCounter::analyze(art::Event const& e)
  {
    auto const& s = e.getProduct<std::vector<double>>(fSourceTag);
    if (s.size() < 8) throw cet::exception("PhotonLibraryCounter") << "bad source description\n";
    int const voxel = static_cast<int>(s[0]);
    fGenerated[voxel] += s[1];
    fGrid.assign(s.begin() + 2, s.begin() + 8);
    std::copy(s.begin() + 2, s.begin() + 8, fBoxes[voxel].begin());
    ++fEvents;
    geo::Point_t const centre{0.5 * (s[2] + s[3]), 0.5 * (s[4] + s[5]), 0.5 * (s[6] + s[7])};

    geo::CryostatGeo const& cryo = art::ServiceHandle<geo::Geometry const>()->Cryostat();
    std::size_t const nb = fEdges.size();
    for (auto const& ph : e.getProduct<std::vector<sim::SimPhotons>>(fPhotonTag)) {
      if (ph.empty()) continue;
      int const ch = ph.OpChannel();
      double const tgeo = straightLineDistance(cryo.OpDet(ch), centre) / fGroupVelocity;
      Entry& en = fEntries[{voxel, ch}];
      if (en.hist.empty()) en.hist.assign(nb, 0);
      for (sim::OnePhoton const& op : ph) {
        double const t = op.Time;
        double const d = t - tgeo;
        double const ld = std::log(std::max(d, fDelayFloor));
        ++en.count;
        en.tmin = std::min(en.tmin, float(t));
        en.sumT += t;
        en.sumT2 += t * t;
        en.sumLogD += ld;
        en.sumLogD2 += ld * ld;
        // bin k: edges[k] <= d < edges[k+1]; below edges[0] goes to bin 0; last bin open
        std::size_t k = std::upper_bound(fEdges.begin(), fEdges.end(), d) - fEdges.begin();
        k = (k == 0) ? 0 : k - 1;
        ++en.hist[k];
      }
    }
  }

  void PhotonLibraryCounter::endJob()
  {
    art::ServiceHandle<art::TFileService> tfs;
    int voxel = 0, ch = 0;
    long count = 0;
    float tmin = 0.f;
    double sumT = 0., sumT2 = 0., sumLogD = 0., sumLogD2 = 0., ngen = 0.;
    std::vector<int> hist(fEdges.size(), 0);
    TTree* tc = tfs->make<TTree>("PhotonLibraryCounts", "photon counts and arrival times");
    tc->Branch("Voxel", &voxel, "Voxel/I");
    tc->Branch("OpChannel", &ch, "OpChannel/I");
    tc->Branch("Count", &count, "Count/L");
    tc->Branch("TMin", &tmin, "TMin/F");
    tc->Branch("SumT", &sumT, "SumT/D");
    tc->Branch("SumT2", &sumT2, "SumT2/D");
    tc->Branch("SumLogD", &sumLogD, "SumLogD/D");
    tc->Branch("SumLogD2", &sumLogD2, "SumLogD2/D");
    tc->Branch("DelayHist", &hist);
    for (auto const& [key, en] : fEntries) {
      voxel = key.first;
      ch = key.second;
      count = en.count;
      tmin = en.tmin;
      sumT = en.sumT;
      sumT2 = en.sumT2;
      sumLogD = en.sumLogD;
      sumLogD2 = en.sumLogD2;
      hist = en.hist;
      tc->Fill();
    }
    TTree* tv = tfs->make<TTree>("PhotonLibraryVoxels", "photons generated per voxel");
    tv->Branch("Voxel", &voxel, "Voxel/I");
    tv->Branch("NGenerated", &ngen, "NGenerated/D");
    double box[6] = {0, 0, 0, 0, 0, 0};
    tv->Branch("Box", box, "Box[6]/D"); // xmin xmax ymin ymax zmin zmax of the generation box (x cut to the liquid)
    for (auto const& [v, n] : fGenerated) {
      voxel = v;
      ngen = n;
      std::copy(fBoxes[v].begin(), fBoxes[v].end(), box);
      tv->Fill();
    }

    std::vector<std::pair<std::string, std::string>> meta;
    std::ostringstream edges;
    for (double x : fEdges)
      edges << x << " ";
    meta.emplace_back("DelayBinEdges_ns", edges.str() + "(last bin open)");
    meta.emplace_back("DelayDefinition",
                      "t - d/GroupVelocity, d = distance from the voxel centre to the nearest point "
                      "of the optical detector volume");
    meta.emplace_back("GroupVelocity_cm_per_ns", std::to_string(fGroupVelocity));
    meta.emplace_back("DelayFloor_ns", std::to_string(fDelayFloor));
    meta.emplace_back("GDML", fGDML);
    meta.emplace_back("Events", std::to_string(fEvents));
    if (!fOpticalParamsFile.empty()) {
      std::string full;
      cet::search_path sp{"FW_SEARCH_PATH"};
      if (sp.find_file(fOpticalParamsFile, full)) {
        std::ifstream in(full);
        std::stringstream text;
        text << in.rdbuf();
        meta.emplace_back("OpticalParamsFile", full);
        meta.emplace_back("OpticalParams", text.str());
      }
      else
        meta.emplace_back("OpticalParamsFile", fOpticalParamsFile + " (not found)");
    }
    for (auto const& kv : fExtraMeta)
      meta.push_back(kv);
    std::string key, value;
    TTree* tm = tfs->make<TTree>("PhotonLibraryMetadata", "build metadata");
    tm->Branch("Key", &key);
    tm->Branch("Value", &value);
    for (auto const& [k, v] : meta) {
      key = k;
      value = v;
      tm->Fill();
    }
    mf::LogInfo("PhotonLibraryCounter")
      << fEntries.size() << " (voxel, detector) entries, " << fGenerated.size() << " voxels, "
      << fEvents << " events";
  }

} // namespace phot

DEFINE_ART_MODULE(phot::PhotonLibraryCounter)
