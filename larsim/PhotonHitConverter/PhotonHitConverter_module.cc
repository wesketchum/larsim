////////////////////////////////////////////////////////////////////////
// Class:       PhotonHitConverter
// Plugin Type: producer (Unknown Unknown)
// File:        PhotonHitConverter_module.cc
//
// Generated at Tue Dec 13 05:30:41 2022 by Alejandro Castillo using cetskelgen
// from  version .
////////////////////////////////////////////////////////////////////////

#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Principal/Run.h"
#include "art/Framework/Principal/SubRun.h"
#include "canvas/Utilities/InputTag.h"
#include "fhiclcpp/ParameterSet.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

#include "larcore/CoreUtils/ServiceUtil.h"
#include "larcore/Geometry/Geometry.h"
#include "larcorealg/Geometry/BoxBoundedGeo.h"
#include "larcorealg/Geometry/CryostatGeo.h"
#include "larcorealg/Geometry/OpDetGeo.h"

#include "lardataobj/Simulation/OpDetBacktrackerRecord.h"
#include "lardataobj/Simulation/SimPhotons.h"

#include "artg4tk/pluginDetectors/gdml/PhotonHit.hh"

#include "CLHEP/Units/SystemOfUnits.h"
#include "TGeoBBox.h"

#include <algorithm>
#include <cmath>

#include <memory>
#include <string>
#include <vector>

namespace sim {
  class PhotonHitConverter;
}

class sim::PhotonHitConverter : public art::EDProducer {
public:
  explicit PhotonHitConverter(fhicl::ParameterSet const& p);
  // The compiler-generated destructor is fine for non-base
  // classes without bare pointers or other resource use.
  // Plugins should not be copied or assigned.
  PhotonHitConverter(PhotonHitConverter const&) = delete;
  PhotonHitConverter(PhotonHitConverter&&) = delete;
  PhotonHitConverter& operator=(PhotonHitConverter const&) = delete;
  PhotonHitConverter& operator=(PhotonHitConverter&&) = delete;
  // Required functions.
  void produce(art::Event& e) override;
  void endJob() override;

private:
  // Declare member data here.
  const bool fUseLitePhotons;
  // If true, the optical detector of a hit is the one whose sensitive volume contains
  // the hit position (artg4tk PhotonHit stores it); otherwise the hit's copy number.
  const bool fOpDetFromPosition;
  // Position mode: a hit farther than this (cm) outside the nearest detector's volume
  // matches no detector and is dropped (counted, reported at end of job).
  const double fOpDetMatchTolerance;
  size_t nOpChannels;

  // position-mode diagnostics
  unsigned long fNHits = 0;
  unsigned long fNInside = 0;     // within 1e-3 cm of the detector box
  unsigned long fNUnmatched = 0;  // farther than fOpDetMatchTolerance: dropped
  unsigned long fNBadCopyNo = 0;  // copy-number mode: copy number >= number of detectors: dropped
  double fMaxOutside = 0.;        // largest distance outside the box among matched hits (cm)

  // channel of a hit, or -1 if it matches no detector
  int channelOf(artg4tk::PhotonHit const& hit, geo::CryostatGeo const& cryo);
};

sim::PhotonHitConverter::PhotonHitConverter(fhicl::ParameterSet const& p)
  : EDProducer{p}
  , fUseLitePhotons(p.get<bool>("UseLitePhotons"))
  , fOpDetFromPosition(p.get<bool>("OpDetFromPosition", false))
  , fOpDetMatchTolerance(p.get<double>("OpDetMatchTolerance", 1.0)) // ,
// More initializers here.
{
  // Call appropriate produces<>() functions here.
  if (fUseLitePhotons) {
    produces<std::vector<sim::SimPhotonsLite>>();
    produces<std::vector<sim::SimPhotonsLite>>("Reflected");
  }
  else {
    produces<std::vector<sim::SimPhotons>>();
    produces<std::vector<sim::SimPhotons>>("Reflected");
  }
}

int sim::PhotonHitConverter::channelOf(artg4tk::PhotonHit const& hit, geo::CryostatGeo const& cryo)
{
  ++fNHits;
  if (!fOpDetFromPosition) {
    int const id = hit.GetID();
    if (id < 0 || static_cast<size_t>(id) >= nOpChannels) {
      ++fNBadCopyNo;
      return -1;
    }
    return id;
  }
  // PhotonHit positions are in Geant4 units (mm); geometry works in cm
  geo::Point_t const pos{
    hit.GetXpos() / CLHEP::cm, hit.GetYpos() / CLHEP::cm, hit.GetZpos() / CLHEP::cm};
  unsigned int const ch = cryo.GetClosestOpDet(pos);
  geo::OpDetGeo const& od = cryo.OpDet(ch);
  // distance outside the detector's box (0 if inside)
  double outside = 0.;
  if (auto const* box = dynamic_cast<TGeoBBox const*>(od.Shape())) {
    auto const loc = od.toLocalCoords(pos);
    double const dx = std::max(0., std::abs(loc.X()) - box->GetDX());
    double const dy = std::max(0., std::abs(loc.Y()) - box->GetDY());
    double const dz = std::max(0., std::abs(loc.Z()) - box->GetDZ());
    outside = std::sqrt(dx * dx + dy * dy + dz * dz);
  }
  if (outside > fOpDetMatchTolerance) {
    ++fNUnmatched;
    return -1;
  }
  if (outside < 1e-3)
    ++fNInside;
  else
    fMaxOutside = std::max(fMaxOutside, outside);
  return static_cast<int>(ch);
}

void sim::PhotonHitConverter::endJob()
{
  mf::LogInfo log("PhotonHitConverter");
  log << "PhotonHitConverter summary: " << fNHits << " hits";
  if (fOpDetFromPosition)
    log << "; detector from position: " << fNInside << " inside the detector box, "
        << (fNHits - fNInside - fNUnmatched) << " outside but within " << fOpDetMatchTolerance
        << " cm (largest " << fMaxOutside << " cm), " << fNUnmatched << " matched no detector (dropped)";
  else
    log << "; detector from copy number: " << fNBadCopyNo
        << " with a copy number beyond the number of detectors (dropped)";
}

void sim::PhotonHitConverter::produce(art::Event& e)
{
  geo::GeometryCore const& geom = *(lar::providerFrom<geo::Geometry>());
  nOpChannels = geom.NOpDets();
  geo::CryostatGeo const& cryo = geom.Cryostat();

  //SimPhotonsLite
  std::unique_ptr<std::vector<sim::SimPhotonsLite>> photLiteCol{
    new std::vector<sim::SimPhotonsLite>{}};
  std::unique_ptr<std::vector<sim::SimPhotonsLite>> photLiteCol_ref{
    new std::vector<sim::SimPhotonsLite>{}};
  auto& photonLiteCollection{*photLiteCol};
  auto& photonLiteCollection_ref{*photLiteCol_ref};
  //SimPhotons
  std::unique_ptr<std::vector<sim::SimPhotons>> photCol{new std::vector<sim::SimPhotons>{}};
  std::unique_ptr<std::vector<sim::SimPhotons>> photCol_ref{new std::vector<sim::SimPhotons>{}};
  auto& photonCollection{*photCol};
  auto& photonCollection_ref{*photCol_ref};

  if (fUseLitePhotons) { //SimPhotonsLite
    photonLiteCollection.resize(nOpChannels);
    photonLiteCollection_ref.resize(nOpChannels);
    for (unsigned int i = 0; i < nOpChannels; ++i) {
      photonLiteCollection[i].OpChannel = i;
      photonLiteCollection_ref[i].OpChannel = i;
    }
  }
  else { //SimPhotons
    photonCollection.resize(nOpChannels);
    photonCollection_ref.resize(nOpChannels);
    for (unsigned int i = 0; i < nOpChannels; ++i) {
      photonCollection[i].fOpChannel = i;
      photonCollection_ref[i].fOpChannel = i;
    }
  }

  typedef std::vector<art::Handle<artg4tk::PhotonHitCollection>> HandleVector;
  auto allSims = e.getMany<artg4tk::PhotonHitCollection>();
  for (HandleVector::const_iterator i = allSims.begin(); i != allSims.end(); ++i) {
    const artg4tk::PhotonHitCollection& sims(**i);
    for (artg4tk::PhotonHitCollection::const_iterator j = sims.begin(); j != sims.end(); ++j) {
      const artg4tk::PhotonHit& photonHit = *j;
      if (fUseLitePhotons) {
        if (photonHit.GetEdep() > 6.19 * CLHEP::eV) {
          auto time = static_cast<int>(photonHit.GetTime());
          int const channel = channelOf(photonHit, cryo);
          if (channel < 0) continue;
          ++photonLiteCollection[channel].DetectedPhotons[time];
        }
        else {
          auto time = static_cast<int>(photonHit.GetTime());
          int const channel = channelOf(photonHit, cryo);
          if (channel < 0) continue;
          ++photonLiteCollection_ref[channel].DetectedPhotons[time];
        }
      }
      else {
        sim::OnePhoton photon;
        photon.SetInSD = false;
        photon.Energy = photonHit.GetEdep();
        auto time = photonHit.GetTime();
        photon.Time = time;
        int const channel = channelOf(photonHit, cryo);
        if (channel < 0) continue;
        if (photon.Energy > 6.19 * CLHEP::eV) {
          photonCollection[channel].insert(photonCollection[channel].end(), 1, photon);
        }
        else {
          photonCollection_ref[channel].insert(photonCollection_ref[channel].end(), 1, photon);
        }
      }
    }
  }
  if (fUseLitePhotons) {
    e.put(std::move(photLiteCol));
    e.put(std::move(photLiteCol_ref), "Reflected");
  }
  else {
    e.put(std::move(photCol));
    e.put(std::move(photCol_ref), "Reflected");
  }
}

DEFINE_ART_MODULE(sim::PhotonHitConverter)
