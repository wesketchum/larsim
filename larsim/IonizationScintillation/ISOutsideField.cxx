////////////////////////////////////////////////////////////////////////
// Class:       ISOutsideField
// File:        ISOutsideField.h and ISOutsideField.cxx
////////////////////////////////////////////////////////////////////////

#include "larsim/IonizationScintillation/ISOutsideField.h"

#include "larcorealg/Geometry/CryostatGeo.h"
#include "larcorealg/Geometry/GeometryCore.h"
#include "larcorealg/Geometry/TPCGeo.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace larg4 {

  namespace {
    double coord(geo::Point_t const& p, geo::Coordinate c)
    {
      switch (c) {
      case geo::Coordinate::X: return p.X();
      case geo::Coordinate::Y: return p.Y();
      default: return p.Z();
      }
    }

    double boxMin(geo::BoxBoundedGeo const& b, geo::Coordinate c)
    {
      return coord(b.Min(), c);
    }

    double boxMax(geo::BoxBoundedGeo const& b, geo::Coordinate c)
    {
      return coord(b.Max(), c);
    }
  }

  //----------------------------------------------------------------------------
  ISOutsideField::ISOutsideField(Config const& config,
                                 std::vector<DriftRange> ranges,
                                 geo::BoxBoundedGeo const& active,
                                 geo::BoxBoundedGeo const& cryostat)
    : fConfig{config}, fRanges{std::move(ranges)}, fActive{active}, fCryostat{cryostat}
  {}

  //----------------------------------------------------------------------------
  ISOutsideField::Mode ISOutsideField::parseMode(std::string const& name)
  {
    if (name == "Zero") return Mode::Zero;
    if (name == "Formula") return Mode::Formula;
    if (name == "Constant") return Mode::Constant;
    throw std::invalid_argument("ISOutsideField: Mode must be Zero, Formula or Constant, not '" +
                                name + "'");
  }

  //----------------------------------------------------------------------------
  ISOutsideField ISOutsideField::fromGeometry(Config const& config, geo::GeometryCore const& geom)
  {
    geo::CryostatGeo const& cryo = geom.Cryostat(geo::CryostatID{0});
    std::vector<DriftRange> ranges;
    geo::BoxBoundedGeo active{cryo.TPC(0).ActiveBoundingBox()};
    for (geo::TPCGeo const& tpc : cryo.IterateTPCs()) {
      active.ExtendToInclude(tpc.ActiveBoundingBox());
      auto const axis = tpc.DriftAxisWithSign().coordinate;
      DriftRange r{axis,
                   boxMin(tpc.ActiveBoundingBox(), axis),
                   boxMax(tpc.ActiveBoundingBox(), axis),
                   coord(tpc.GetCathodeCenter(), axis),
                   tpc.DriftDistance()};
      auto same = [&r](DriftRange const& o) {
        return o.axis == r.axis && std::abs(o.lo - r.lo) < 1e-3 && std::abs(o.hi - r.hi) < 1e-3;
      };
      if (std::none_of(ranges.begin(), ranges.end(), same)) ranges.push_back(r);
    }
    return ISOutsideField{config, std::move(ranges), active, cryo.BoundingBox()};
  }

  //----------------------------------------------------------------------------
  double ISOutsideField::Field(double efield, geo::Point_t const& p) const
  {
    if (fConfig.mode == Mode::Zero || fRanges.empty()) return 0.;
    if (!fCryostat.ContainsPosition(p)) return 0.;

    // Along the drift axis: inside the union of the drift ranges, else above or below the anodes.
    auto const axis = fRanges.front().axis;
    double const c = coord(p, axis);
    double lo = std::numeric_limits<double>::max(), hi = std::numeric_limits<double>::lowest();
    for (auto const& r : fRanges) {
      lo = std::min(lo, r.lo);
      hi = std::max(hi, r.hi);
    }
    if (c < lo || c > hi) return 0.;
    DriftRange const* best = nullptr;
    double bestDist = std::numeric_limits<double>::max();
    for (auto const& r : fRanges) {
      double const dist = c < r.lo ? r.lo - c : (c > r.hi ? c - r.hi : 0.);
      if (dist < bestDist) {
        bestDist = dist;
        best = &r;
      }
    }
    double const h = std::max(0., best->length - std::abs(c - best->cathode));

    // Transverse axes: inside the cage (active box plus the margin), or in a gap to the wall.
    double result = efield;
    bool inGap = false;
    for (auto const t : {geo::Coordinate::X, geo::Coordinate::Y, geo::Coordinate::Z}) {
      if (t == axis) continue;
      double const ct = coord(p, t);
      double const amin = boxMin(fActive, t), amax = boxMax(fActive, t);
      double g = 0.;
      if (ct < amin - fConfig.cageMargin)
        g = (amin - boxMin(fCryostat, t)) - fConfig.cageMargin;
      else if (ct > amax + fConfig.cageMargin)
        g = (boxMax(fCryostat, t) - amax) - fConfig.cageMargin;
      else
        continue;
      if (g <= 0.) continue;  // no room for a gap on this side: keep the drift field
      double const E = (fConfig.mode == Mode::Formula) ? efield * h / g : fConfig.constantField;
      result = inGap ? std::min(result, E) : E;
      inGap = true;
    }
    if (inGap && fConfig.maxField > 0.) result = std::min(result, fConfig.maxField);
    return result;
  }

}
