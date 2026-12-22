////////////////////////////////////////////////////////////////////////
// Class:       ISOutsideField
// File:        ISOutsideField.h and ISOutsideField.cxx
// Description: Electric field for energy depositions outside the active
//              volume of a detector with a field cage (vertical drift).
//
//              Default (Mode::Zero): the field is zero, as ISCalcCorrelated
//              always did. Otherwise, from the geometry only:
//                - drift coordinate outside the drift range of every TPC
//                  (above or below the anode planes): zero field;
//                - inside the field cage, i.e. within `cageMargin` of the
//                  active box on both transverse axes: the drift field;
//                - between the field cage and the cryostat wall (liquid gap):
//                  Mode::Formula: E_drift * h / g, with h the distance to the
//                    anode along the drift axis and g the gap between the
//                    field-cage profile axis and the cryostat wall (the
//                    potential of the cage falls linearly from the cathode to
//                    the anode, the wall is grounded: flat-plate field);
//                  Mode::Constant: a configured field;
//                  at a corner the smaller of the two. The result is capped
//                  by `maxField` if that is positive.
////////////////////////////////////////////////////////////////////////

#ifndef IS_ISOUTSIDEFIELD_H
#define IS_ISOUTSIDEFIELD_H

#include "larcorealg/Geometry/BoxBoundedGeo.h"
#include "larcoreobj/SimpleTypesAndConstants/geo_types.h"
#include "larcoreobj/SimpleTypesAndConstants/geo_vectors.h"

#include <string>
#include <vector>

namespace geo {
  class GeometryCore;
}

namespace larg4 {
  class ISOutsideField {
  public:
    enum class Mode { Zero, Formula, Constant };

    struct Config {
      Mode mode{Mode::Zero};
      double cageMargin{0.};     ///< cm, active-box edge to the field-cage profile axis (FD-VD: 2.8)
      double constantField{1.};  ///< kV/cm, used by Mode::Constant
      double maxField{-1.};      ///< kV/cm, cap on the gap field; negative: no cap
    };

    /// Drift range of one TPC (or of several with the same range).
    struct DriftRange {
      geo::Coordinate axis;
      double lo;       ///< cm, active box along the drift axis
      double hi;
      double cathode;  ///< cm, cathode position along the drift axis
      double length;   ///< cm, drift distance (cathode to anode)
    };

    ISOutsideField() = default;
    ISOutsideField(Config const& config,
                   std::vector<DriftRange> ranges,
                   geo::BoxBoundedGeo const& active,
                   geo::BoxBoundedGeo const& cryostat);

    /// Builds the geometry part from the first cryostat (union of its TPC active boxes).
    static ISOutsideField fromGeometry(Config const& config, geo::GeometryCore const& geom);

    /// "Zero", "Formula" or "Constant"; throws std::invalid_argument otherwise.
    static Mode parseMode(std::string const& name);

    bool enabled() const { return fConfig.mode != Mode::Zero; }

    /// Field in kV/cm at a point outside the active volume; `efield` is the drift field in kV/cm.
    double Field(double efield, geo::Point_t const& p) const;

  private:
    Config fConfig;
    std::vector<DriftRange> fRanges;
    geo::BoxBoundedGeo fActive;
    geo::BoxBoundedGeo fCryostat;
  };
}

#endif
