// Unit test of the field outside the active volume (ISOutsideField), with the numbers of the
// FD-VD geometry dunevd10kt_3view_30deg_v6_refactored in the LArSoft frame (cathode at x = 0).
#define BOOST_TEST_MODULE ISOutsideField
#include "boost/test/unit_test.hpp"

#include "larsim/IonizationScintillation/ISOutsideField.h"

#include <stdexcept>
#include <vector>

namespace {
  using larg4::ISOutsideField;

  constexpr double Ed = 0.5;  // kV/cm
  constexpr double margin = 2.8;
  constexpr double gapY = (755.12 - 672.30) - margin;
  constexpr double gapZ = (6088.52 - 5976.30) - margin;

  ISOutsideField make(ISOutsideField::Mode mode, double constant = 1., double cap = -1.)
  {
    ISOutsideField::Config config;
    config.mode = mode;
    config.cageMargin = margin;
    config.constantField = constant;
    config.maxField = cap;
    std::vector<ISOutsideField::DriftRange> ranges{
      {geo::Coordinate::X, -651.92, -0.5, 0., 652.},
      {geo::Coordinate::X, 0.5, 652.08, 0., 652.}};
    return ISOutsideField{config,
                          ranges,
                          geo::BoxBoundedGeo{-651.92, 652.08, -672.30, 672.30, 0.5, 5976.30},
                          geo::BoxBoundedGeo{-758.04, 752.20, -755.12, 755.12, -111.72, 6088.52}};
  }

  double field(ISOutsideField const& f, double x, double y, double z)
  {
    return f.Field(Ed, geo::Point_t{x, y, z});
  }
}

BOOST_AUTO_TEST_CASE(zero_mode_is_zero_everywhere)
{
  auto const f = make(ISOutsideField::Mode::Zero);
  BOOST_CHECK(!f.enabled());
  BOOST_CHECK_EQUAL(field(f, 0., 715., 3000.), 0.);
  BOOST_CHECK_EQUAL(field(f, 100., 0., 3000.), 0.);
  BOOST_CHECK_EQUAL(field(f, -700., 715., 3000.), 0.);
}

BOOST_AUTO_TEST_CASE(formula_in_the_gaps)
{
  auto const f = make(ISOutsideField::Mode::Formula);
  BOOST_CHECK(f.enabled());
  // y side at the cathode height and half way up: E_d h / g
  BOOST_CHECK_CLOSE(field(f, 0., 715., 3000.), Ed * 652. / gapY, 1e-6);
  BOOST_CHECK_CLOSE(field(f, 326., 715., 3000.), Ed * 326. / gapY, 1e-6);
  BOOST_CHECK_CLOSE(field(f, -326., -715., 3000.), Ed * 326. / gapY, 1e-6);
  // z end
  BOOST_CHECK_CLOSE(field(f, 0., 0., 6040.), Ed * 652. / gapZ, 1e-6);
  // corner: the smaller of the two
  BOOST_CHECK_CLOSE(field(f, 0., 715., 6040.), Ed * 652. / gapZ, 1e-6);
}

BOOST_AUTO_TEST_CASE(zero_above_and_below_the_anodes)
{
  auto const f = make(ISOutsideField::Mode::Formula);
  BOOST_CHECK_EQUAL(field(f, -700., 715., 3000.), 0.);
  BOOST_CHECK_EQUAL(field(f, -700., 0., 3000.), 0.);
  BOOST_CHECK_EQUAL(field(f, 700., 0., 3000.), 0.);
  // outside the cryostat box
  BOOST_CHECK_EQUAL(field(f, 0., 800., 3000.), 0.);
}

BOOST_AUTO_TEST_CASE(drift_field_inside_the_cage)
{
  auto const f = make(ISOutsideField::Mode::Formula);
  BOOST_CHECK_CLOSE(field(f, 100., 0., 3000.), Ed, 1e-9);
  BOOST_CHECK_CLOSE(field(f, 100., 674., 3000.), Ed, 1e-9);  // between the active edge and the profiles
  BOOST_CHECK_CLOSE(field(f, 0., 0., 3000.), Ed, 1e-9);      // the cathode slab between the TPCs
}

BOOST_AUTO_TEST_CASE(cap_on_the_gap_field)
{
  auto const f = make(ISOutsideField::Mode::Formula, 1., 1.0);
  BOOST_CHECK_CLOSE(field(f, 0., 715., 3000.), 1.0, 1e-9);
  BOOST_CHECK_CLOSE(field(f, 600., 715., 3000.), Ed * 52. / gapY, 1e-6);  // below the cap: unchanged
  BOOST_CHECK_CLOSE(field(f, 100., 0., 3000.), Ed, 1e-9);                 // the cage is not capped
}

BOOST_AUTO_TEST_CASE(constant_mode)
{
  auto const f = make(ISOutsideField::Mode::Constant, 1.0);
  BOOST_CHECK_CLOSE(field(f, 0., 715., 3000.), 1.0, 1e-9);
  BOOST_CHECK_CLOSE(field(f, 500., 0., 6040.), 1.0, 1e-9);
  BOOST_CHECK_EQUAL(field(f, -700., 715., 3000.), 0.);
  BOOST_CHECK_CLOSE(field(f, 100., 0., 3000.), Ed, 1e-9);
}

BOOST_AUTO_TEST_CASE(mode_names)
{
  // double parentheses: Boost would otherwise try to print the enum class
  BOOST_CHECK((ISOutsideField::parseMode("Zero") == ISOutsideField::Mode::Zero));
  BOOST_CHECK((ISOutsideField::parseMode("Formula") == ISOutsideField::Mode::Formula));
  BOOST_CHECK((ISOutsideField::parseMode("Constant") == ISOutsideField::Mode::Constant));
  BOOST_CHECK_THROW(ISOutsideField::parseMode("formula"), std::invalid_argument);
}
