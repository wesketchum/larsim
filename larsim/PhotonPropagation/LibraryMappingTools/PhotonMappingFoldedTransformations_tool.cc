/**
 * @file   PhotonMappingFoldedTransformations_tool.cc
 * @brief  Photon library mapping for a detector made of identical periods along z (the DUNE
 *         vertical-drift far detector): a "folded" library holds one interior cell (one period)
 *         and one end table (the first periods and the liquid beyond the end wall), and the
 *         other end is read through a 180 degree rotation about the x axis.
 *
 * Library space (the space of the photon library's voxel grid; x as the detector):
 *   z_lib in [LibraryZMin, LibraryZMin + Period): the interior cell
 *   z_lib in [LibraryZMin + Period, LibraryZMin + (1 + EndPeriods) Period): the end periods
 *   z_lib in [LibraryZMin + (1 + EndPeriods) Period, ... + (CellZ0 - EndShellZMin)): the end shell
 * A location beyond the middle of the detector (z > RotationZ / 2) is first rotated:
 * (x, y, z) -> (x, -y, RotationZ - z). Then a location in period k (k = floor((z - CellZ0) /
 * Period)) with k >= EndPeriods maps to the cell by translation, a location in periods 0 to
 * EndPeriods - 1 to the end periods, a location with z < CellZ0 to the end shell.
 *
 * Library channels (relative detectors):
 *   cell: detector d in period p, seen from a source in period k, gets (p - k + M) S + s(d),
 *     M = RelativePeriods, s(d) its slot (its place within a period: the index of the detector
 *     of ReferencePeriod at the same place), S the number of slots; |p - k| > M: not stored.
 *   end table: the detectors with z < CellZ0 + (EndPeriods + M) Period (end-wall detectors
 *     included): detector d in period p with a slot gets p S + s(d), the same channel as in the
 *     cell for p - k + M = p, so that a group of slots uses the same channels in both regions;
 *     the others (end-wall detectors, detectors without a slot) get (EndPeriods + M) S onwards,
 *     in order of (z, x, y). Groups of detectors should be closed under the rotation (a slot
 *     together with its partner slot), otherwise a group needs the partners' channels too.
 *   For a rotated location, detector d is replaced by its rotation partner (the detector at
 *   its rotated position).
 * With OpDetList, only the listed detectors are mapped; the library channels they can use, in
 * any region, are numbered compactly and returned by libraryChannelsNeeded(), so that the
 * library reads only those.
 *
 * Configuration (all lengths in cm):
 *   Period, CellZ0, RotationZ, EndPeriods, EndShellZMin, LibraryZMin, RelativePeriods,
 *   ReferencePeriod, MatchTolerance (default 0.8), OpDetList (default: all),
 *   DumpTablesTo (default empty: no dump): writes "<rotated> <k> <detector> <file channel>"
 *   for every table, so that the library converter uses exactly this numbering.
 * Detectors are ordered by their positions rounded to 1 cm.
 *
 * Split columns (ColumnSplits, default none): a grid column that holds two separate volumes (the
 * two sides of an opaque anode plate, the two halves of the cathode) keeps one of them and the
 * library stores the other in extra columns beyond the detector (x up to the library's MaxX).
 * Each rule is a table { XMin XMax YMin YMax ZLibMax Split LowShift HighShift }: a library-space
 * position with XMin <= x < XMax, YMin <= y < YMax and z_lib < ZLibMax is moved in x by LowShift
 * if x < Split, by HighShift otherwise. A shift is a whole number of columns, so the position
 * keeps its place within the voxel. These virtual positions only make sense voxel by voxel: the
 * photon visibility service must not interpolate (Interpolate: false, its default).
 */

#include "larcore/CoreUtils/ServiceUtil.h"
#include "larcore/Geometry/Geometry.h"
#include "larcorealg/Geometry/CryostatGeo.h"
#include "larcorealg/Geometry/GeometryCore.h"
#include "larcorealg/Geometry/OpDetGeo.h"
#include "larsim/PhotonPropagation/LibraryMappingTools/IPhotonMappingTransformations.h"

#include "art/Utilities/ToolMacros.h"
#include "canvas/Utilities/Exception.h"
#include "fhiclcpp/ParameterSet.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <string>
#include <map>
#include <numeric>
#include <set>
#include <tuple>
#include <vector>

namespace phot {

  class PhotonMappingFoldedTransformations : public IPhotonMappingTransformations {
  public:
    explicit PhotonMappingFoldedTransformations(fhicl::ParameterSet const& p);

    geo::Point_t detectorToLibrary(geo::Point_t const& location) const override;
    LibraryIndex_t opDetToLibraryIndex(geo::Point_t const& location,
                                       OpDetID_t opDetID) const override
    {
      auto const& m = opDetsToLibraryIndices(location);
      return (opDetID >= 0 && size_t(opDetID) < m.size()) ? m[opDetID] : InvalidLibraryIndex;
    }
    OpDetID_t libraryIndexToOpDet(geo::Point_t const& location,
                                  LibraryIndex_t libIndex) const override
    {
      auto const& m = libraryIndicesToOpDets(location);
      return (libIndex >= 0 && size_t(libIndex) < m.size()) ? m[libIndex] : InvalidOpDetID;
    }
    OpDetToLibraryIndexMap const& opDetsToLibraryIndices(
      geo::Point_t const& location) const override
    {
      return fTables[tableOf(location)].toLib;
    }
    std::size_t opDetMappingSize() const override { return fNOpDets; }
    LibraryIndexToOpDetMap const& libraryIndicesToOpDets(
      geo::Point_t const& location) const override
    {
      return fTables[tableOf(location)].toOpDet;
    }
    std::size_t libraryMappingSize(geo::Point_t const&) const override { return fNeeded.size(); }
    std::vector<LibraryIndex_t> libraryChannelsNeeded() const override { return fNeeded; }

  private:
    struct Table {
      std::vector<int> fileChannel; // per detector: channel in the library file, or -1
      OpDetToLibraryIndexMap toLib; // per detector: compact library index
      LibraryIndexToOpDetMap toOpDet;
    };

    struct ColumnSplit {
      double xMin, xMax, yMin, yMax, zLibMax, split, lowShift, highShift;
    };

    double fPeriod, fCellZ0, fRotationZ, fEndShellZMin, fLibraryZMin, fTolerance;
    std::vector<ColumnSplit> fSplits;
    int fEndPeriods, fM, fRefPeriod;
    size_t fNOpDets = 0;
    int fMaxPeriod = 0;
    std::vector<geo::Point_t> fPos;
    std::vector<int> fPartner; // rotation partner of each detector
    std::vector<LibraryIndex_t> fNeeded;
    // tables: index = rotated * (fMaxPeriod + 2) + (k + 1), k = -1 for end periods and shell
    std::vector<Table> fTables;

    int periodOf(double z) const { return static_cast<int>(std::floor((z - fCellZ0) / fPeriod)); }
    bool rotated(geo::Point_t const& p) const { return p.Z() > fRotationZ / 2; }
    geo::Point_t rotate(geo::Point_t const& p) const { return {p.X(), -p.Y(), fRotationZ - p.Z()}; }
    int findDetector(geo::Point_t const& p) const;
    size_t tableIndex(bool rot, int k) const { return (rot ? 1 : 0) * (fMaxPeriod + 2) + (k + 1); }
    size_t tableOf(geo::Point_t const& location) const;
  };

  //----------------------------------------------------------------------------
  PhotonMappingFoldedTransformations::PhotonMappingFoldedTransformations(
    fhicl::ParameterSet const& p)
    : fPeriod(p.get<double>("Period"))
    , fCellZ0(p.get<double>("CellZ0"))
    , fRotationZ(p.get<double>("RotationZ"))
    , fEndShellZMin(p.get<double>("EndShellZMin"))
    , fLibraryZMin(p.get<double>("LibraryZMin", 0.))
    , fTolerance(p.get<double>("MatchTolerance", 0.8))
    , fEndPeriods(p.get<int>("EndPeriods"))
    , fM(p.get<int>("RelativePeriods"))
    , fRefPeriod(p.get<int>("ReferencePeriod"))
  {
    auto const& cryo = lar::providerFrom<geo::Geometry>()->Cryostat();
    fNOpDets = cryo.NOpDet();
    for (size_t d = 0; d < fNOpDets; ++d)
      fPos.push_back(cryo.OpDet(d).GetCenter());
    fMaxPeriod = periodOf(fRotationZ / 2) + 1;

    for (auto const& s : p.get<std::vector<fhicl::ParameterSet>>("ColumnSplits", {})) {
      ColumnSplit const c{s.get<double>("XMin"),
                          s.get<double>("XMax"),
                          s.get<double>("YMin"),
                          s.get<double>("YMax"),
                          s.get<double>("ZLibMax"),
                          s.get<double>("Split"),
                          s.get<double>("LowShift"),
                          s.get<double>("HighShift")};
      if (!(c.xMin < c.xMax && c.yMin < c.yMax && c.xMin <= c.split && c.split <= c.xMax))
        throw art::Exception(art::errors::Configuration)
          << "PhotonMappingFoldedTransformations: ColumnSplits entry with XMin " << c.xMin
          << ", XMax " << c.xMax << ", Split " << c.split << " is not consistent.\n";
      fSplits.push_back(c);
    }

    // rotation partners
    for (size_t d = 0; d < fNOpDets; ++d) {
      int const q = findDetector(rotate(fPos[d]));
      if (q < 0)
        throw art::Exception(art::errors::Configuration)
          << "PhotonMappingFoldedTransformations: optical detector " << d << " at " << fPos[d]
          << " has no detector at its rotated position.\n";
      fPartner.push_back(q);
    }

    // slots: the detectors of the reference period
    std::vector<int> ref;
    for (size_t d = 0; d < fNOpDets; ++d)
      if (periodOf(fPos[d].Z()) == fRefPeriod) ref.push_back(d);
    auto r1 = [](double v) { return std::lround(v); };
    std::sort(ref.begin(), ref.end(), [&](int a, int b) {
      return std::make_tuple(r1(fPos[a].X()), r1(fPos[a].Y()), r1(fPos[a].Z())) <
             std::make_tuple(r1(fPos[b].X()), r1(fPos[b].Y()), r1(fPos[b].Z()));
    });
    int const S = ref.size();
    std::vector<int> slot(fNOpDets, -1);
    for (size_t d = 0; d < fNOpDets; ++d) {
      int const pd = periodOf(fPos[d].Z());
      if (pd < 0) continue;
      geo::Point_t const q{fPos[d].X(), fPos[d].Y(), fPos[d].Z() - (pd - fRefPeriod) * fPeriod};
      for (int s = 0; s < S; ++s)
        if ((fPos[ref[s]] - q).R() < fTolerance) {
          slot[d] = s;
          break;
        }
    }
    // end table detectors
    std::vector<int> endDets;
    for (size_t d = 0; d < fNOpDets; ++d)
      if (fPos[d].Z() < fCellZ0 + (fEndPeriods + fM) * fPeriod) endDets.push_back(d);
    std::sort(endDets.begin(), endDets.end(), [&](int a, int b) {
      return std::make_tuple(r1(fPos[a].Z()), r1(fPos[a].X()), r1(fPos[a].Y())) <
             std::make_tuple(r1(fPos[b].Z()), r1(fPos[b].X()), r1(fPos[b].Y()));
    });
    // numbered like the cell where possible (period p, slot s -> p S + s), so that a group of
    // slots uses the same library channels in the cell and in the end table; the others (end-wall
    // detectors, detectors without a slot) follow, in order of (z, x, y)
    std::vector<int> endIndex(fNOpDets, -1);
    int nextExtra = (fEndPeriods + fM) * S;
    for (int d : endDets) {
      int const pd = periodOf(fPos[d].Z());
      endIndex[d] = (pd >= 0 && slot[d] >= 0) ? pd * S + slot[d] : nextExtra++;
    }

    // file channel of each (physical) detector, per table
    fTables.resize(2 * (fMaxPeriod + 2));
    for (int rot = 0; rot < 2; ++rot) {
      for (int k = -1; k <= fMaxPeriod; ++k) {
        if (k >= 0 && k < fEndPeriods) continue; // end periods use the k = -1 table
        Table& t = fTables[tableIndex(rot, k)];
        t.fileChannel.assign(fNOpDets, -1);
        for (size_t d = 0; d < fNOpDets; ++d) {
          int const dd = rot ? fPartner[d] : d; // the detector seen in the unrotated frame
          if (k < 0)
            t.fileChannel[d] = endIndex[dd];
          else if (slot[dd] >= 0) {
            int const m = periodOf(fPos[dd].Z()) - k;
            if (std::abs(m) <= fM) t.fileChannel[d] = (m + fM) * S + slot[dd];
          }
        }
      }
    }
    for (int rot = 0; rot < 2; ++rot)
      for (int k = 0; k < fEndPeriods; ++k)
        fTables[tableIndex(rot, k)] = fTables[tableIndex(rot, -1)];

    // group: the library channels the listed detectors can use, numbered compactly
    auto const list = p.get<std::vector<unsigned int>>("OpDetList", {});
    std::vector<bool> inGroup(fNOpDets, list.empty());
    for (unsigned int d : list) {
      if (d >= fNOpDets || inGroup[d])
        throw art::Exception(art::errors::Configuration)
          << "PhotonMappingFoldedTransformations: OpDetList detector " << d
          << " is out of range or appears twice.\n";
      inGroup[d] = true;
    }
    std::set<int> needed;
    for (auto const& t : fTables)
      for (size_t d = 0; d < fNOpDets; ++d)
        if (inGroup[d] && t.fileChannel[d] >= 0) needed.insert(t.fileChannel[d]);
    fNeeded.assign(needed.begin(), needed.end());
    std::map<int, int> compact;
    for (size_t i = 0; i < fNeeded.size(); ++i)
      compact[fNeeded[i]] = i;
    for (auto& t : fTables) {
      t.toLib.assign(fNOpDets, InvalidLibraryIndex);
      t.toOpDet.assign(fNeeded.size(), InvalidOpDetID);
      for (size_t d = 0; d < fNOpDets; ++d) {
        if (!inGroup[d] || t.fileChannel[d] < 0) continue;
        int const c = compact.at(t.fileChannel[d]);
        t.toLib[d] = c;
        t.toOpDet[c] = d;
      }
    }

    if (auto const dump = p.get<std::string>("DumpTablesTo", ""); !dump.empty()) {
      std::ofstream out(dump);
      out << "# rotated k detector file_channel (k = -1: end periods and end shell)\n";
      for (int rot = 0; rot < 2; ++rot)
        for (int k = -1; k <= fMaxPeriod; ++k)
          for (size_t d = 0; d < fNOpDets; ++d)
            out << rot << ' ' << k << ' ' << d << ' ' << fTables[tableIndex(rot, k)].fileChannel[d]
                << '\n';
    }

    int nSlotted = std::count_if(slot.begin(), slot.end(), [](int s) { return s >= 0; });
    mf::LogInfo("PhotonMappingFoldedTransformations")
      << fNOpDets << " optical detectors, " << S << " slots per period (" << nSlotted
      << " detectors in periods with a slot), " << endDets.size()
      << " end-table detectors; " << (list.empty() ? fNOpDets : list.size())
      << " detectors mapped, using " << fNeeded.size() << " library channels";
  }

  //----------------------------------------------------------------------------
  int PhotonMappingFoldedTransformations::findDetector(geo::Point_t const& p) const
  {
    for (size_t d = 0; d < fNOpDets; ++d)
      if ((fPos[d] - p).R() < fTolerance) return d;
    return -1;
  }

  //----------------------------------------------------------------------------
  size_t PhotonMappingFoldedTransformations::tableOf(geo::Point_t const& location) const
  {
    bool const rot = rotated(location);
    double const z = rot ? fRotationZ - location.Z() : location.Z();
    int k = periodOf(z);
    if (k < fEndPeriods) k = -1;
    if (k > fMaxPeriod) k = fMaxPeriod;
    return tableIndex(rot, k);
  }

  //----------------------------------------------------------------------------
  geo::Point_t PhotonMappingFoldedTransformations::detectorToLibrary(
    geo::Point_t const& location) const
  {
    geo::Point_t const p = rotated(location) ? rotate(location) : location;
    double const dz = p.Z() - fCellZ0;
    double zlib;
    if (dz < 0) // end shell
      zlib = fLibraryZMin + (1 + fEndPeriods) * fPeriod + (p.Z() - fEndShellZMin);
    else if (dz < fEndPeriods * fPeriod) // end periods
      zlib = fLibraryZMin + fPeriod + dz;
    else // interior cell, by translation
      zlib = fLibraryZMin + (dz - std::floor(dz / fPeriod) * fPeriod);
    double x = p.X();
    for (auto const& s : fSplits) {
      if (x >= s.xMin && x < s.xMax && p.Y() >= s.yMin && p.Y() < s.yMax && zlib < s.zLibMax) {
        x += (x < s.split) ? s.lowShift : s.highShift;
        break;
      }
    }
    return {x, p.Y(), zlib};
  }

} // namespace phot

DEFINE_ART_CLASS_TOOL(phot::PhotonMappingFoldedTransformations)
