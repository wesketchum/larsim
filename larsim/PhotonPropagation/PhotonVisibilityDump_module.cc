////////////////////////////////////////////////////////////////////////
// PhotonVisibilityDump: test analyzer. For each configured point, writes what
// PhotonVisibilityService returns for every optical detector: the visibility and, if the
// library has timing parameters, the parameters. One line per (point, detector) with a
// non-zero visibility: "<point> <detector> <visibility> <par0> <par1> ...".
// Parameters: Points ([[x, y, z], ...] cm), OutFile.
////////////////////////////////////////////////////////////////////////
#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "fhiclcpp/ParameterSet.h"
#include "larsim/PhotonPropagation/PhotonVisibilityService.h"

#include <fstream>
#include <string>
#include <vector>

namespace phot {
  class PhotonVisibilityDump : public art::EDAnalyzer {
  public:
    explicit PhotonVisibilityDump(fhicl::ParameterSet const& p)
      : EDAnalyzer{p}
      , fPoints{p.get<std::vector<std::vector<double>>>("Points")}
      , fOutFile{p.get<std::string>("OutFile")}
    {}
    void analyze(art::Event const&) override
    {
      if (fDone) return;
      fDone = true;
      art::ServiceHandle<PhotonVisibilityService const> pvs;
      std::ofstream out(fOutFile);
      out.precision(7);
      for (size_t i = 0; i < fPoints.size(); ++i) {
        geo::Point_t const p{fPoints[i][0], fPoints[i][1], fPoints[i][2]};
        auto const vis = pvs->GetAllVisibilities(p);
        if (!vis) continue;
        MappedParams_t pars;
        if (pvs->IncludeParPropTime()) pars = pvs->GetTimingPar(p);
        for (size_t d = 0; d < pvs->NOpChannels(); ++d) {
          if (vis[d] <= 0.) continue;
          out << i << ' ' << d << ' ' << vis[d];
          if (pvs->IncludeParPropTime())
            for (float v : pars[d])
              out << ' ' << v;
          out << '\n';
        }
      }
    }

  private:
    std::vector<std::vector<double>> fPoints;
    std::string fOutFile;
    bool fDone = false;
  };
}
DEFINE_ART_MODULE(phot::PhotonVisibilityDump)
