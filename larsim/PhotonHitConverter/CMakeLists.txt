cet_build_plugin(PhotonHitConverter art::module
      LIBRARIES PRIVATE
        larcorealg::Geometry
        larcore::Geometry_Geometry_service
        lardataobj::Simulation
        artg4tk::pluginDetectors_gdml
        messagefacility::MF_MessageLogger
        CLHEP::CLHEP
        ROOT::Geom
)

install_source()
