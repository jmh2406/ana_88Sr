#pragma once

#include "Detector.hh"

/**
 * \brief Class for the full HPGe_60_TUNL_21033 Germanium detector with cold finger and dewar.
 */
class HPGe_60_TUNL_21033 : public Detector {
public:
  HPGe_60_TUNL_21033(const string _name, const double _theta, const double _phi,
                     const double _dist_from_center,
                     const FilterConfiguration _filter_configuration = {{}},
                     const vector<Filter> _wraps = {},
                     const double _intrinsic_rotation_angle = 0.,
                     vector<double> _dead_layer = {0.0 * mm})
      : Detector(_name, _theta, _phi, _dist_from_center, _filter_configuration,
                 _wraps, _intrinsic_rotation_angle, _dead_layer,
                 101.6 * mm){}; // Maximaler Außenradius (Dewar + Offset)

  void Construct_Detector(G4LogicalVolume *world_logical,
                          G4ThreeVector global_coordinates) override final;
  
  void Construct_Filter_Case(G4LogicalVolume *world_logical,
                             G4ThreeVector global_coordinates,
                             double filter_dist_from_center) override final;
  
  G4VSolid *Filter_Shape(const string name,
                         const Filter &filter) const override final;
};