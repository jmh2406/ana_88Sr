/*
    This file is part of nutr.

    nutr is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    nutr is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with nutr.  If not, see <https://www.gnu.org/licenses/>.

        Copyright (C) 2020-2022 Udo Friman-Gayer and Oliver Papst
*/

#include <memory>
#include <vector>

#include "G4PhysicalConstants.hh"
#include "G4SystemOfUnits.hh"

#include "DetectorConstruction.hh"

#include "BeamPipe.hh"
#include "BeamPipe_GV.hh"
#include "CeBr3_2x2.hh"
#include "LaBr3Ce_3x3.hh"
#include "CollimatorRoom.hh"
#include "Filters.hh"
#include "GammaVault.hh"
#include "HPGe_Clover.hh"
#include "HPGe_60_TUNL_21033.hh"
#include "Germanium1_TUD.hh"
#include "Germanium2_TUD.hh"
#include "LaBr_TUD.hh"
#include "HPGe_Coaxial.hh"
#include "HPGe_Collection.hh"
#include "LeadShieldingUTR_2022-01-21_to_2022-03-07.hh"
#include "MOLLY.hh"
#include "Mechanical.hh"
#include "ZeroDegreeMechanical.hh"
#include "TargetSrCO.hh" 

#include "DetectorConstructionConfig.hh"

constexpr double cu_thin = 0.98 * mm;
constexpr double cu_thick = 2 * mm;

constexpr double pb = 2.5 * mm;
constexpr double doublepb = 5 * mm;



vector<Detector *> detectors = {
    new HPGe_Clover("clover_1", HPGe_Clover_Collection::HPGe_Clover_Yale,
                    90. * deg, 0. * deg, 13 * cm,
                    {{{"G4_Cu", cu_thin}, {"G4_Pb", doublepb}}, true}, {}, 0.5 * pi),
    new HPGe_Clover("clover_3", HPGe_Clover_Collection::HPGe_Clover_Yale,
                    90. * deg, 90. * deg, 13 * cm,
                    {{{"G4_Cu", cu_thin}, {"G4_Pb", doublepb}}, true}, {}, 0.5 * pi),
    new HPGe_Clover("clover_B2", HPGe_Clover_Collection::HPGe_Clover_Yale,
                    125.16 * deg, 45. * deg, 12 * cm,
                    {{{"G4_Cu", cu_thin}, {"G4_Pb", pb}}, true}, {}, 0.5 * pi),
    new HPGe_Clover("clover_B4", HPGe_Clover_Collection::HPGe_Clover_Yale,
                    135. * deg, 135. * deg, 10.5 * cm,
                    {{{"G4_Cu", cu_thin}, {"G4_Pb", pb}}, true}, {}, 0.5 * pi),


    new LaBr3Ce_3x3("L5", 90 * deg, 180 * deg, 5 * cm, 
		    {{{"G4_Cu", cu_thin}}, true}),
    new LaBr3Ce_3x3("L7", 90 * deg, 270 * deg, 7.5 * cm, 
            {{{"G4_Cu", cu_thin}}, true}),

    new LaBr3Ce_3x3("LBI", 135 * deg, 218 * deg, 8 * cm, 
		    {{{"G4_Cu", cu_thin}}, true}),
    new LaBr3Ce_3x3("LBM", 135 * deg, 321 * deg, 8 * cm, 
                    {{{"G4_Cu", cu_thin}}, true}),

    new CeBr3_2x2("cebr_C", 90. * deg, 45 * deg, 7.5 * cm,
                  {{{"G4_Cu", cu_thin}}, true}),
    new CeBr3_2x2("cebr_G", 90. * deg, 135 * deg, 7.5 * cm,
                  {{{"G4_Cu", cu_thin}}, true}),
    new CeBr3_2x2("cebr_O", 90. * deg, 315 * deg, 7.5 * cm,
                  {{{"G4_Cu", cu_thin}}, true}),
    new CeBr3_2x2("cebr_BD", 135. * deg, 38.5 * deg, 7.5 * cm,
                  {{{"G4_Cu", cu_thin}}, true}),
	
    // actually determined around 9 cm by photogrammetry for g1 and g3 but asymmetry doesnt fit

    new HPGe_60_TUNL_21033("clover_G1", 90. * deg, 0. * deg, 9 * cm,
                            {{{"G4_Cu", cu_thick}, {"G4_Pb", pb}}, true}),
    new HPGe_60_TUNL_21033("clover_G3", 90. * deg, 90. * deg, 8 * cm,
                            {{{"G4_Cu", cu_thick}, {"G4_Pb", pb}}, true}),
    new HPGe_60_TUNL_21033("clover_GB2", 125.16 * deg, 45. * deg, 12.5 * cm,
                            {{{"G4_Cu", cu_thick}, {"G4_Pb", pb}}, true}),  
    new HPGe_60_TUNL_21033("clover_GB4", 135. * deg, 135. * deg, 11 * cm,
                            {{{"G4_Cu", cu_thick}, {"G4_Pb", pb}}, true}),

    new LaBr3Ce_3x3("GL5", 90 * deg, 180 * deg, 7.5 * cm, 
        {{{"G4_Cu", cu_thick}}, true}),
    new LaBr3Ce_3x3("GL7", 90 * deg, 270 * deg, 7.5 * cm, 
            {{{"G4_Cu", cu_thick}}, true}),
    new LaBr3Ce_3x3("GBL6", 135 * deg, 180 * deg, 12.5 * cm, 
        {{{"G4_Cu", cu_thick}}, true}),
    new LaBr3Ce_3x3("GBL8", 135 * deg, 270 * deg, 12.5 * cm, 
            {{{"G4_Cu", cu_thick}}, true}),
    // Korrigiert: Ehemals doppeltes GB6 aufgeteilt in GLB6 und GLB8 (Winkel ggf. noch anpassen!)
    // new Germanium1_TUD("GLB6", 135. * deg, 225. * deg, 8 * cm,
    //               {{{"G4_Cu", cu_thick}}, true}),
    // new Germanium1_TUD("GLB8", 135. * deg, 315. * deg, 8 * cm,
    //               {{{"G4_Cu", cu_thick}}, true}),

    new CeBr3_2x2("cebr_G2", 90. * deg, 45 * deg, 10 * cm,
                  {{{"G4_Cu", cu_thick}}, true}),
    new CeBr3_2x2("cebr_G4", 90. * deg, 135 * deg, 12 * cm,
                  {{{"G4_Cu", cu_thick}}, true}),
    new CeBr3_2x2("cebr_G8", 90. * deg, 315 * deg, 9 * cm,
                  {{{"G4_Cu", cu_thick}}, true}),

    // new HPGe_Coaxial("zero_degree",
    //                  HPGe_Coaxial_Collection::HPGe_120_TUNL_40383,
    //                  HPGe_Coaxial_Dewar_Properties(), 0. * deg, 0. * deg,
    //                  ZeroDegreeMechanical::zero_degree_to_target),
    // new MOLLY(0. * deg, 0. * deg, 3. * m)};
};

G4VPhysicalVolume *DetectorConstruction::Construct() {

  ConstructBoxWorld(2. * m, 2. * m, 15.0 * m);

  CollimatorRoom(world_logical).Construct(G4ThreeVector(0. * mm, 0. * mm, -8. * m));
  BeamPipe(world_logical).Construct(G4ThreeVector(0. * mm, 0. * mm, 0. * m));
  BeamPipe_GV(world_logical).Construct(G4ThreeVector(0. * mm, 0. * mm, -8. * m));

  LeadShieldingUTR(world_logical).Construct(G4ThreeVector(0. * mm, 0. * mm, -8. * m));
  Mechanical(world_logical).Construct(G4ThreeVector(0. * mm, 0. * mm, -8. * m));
//   ZeroDegreeMechanical(world_logical)
//       .Construct(G4ThreeVector(zero_degree_x, zero_degree_y, 0.));
  GammaVault(world_logical).Construct(G4ThreeVector(0. * mm, 0. * mm, -8. * m));

  for (size_t n_detector = 0; n_detector < detectors.size() - 1; ++n_detector) {
    if (n_detector == detectors.size() - 2) {
          detectors[n_detector]->Construct(world_logical, G4ThreeVector(0. * cm, 2.3 * cm, -8. * m));
      }
      // Detektoren 12 bis 22 sind genau die unter deinem Kommentar!
      else if (n_detector == 12) {
          detectors[n_detector]->Construct(world_logical, G4ThreeVector(0 * cm, 0 * cm, 2 * cm));
      }
      else if (n_detector == 13) {
          detectors[n_detector]->Construct(world_logical, G4ThreeVector(0 * cm, 0 * cm, 3 * cm));
      }
      else if (n_detector == 14) {
          detectors[n_detector]->Construct(world_logical, G4ThreeVector(0 * cm, 0 * cm, 0 * cm));
      }
      else if (n_detector == 15) {
          detectors[n_detector]->Construct(world_logical, G4ThreeVector(0 * cm, 0 * cm, 0 * cm));
      }
      else if (n_detector == 16) {
          detectors[n_detector]->Construct(world_logical, G4ThreeVector(0 * cm, 0 * cm, 2 * cm));
      }
      else if (n_detector == 17) {
          detectors[n_detector]->Construct(world_logical, G4ThreeVector(0 * cm, 0 * cm, 0 * cm));
      }
      else if (n_detector >= 18 && n_detector <= 20) {
          detectors[n_detector]->Construct(world_logical, G4ThreeVector(0 * cm, 0 * cm, 0 * m));
      }
      // Die ersten 12 Detektoren (0 bis 11) bleiben unverändert
      else {  
          detectors[n_detector]->Construct(world_logical, G4ThreeVector(0. * mm, 0. * mm, -8. * m));
      } 
      // Registrierung der sensitiven Volumen für jeden Detektor
      RegisterSensitiveLogicalVolumes(detectors[n_detector]->get_sensitive_logical_volumes());
  }
    // detectors[detectors.size() - 2]->Construct(
    //   world_logical, G4ThreeVector(zero_degree_x, zero_degree_y, 0.));
//   RegisterSensitiveLogicalVolumes(
//       detectors[detectors.size() - 2]->get_sensitive_logical_volumes());
  detectors[detectors.size() - 1]->Construct(world_logical,
                                             G4ThreeVector(molly_x, 0., 0.));
  RegisterSensitiveLogicalVolumes(
      detectors[detectors.size() - 1]->get_sensitive_logical_volumes());

  if constexpr (detector_construction_config.use_target) {
    auto target = TargetSrCO(world_logical);
    target.Construct({});
    source_volumes.push_back(target.get_source_volume());
  }

  return world_phys;
}
