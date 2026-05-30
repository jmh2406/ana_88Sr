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
#include "CeBr3_2x2.hh"
#include "LaBr3Ce_3x3.hh"
#include "CollimatorRoom.hh"
#include "Filters.hh"
#include "GammaVault.hh"
#include "HPGe_Clover.hh"
#include "HPGe_Coaxial.hh"
#include "HPGe_Collection.hh"
#include "LeadShieldingUTR_2022-01-21_to_2022-03-07.hh"
#include "MOLLY.hh"
#include "Mechanical.hh"
#include "ZeroDegreeMechanical.hh"
#include "Target70Zn.hh" 

#include "DetectorConstructionConfig.hh"

constexpr double cu_clover = 0.98 * mm;
constexpr double cu_labr = 1.03 * mm;

constexpr double pb5 = (2.5 + 1.13 + 0.93 + 2.54 + 1.12 + 1.12 + 2.56) * mm;
constexpr double pb7 = (2.54 + 2.54 + 2.54 + 2.54 + 0.92 + 1.11 + 1.12) * mm;
constexpr double pbB1 = 2.54 * mm;
constexpr double pbB2 = 2.54 * mm + 2.54 * mm;
constexpr double pbB3 = 2.54 * mm + 1.11 * mm;
constexpr double pbB4 = 2.54 * mm + 2.54 * mm;
constexpr double pbB5 = 2.58 * mm;

constexpr double pbl1 = 1.08 * mm;
constexpr double pbl3 = 0.98 * mm;



vector<Detector *> detectors = {
    new HPGe_Clover("clover_1", HPGe_Clover_Collection::HPGe_Clover_Yale,
                    90. * deg, 0. * deg, 13 * cm,
                    {{{"G4_Cu", cu_clover}, {"G4_Pb", pb5}}, true}, {}, 0.5 * pi),
    new HPGe_Clover("clover_3", HPGe_Clover_Collection::HPGe_Clover_Yale,
                    90. * deg, 90. * deg, 13 * cm,
                    {{{"G4_Cu", cu_clover}, {"G4_Pb", pb7}}, true}, {}, 0.5 * pi),
    new HPGe_Clover("clover_B2", HPGe_Clover_Collection::HPGe_Clover_Yale,
                    125.16 * deg, 45. * deg, 12 * cm,
                    {{{"G4_Cu", cu_clover}, {"G4_Pb", pbB2}}, true}, {}, 0.5 * pi),
    new HPGe_Clover("clover_B4", HPGe_Clover_Collection::HPGe_Clover_Yale,
                    135. * deg, 135. * deg, 10.5 * cm,
                    {{{"G4_Cu", cu_clover}, {"G4_Pb", pbB4}}, true}, {}, 0.5 * pi),


    new LaBr3Ce_3x3("L5", 90 * deg, 180 * deg, 5 * cm, 
		    {{{"G4_Cu", cu_labr}, {"G4_Pb", pbl1}}, true}),
    new LaBr3Ce_3x3("L7", 90 * deg, 270 * deg, 7.5 * cm, 
            {{{"G4_Cu", cu_labr}, {"G4_Pb", pbl3}}, true}),

    new LaBr3Ce_3x3("LBI", 135 * deg, 218 * deg, 8 * cm, 
		    {{{"G4_Cu", cu_labr}, {"G4_Pb", pbl1}}, true}),
    new LaBr3Ce_3x3("LBM", 135 * deg, 321 * deg, 8 * cm, 
                    {{{"G4_Cu", cu_labr}, {"G4_Pb", pbl3}}, true}),

    new CeBr3_2x2("cebr_C", 90. * deg, 45 * deg, 7.5 * cm,
                  {{{"G4_Cu", cu_cebr_thick}}, true}),
    new CeBr3_2x2("cebr_G", 90. * deg, 135 * deg, 7.5 * cm,
                  {{{"G4_Cu", cu_cebr_thick}}, true}),
    new CeBr3_2x2("cebr_O", 90. * deg, 315 * deg, 7.5 * cm,
                  {{{"G4_Cu", cu_cebr_thick}}, true}),
    new CeBr3_2x2("cebr_BD", 135. * deg, 38.5 * deg, 7.5 * cm,
                  {{{"G4_Cu", cu_cebr_thick}}, true}),
	
/*

    new CeBr3_2x2("cebr_B", 90. * deg, 27.5 * deg, 8.00 * inch,
                  {{{"G4_Cu", cu_cebr_thick}}, true}),
    new CeBr3_2x2("cebr_C", 90. * deg, 45. * deg, 8.00 * inch,
                  {{{"G4_Cu", cu_cebr_thick}}, true}),
    new CeBr3_2x2("cebr_D", 90. * deg, 62.5 * deg, 8.00 * inch,
                  {{{"G4_Cu", cu_cebr_thick}}, true}),
    new CeBr3_2x2("cebr_F", 90. * deg, 117.5 * deg, 8.00 * inch,
                  {{{"G4_Cu", cu_cebr_thick}}, true}),
    new CeBr3_2x2("cebr_G", 90. * deg, 135. * deg, 8.00 * inch,
                  {{{"G4_Cu", cu_cebr_thick}}, true}),
    new CeBr3_2x2("cebr_H", 90. * deg, 152.5 * deg, 8.00 * inch,
                  {{{"G4_Cu", cu_cebr_thick}}, true}),
    new CeBr3_2x2("cebr_K", 90. * deg, 225. * deg, 8.00 * inch,
                  {{{"G4_Cu", cu_cebr_thick}}, true}),
    new CeBr3_2x2("cebr_O", 90. * deg, 315. * deg, 8.00 * inch,
                  {{{"G4_Cu", cu_cebr_thick}}, true}),
    new CeBr3_2x2("cebr_BB", 135. * deg, 3. / 28. * 360. * deg, 8.00 * inch,
                  {{{"G4_Cu", cu_cebr_thick}}, true}),
    new CeBr3_2x2("cebr_BI", 135. * deg, 17. / 28. * 360. * deg, 8.00 * inch,
                  {{{"G4_Cu", cu_cebr_thick}}, true}),
    new CeBr3_2x2("cebrBK", 135. * deg, 21. / 28. * 360. * deg, 8.00 * inch,
                  {{{"G4_Cu", cu_cebr_thick}}, true}),
    new CeBr3_2x2("cebr_BM", 135. * deg, 25. / 28. * 360. * deg, 8.00 * inch,
                  {{{"G4_Cu", cu_cebr_thick}}, true}),
*/

    new HPGe_Coaxial("zero_degree",
                     HPGe_Coaxial_Collection::HPGe_120_TUNL_40383,
                     HPGe_Coaxial_Dewar_Properties(), 0. * deg, 0. * deg,
                     ZeroDegreeMechanical::zero_degree_to_target),
    new MOLLY(0. * deg, 0. * deg, 11. * m)};

G4VPhysicalVolume *DetectorConstruction::Construct() {

  ConstructBoxWorld(2. * m, 2. * m, 12.0 * m);

  CollimatorRoom(world_logical).Construct({});
  BeamPipe(world_logical).Construct({});
  BeamPipe(world_logical).Construct(G4ThreeVector(0 * cm, 0 * cm, 10 * m));

  LeadShieldingUTR(world_logical).Construct({});
  Mechanical(world_logical).Construct({});
//   ZeroDegreeMechanical(world_logical)
//       .Construct(G4ThreeVector(zero_degree_x, zero_degree_y, 0.));
  GammaVault(world_logical).Construct({});

  for (size_t n_detector = 0; n_detector < detectors.size() - 1; ++n_detector) {
      if (n_detector == detectors.size() -4) {  // L1
          detectors[n_detector]->Construct(world_logical, G4ThreeVector(0. * cm, 0.* cm, 0. * cm));
      }
      else if (n_detector == detectors.size() -3) {  // L3
          detectors[n_detector]->Construct(world_logical, G4ThreeVector(0. *cm, 0., 0. * cm));
      }
      else if (n_detector == detectors.size() - 2) {
          detectors[n_detector]->Construct(world_logical, G4ThreeVector(0. * cm, 2.3 * cm, 0* cm));
      }
      else {  // Alle anderen Detektoren
          detectors[n_detector]->Construct(world_logical, {});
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
    auto target = Target70Zn(world_logical);
    target.Construct({});
    source_volumes.push_back(target.get_source_volume());
  }

  return world_phys;
}
