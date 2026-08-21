#include "G4Color.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4PhysicalConstants.hh"
#include "G4SystemOfUnits.hh"
#include "G4Tubs.hh"
#include "G4Polycone.hh"
#include "G4VisAttributes.hh"

#include "HPGe_60_TUNL_21033.hh"
#include "OptimizePolycone.hh"
#include "Units.hh"

#include "NamedColors.hh" // Enthält Definitionen für gray, cyan, orange, green, brown

void HPGe_60_TUNL_21033::Construct_Detector(G4LogicalVolume *world_logical,
                                            G4ThreeVector global_coordinates) {

  /*********** Materials & NIST ***********/
  G4NistManager *nist = G4NistManager::Instance();
  G4Material *Cu = nist->FindOrBuildMaterial("G4_Cu");
  G4Material *Al = nist->FindOrBuildMaterial("G4_Al");
  G4Material *Ge = nist->FindOrBuildMaterial("G4_Ge");
  G4Material *Be = nist->FindOrBuildMaterial("G4_Be");

  G4Material *MountCup_Material = Al;
  G4Material *EndCap_Material = Al;
  G4Material *EndCap_Window_Material = Be;
  G4Material *ColdFinger_Material = Cu;
  G4Material *Crystal_Material = Ge;
  G4Material *Dewar_Material = Al;
  G4Material *Connection_Material = Al;

  /*********** Dimensions ***********/
  // Kristall & Loch
  const G4double Detector_Radius = 68. * mm / 2.;   
  const G4double Detector_Length = 80. * mm;
  const G4double Detector_End_Radius = 8. * mm; 
  const G4double Hole_Radius = 9.3 * mm / 2.;
  const G4double Hole_Depth = 73.1 * mm;
  const G4double Hole_Bottom_Radius = 8. * mm;

  // Gehäuse (Mount Cup & End Cap)
  const G4double MountCup_Length = 10.5 * inch; 
  const G4double End_Cap_To_Crystal_Gap = 4. * mm; 
  const G4double MountCup_Base = 3.2 * mm;         
  const G4double EndCap_Window = 0.5 * mm;         
  const G4double MountCup_Wall = 0.76 * mm;        
  const G4double EndCap_Wall = 1. * mm;            

  // Kühlfinger
  const G4double ColdFinger_Radius = 4. * mm / 2; 
  const G4double ColdFinger_Length = MountCup_Base + (MountCup_Length - MountCup_Wall - MountCup_Base - Detector_Length) + Hole_Depth - 5. * mm;

  // Verbindung & Dewar
  const G4double Connection_Length = 2. * inch;
  const G4double Connection_Radius = 0.75 * inch; 
  const G4double Dewar_Length = 9. * inch;
  const G4double Dewar_Outer_Radius = 3. * inch;
  const G4double Dewar_Wall_Thickness = 5. * mm; 
  const G4double Dewar_Offset_From_Center = 1. * inch;

  /*********** Orientation Vectors ***********/
  G4ThreeVector e_r = unit_vector_r(theta, phi);
  G4ThreeVector e_theta = unit_vector_theta(theta, phi);
  G4ThreeVector e_phi = unit_vector_phi(theta, phi);

  rotate(theta, phi, intrinsic_rotation_angle);

  /*********** 1. End Cap Window ***********/
  G4double EndCap_Window_Radius = Detector_Radius + MountCup_Wall + End_Cap_To_Crystal_Gap + EndCap_Wall;
  G4Tubs *EndCap_Window_Solid = new G4Tubs(detector_name + "_EndCap_Window_Solid", 0., EndCap_Window_Radius, EndCap_Window / 2., 0., twopi);
  G4LogicalVolume *EndCap_Window_Logical = new G4LogicalVolume(EndCap_Window_Solid, EndCap_Window_Material, detector_name + "_EndCap_Window_Logical");
  EndCap_Window_Logical->SetVisAttributes(new G4VisAttributes(gray));
  
  new G4PVPlacement(rotation_matrix, 
                    global_coordinates + (dist_from_center + 0.5 * EndCap_Window) * e_r,
                    EndCap_Window_Logical, detector_name + "_EndCap_Window", world_logical, false, 0, false);

  /*********** 2. End Cap Wall ***********/
  G4double EndCap_innerRadius = Detector_Radius + MountCup_Wall + End_Cap_To_Crystal_Gap;
  G4double EndCap_outerRadius = EndCap_Window_Radius;
  G4double EndCap_Length = MountCup_Length + End_Cap_To_Crystal_Gap;

  G4Tubs *EndCap_Solid = new G4Tubs(detector_name + "_EndCap_Solid", EndCap_innerRadius, EndCap_outerRadius, EndCap_Length / 2., 0., twopi);
  G4LogicalVolume *EndCap_Logical = new G4LogicalVolume(EndCap_Solid, EndCap_Material, detector_name + "_EndCap_Logical");
  EndCap_Logical->SetVisAttributes(new G4VisAttributes(gray));
  
  new G4PVPlacement(rotation_matrix,
                    global_coordinates + (dist_from_center + EndCap_Window + 0.5 * EndCap_Length) * e_r,
                    EndCap_Logical, detector_name + "_EndCap", world_logical, false, 0, false);

  /*********** 3. Mount Cup Wall ***********/
  G4double MountCup_innerRadius = Detector_Radius;
  G4double MountCup_outerRadius = Detector_Radius + MountCup_Wall;
  G4double MountCup_Wall_Length = MountCup_Length - MountCup_Wall - MountCup_Base;

  G4Tubs *MountCup_Solid = new G4Tubs(detector_name + "_MountCup_Solid", MountCup_innerRadius, MountCup_outerRadius, MountCup_Wall_Length / 2., 0., twopi);
  G4LogicalVolume *MountCup_Logical = new G4LogicalVolume(MountCup_Solid, MountCup_Material, detector_name + "_MountCup_Logical");
  MountCup_Logical->SetVisAttributes(new G4VisAttributes(cyan));
  
  new G4PVPlacement(rotation_matrix,
                    global_coordinates + (dist_from_center + EndCap_Window + End_Cap_To_Crystal_Gap + MountCup_Wall + 0.5 * MountCup_Wall_Length) * e_r,
                    MountCup_Logical, detector_name + "_MountCup_Wall", world_logical, false, 0, false);

  /*********** 4. Mount Cup Base ***********/
  G4Tubs *MountCup_Base_Solid = new G4Tubs(detector_name + "_MountCup_Base_Solid", Hole_Bottom_Radius, MountCup_outerRadius, MountCup_Base / 2., 0., twopi);
  G4LogicalVolume *MountCup_Base_Logical = new G4LogicalVolume(MountCup_Base_Solid, MountCup_Material, detector_name + "_MountCup_Base_Logical");
  MountCup_Base_Logical->SetVisAttributes(new G4VisAttributes(cyan));
  
  new G4PVPlacement(rotation_matrix,
                    global_coordinates + (dist_from_center + EndCap_Window + End_Cap_To_Crystal_Gap + MountCup_Wall - 0.5 * MountCup_Base) * e_r,
                    MountCup_Base_Logical, detector_name + "_MountCupBase", world_logical, false, 0, false);

  /*********** 5. Mount Cup Face ***********/
  G4Tubs *MountCup_Face_Solid = new G4Tubs(detector_name + "_MountCup_Face_Solid", 0., MountCup_outerRadius, MountCup_Wall / 2., 0., twopi);
  G4LogicalVolume *MountCup_Face_Logical = new G4LogicalVolume(MountCup_Face_Solid, MountCup_Material, detector_name + "_MountCup_Face_Logical");
  MountCup_Face_Logical->SetVisAttributes(new G4VisAttributes(cyan));
  
  new G4PVPlacement(rotation_matrix,
                    global_coordinates + (dist_from_center + EndCap_Window + End_Cap_To_Crystal_Gap + 0.5 * MountCup_Wall) * e_r,
                    MountCup_Face_Logical, detector_name + "_MountCup_Face", world_logical, false, 0, false);

  /*********** 6. Cold Finger (Polycone) ***********/
  const G4int nsteps = 500;
  G4double zPlaneTemp[nsteps];
  G4double rInnerTemp[nsteps];
  G4double rOuterTemp[nsteps];
  G4double z;

  for (int i = 0; i < nsteps; i++) {
    z = (double)i / (nsteps - 1) * ColdFinger_Length;
    zPlaneTemp[i] = z;
    rInnerTemp[i] = 0. * mm;

    if (z <= ColdFinger_Length - ColdFinger_Radius) {
      rOuterTemp[i] = ColdFinger_Radius;
    } else if (z <= ColdFinger_Length) {
      rOuterTemp[i] = ColdFinger_Radius * sqrt(1 - pow((z - (ColdFinger_Length - ColdFinger_Radius)) / ColdFinger_Radius, 2));
    } else {
      rOuterTemp[i] = 0. * mm;
    }
  }

  G4double zPlane[nsteps];
  G4double rInner[nsteps];
  G4double rOuter[nsteps];

  OptimizePolycone *opt = new OptimizePolycone();
  G4int nsteps_optimized = opt->Optimize(zPlaneTemp, rInnerTemp, rOuterTemp, zPlane, rInner, rOuter, nsteps, "ColdFinger_Solid");

  G4Polycone *ColdFinger_Solid = new G4Polycone(detector_name + "_ColdFinger_Solid", 0., twopi, nsteps_optimized, zPlane, rInner, rOuter);
  G4LogicalVolume *ColdFinger_Logical = new G4LogicalVolume(ColdFinger_Solid, ColdFinger_Material, detector_name + "_ColdFinger_Logical");
  ColdFinger_Logical->SetVisAttributes(new G4VisAttributes(orange));
  
  new G4PVPlacement(rotation_matrix,
                    global_coordinates + (dist_from_center + EndCap_Window + End_Cap_To_Crystal_Gap + MountCup_Length) * e_r,
                    ColdFinger_Logical, detector_name + "_ColdFinger", world_logical, false, 0, false);

  /*********** 7. HPGe Crystal (Polycone) ***********/
  G4double rInnerActiveTemp[nsteps];
  G4double rOuterActiveTemp[nsteps];
  G4double dead_layer_thickness = dead_layer[0];

  for (int i = 0; i < nsteps; i++) {
    z = (double)i / (nsteps - 1) * Detector_Length;
    zPlaneTemp[i] = z;

    // Inner Hole Profile
    if (z <= Hole_Depth) {
      if (z <= Hole_Depth - Hole_Bottom_Radius) {
        rInnerTemp[i] = Hole_Radius;
      } else {
        rInnerTemp[i] = Hole_Radius * sqrt(1 - pow((z - (Hole_Depth - Hole_Bottom_Radius)) / Hole_Bottom_Radius, 2));
      }
    } else {
      rInnerTemp[i] = 0. * mm;
    }

    // Outer Crystal Profile
    if (z <= Detector_Length - Detector_End_Radius) {
      rOuterTemp[i] = Detector_Radius;
    } else if (z <= Detector_Length) {
      rOuterTemp[i] = Detector_End_Radius * sqrt(1 - pow((z - (Detector_Length - Detector_End_Radius)) / Detector_End_Radius, 2)) + (Detector_Radius - Detector_End_Radius);
    } else {
      rOuterTemp[i] = 0. * mm;
    }

    // Active Core Profile (Totzeitschicht abziehen)
    rInnerActiveTemp[i] = (rInnerTemp[i] > 0.) ? (rInnerTemp[i] + dead_layer_thickness) : 0.;
    rOuterActiveTemp[i] = rOuterTemp[i] - dead_layer_thickness;
    if (rOuterActiveTemp[i] < rInnerActiveTemp[i]) rOuterActiveTemp[i] = rInnerActiveTemp[i];
  }

  // Kristall optimieren und bauen
  nsteps_optimized = opt->Optimize(zPlaneTemp, rInnerTemp, rOuterTemp, zPlane, rInner, rOuter, nsteps, "Crystal_Solid");
  G4Polycone *Crystal_Solid = new G4Polycone(detector_name + "_Crystal_Solid", 0., twopi, nsteps_optimized, zPlane, rInner, rOuter);
  G4LogicalVolume *Crystal_Logical = new G4LogicalVolume(Crystal_Solid, Crystal_Material, detector_name + "_logical");
  Crystal_Logical->SetVisAttributes(new G4VisAttributes(green));

  new G4PVPlacement(rotation_matrix,
                    global_coordinates + (dist_from_center + EndCap_Window + End_Cap_To_Crystal_Gap + MountCup_Wall + Detector_Length) * e_r,
                    Crystal_Logical, detector_name + "_crystal", world_logical, false, 0, false);

  // Aktiven sensitiven Kern optimieren und als Tochtervolumen (ohne Rotation/Offset) einbetten
  G4double zPlaneActive[nsteps];
  G4double rInnerActive[nsteps];
  G4double rOuterActive[nsteps];
  G4int nsteps_active_optimized = opt->Optimize(zPlaneTemp, rInnerActiveTemp, rOuterActiveTemp, zPlaneActive, rInnerActive, rOuterActive, nsteps, "Crystal_Active_Solid");
  
  G4Polycone *Crystal_active_solid = new G4Polycone(detector_name + "_crystal_active_solid", 0., twopi, nsteps_active_optimized, zPlaneActive, rInnerActive, rOuterActive);
  
  sensitive_logical_volumes.push_back(new G4LogicalVolume(Crystal_active_solid, Crystal_Material, detector_name));
  sensitive_logical_volumes[0]->SetVisAttributes(new G4VisAttributes(G4Color::Green()));
  
  new G4PVPlacement(0, G4ThreeVector(), sensitive_logical_volumes[0], detector_name + "_crystal_active", Crystal_Logical, false, 0, false);

  /*********** 8. Cryostat Connection ***********/
  G4Tubs *Connection_Solid = new G4Tubs(detector_name + "_Connection_Solid", 0., Connection_Radius, Connection_Length * 0.5, 0., twopi);
  G4LogicalVolume *Connection_Logical = new G4LogicalVolume(Connection_Solid, Connection_Material, detector_name + "_Connection_Logical");
  Connection_Logical->SetVisAttributes(new G4VisAttributes(grey));
  
  new G4PVPlacement(rotation_matrix,
                    global_coordinates + (dist_from_center + EndCap_Window + End_Cap_To_Crystal_Gap + MountCup_Length + Connection_Length * 0.5) * e_r,
                    Connection_Logical, detector_name + "_Connection", world_logical, false, 0, false);

  /*********** 9. Dewar (Kryostat mit Offset) ***********/
  // Verschiebung des Dewars senkrecht zur Detektorachse über e_theta abbilden
  G4ThreeVector dewar_transverse_offset = Dewar_Offset_From_Center * e_theta;

  // Dewar Deckel vorne
  G4Tubs *Dewar_Lid_Solid = new G4Tubs(detector_name + "_Dewar_Lid_Solid", 0, Dewar_Outer_Radius, Dewar_Wall_Thickness * 0.5, 0., twopi);
  G4LogicalVolume *Dewar_Lid_Logical = new G4LogicalVolume(Dewar_Lid_Solid, Dewar_Material, detector_name + "_Dewar_Lid_Logical");
  Dewar_Lid_Logical->SetVisAttributes(new G4VisAttributes(brown));

  new G4PVPlacement(rotation_matrix,
                    global_coordinates + (dist_from_center + EndCap_Window + End_Cap_To_Crystal_Gap + MountCup_Length + Connection_Length + Dewar_Wall_Thickness * 0.5) * e_r + dewar_transverse_offset,
                    Dewar_Lid_Logical, detector_name + "_Dewar_Lid_1", world_logical, false, 0, false);
  
  // Dewar Außenwand
  G4Tubs *Dewar_Wall_Solid = new G4Tubs(detector_name + "_Dewar_Wall_Solid", Dewar_Outer_Radius - Dewar_Wall_Thickness, Dewar_Outer_Radius, (Dewar_Length - 2. * Dewar_Wall_Thickness) * 0.5, 0., twopi);
  G4LogicalVolume *Dewar_Wall_Logical = new G4LogicalVolume(Dewar_Wall_Solid, Dewar_Material, detector_name + "_Dewar_Wall_Logical");
  Dewar_Wall_Logical->SetVisAttributes(new G4VisAttributes(brown));

  new G4PVPlacement(rotation_matrix,
                    global_coordinates + (dist_from_center + EndCap_Window + End_Cap_To_Crystal_Gap + MountCup_Length + Connection_Length + Dewar_Length * 0.5) * e_r + dewar_transverse_offset,
                    Dewar_Wall_Logical, detector_name + "_Dewar_Wall", world_logical, false, 0, false);

  // Dewar Deckel hinten
  new G4PVPlacement(rotation_matrix,
                    global_coordinates + (dist_from_center + EndCap_Window + End_Cap_To_Crystal_Gap + MountCup_Length + Connection_Length + Dewar_Length - Dewar_Wall_Thickness * 0.5) * e_r + dewar_transverse_offset,
                    Dewar_Lid_Logical, detector_name + "_Dewar_Lid_2", world_logical, false, 0, false);

  delete opt; // Speicherbereinigung für den OptimizePolycone-Pointer
}

void HPGe_60_TUNL_21033::Construct_Filter_Case(G4LogicalVolume *world_logical,
                                               G4ThreeVector global_coordinates,
                                               double filter_dist_from_center) {
  G4NistManager *nist = G4NistManager::Instance();
  const G4ThreeVector e_r = unit_vector_r(theta, phi);

  const double filter_case_inner_radius = 0.5 * 140.0 * mm; // Erhöht, damit die Endcap reinpasst
  const double filter_case_wall_thickness = 4. * mm;
  const double filter_case_length = 38. * mm;
  const double filter_case_front_inner_radius = 0.5 * 136. * mm;
  const double filter_case_front_length = 3. * mm;

  G4Tubs *filter_case_front_solid = new G4Tubs(detector_name + "_filter_case_front_solid", filter_case_front_inner_radius, filter_case_inner_radius + filter_case_wall_thickness, filter_case_front_length * 0.5, 0., twopi);
  G4LogicalVolume *filter_case_front_logical = new G4LogicalVolume(filter_case_front_solid, nist->FindOrBuildMaterial("G4_PLEXIGLASS"), detector_name + "_filter_case_front_logical");
  filter_case_front_logical->SetVisAttributes(new G4VisAttributes(G4Color::Blue()));
  
  new G4PVPlacement(rotation_matrix, global_coordinates + (filter_dist_from_center - 0.5 * filter_case_front_length) * e_r, filter_case_front_logical, detector_name + "_filter_case_front", world_logical, 0, 0, false);

  G4Tubs *filter_case_solid = new G4Tubs(detector_name + "_filter_case_solid", filter_case_inner_radius, filter_case_inner_radius + filter_case_wall_thickness, (filter_case_length - filter_case_front_length) * 0.5, 0., twopi);
  G4LogicalVolume *filter_case_logical = new G4LogicalVolume(filter_case_solid, nist->FindOrBuildMaterial("G4_PLEXIGLASS"), detector_name + "_filter_case_logical");
  filter_case_logical->SetVisAttributes(new G4VisAttributes(G4Color::Blue()));
  
  new G4PVPlacement(rotation_matrix, global_coordinates + (filter_dist_from_center + 0.5 * (filter_case_length - filter_case_front_length)) * e_r, filter_case_logical, detector_name + "_filter_case", world_logical, 0, 0, false);
}

G4VSolid *HPGe_60_TUNL_21033::Filter_Shape(const string name,
                                           const Filter &filter) const {
  return new G4Tubs(name, 0., filter.radius, filter.thickness * 0.5, 0., twopi);
}