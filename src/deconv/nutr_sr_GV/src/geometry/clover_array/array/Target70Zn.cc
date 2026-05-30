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

    Copyright (C) 2021 Oliver Papst
*/

#include "G4Box.hh"
#include "G4Colour.hh"
#include "G4Isotope.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4PhysicalConstants.hh"
#include "G4SubtractionSolid.hh"
#include "G4SystemOfUnits.hh"
#include "G4Tubs.hh"
#include "G4VisAttributes.hh"

#include "Target70Zn.hh"

void Target70Zn::Construct(const G4ThreeVector global_coordinates) {

  auto darkgray = G4Colour(0.2, 0.2, 0.2);
  auto lightgray = G4Colour(0.6, 0.6, 0.6, 0.5);
  auto doublelightgray = G4Colour(0.6, 0.6, 0.6, 0.75);

  G4NistManager *nist = G4NistManager::Instance();
  auto *material_pe = nist->FindOrBuildMaterial("G4_POLYETHYLENE");

  auto radius_70Zn = 0.5 * diameter_70Zn;
  auto thickness_pe = (0.5 * mass_pe / density_pe) / (side_pe * side_pe);
  auto thickness_70Zn = thickness_tot - 2 * thickness_pe;
  auto mass_pe_disc =
      pi * radius_70Zn * radius_70Zn * thickness_pe * density_pe;
  auto volume_pe_shell = 2 * pi * radius_70Zn * thickness_pe * thickness_70Zn;
  auto mass_pe_shell = volume_pe_shell * density_pe;
  auto mass_pe_squarehole = mass_pe - 2 * mass_pe_disc - mass_pe_shell;
  auto radius_pe_hole = radius_70Zn + thickness_pe;
  auto area_pe_squarehole =
      side_pe * side_pe - pi * radius_pe_hole * radius_pe_hole;
  auto thickness_pe_squarehole =
      mass_pe_squarehole / density_pe / area_pe_squarehole;
  auto radius_pe_disc = radius_70Zn + thickness_pe;
  auto area_pe_disc = pi * radius_pe_disc * radius_pe_disc;
  auto thickness_pe_disc = mass_pe_disc / density_pe / area_pe_disc;

  G4Isotope *Zn70 = new G4Isotope("70Zn", 30, 70);
  G4Isotope *Zn68 = new G4Isotope("68Zn", 30, 68);
  G4Isotope *Zn67 = new G4Isotope("67Zn", 30, 67);
  G4Isotope *Zn66 = new G4Isotope("66Zn", 30, 66);
  G4Isotope *Zn64 = new G4Isotope("64Zn", 30, 64);


  G4Element *enriched_70Zn = new G4Element("enriched 70Zn", "70Zn_tuda", 5);
  enriched_70Zn->AddIsotope(Zn70, 0.975);
  enriched_70Zn->AddIsotope(Zn68, 0.022);
  enriched_70Zn->AddIsotope(Zn67, 0.001);
  enriched_70Zn->AddIsotope(Zn66, 0.001);
  enriched_70Zn->AddIsotope(Zn64, 0.001);


  auto density_70Zn = mass_70Zn / (radius_70Zn * radius_70Zn * pi);
  auto *material_70Zn = new G4Material("mat_70Zn", density_70Zn, 1);
  material_70Zn->AddElement(enriched_70Zn, 1);

  auto *target_70Zn_solid = new G4Tubs("target_70Zn_solid", 0., radius_70Zn,
                                       0.5 * thickness_70Zn, 0., 2. * pi);

  auto *target_pe_top_solid =
      new G4Tubs("target_pe_top_solid", 0., radius_pe_disc,
                 0.5 * thickness_pe_disc, 0., 2. * pi);
  auto *target_pe_bottom_solid =
      new G4Tubs("target_pe_bottom_solid", 0., radius_pe_disc,
                 0.5 * thickness_pe_disc, 0., 2. * pi);
  auto *target_pe_square_solid =
      new G4Box("target_pe_square", 0.5 * side_pe, 0.5 * side_pe,
                0.5 * thickness_pe_squarehole);
  auto *target_pe_hole_solid = new G4Tubs("target_pe_hole", 0., radius_pe_hole,
                                          thickness_pe_squarehole, 0., 2. * pi);
  auto *target_pe_squarehole_solid = new G4SubtractionSolid(
      "target_pe_squarehole", target_pe_square_solid, target_pe_hole_solid);
  auto *target_pe_shell_solid =
      new G4Tubs("target_pe_shell", radius_70Zn, radius_pe_hole,
                 0.5 * thickness_70Zn, 0., 2. * pi);

  auto *target_70Zn_logical = new G4LogicalVolume(
      target_70Zn_solid, material_70Zn, "target_70Zn_logical");
  target_70Zn_logical->SetVisAttributes(darkgray);

  auto *target_pe_top_logical = new G4LogicalVolume(
      target_pe_top_solid, material_pe, "target_pe_top_logical");
  target_pe_top_logical->SetVisAttributes(lightgray);
  auto *target_pe_bottom_logical = new G4LogicalVolume(
      target_pe_bottom_solid, material_pe, "target_pe_bottom_logical");
  target_pe_bottom_logical->SetVisAttributes(lightgray);
  auto *target_pe_squarehole_logical = new G4LogicalVolume(
      target_pe_squarehole_solid, material_pe, "target_pe_squarehole_logical");
  target_pe_squarehole_logical->SetVisAttributes(doublelightgray);
  auto *target_pe_shell_logical = new G4LogicalVolume(
      target_pe_shell_solid, material_pe, "target_pe_shell_logical");
  target_pe_shell_logical->SetVisAttributes(lightgray);

  auto *target_70Zn_physical =
      new G4PVPlacement(0, global_coordinates, target_70Zn_logical,
                        "target_70Zn", world_logical, false, 0, false);
  new G4PVPlacement(0, global_coordinates, target_pe_shell_logical,
                    "target_pe_shell", world_logical, false, 0, false);
  new G4PVPlacement(0, global_coordinates, target_pe_squarehole_logical,
                    "target_pe_squarehole", world_logical, false, 0, false);
  new G4PVPlacement(
      0,
      global_coordinates +
          G4ThreeVector(0., 0., 0.5 * (thickness_70Zn + thickness_pe_disc)),
      target_pe_top_logical, "target_pe_top", world_logical, false, 0, false);
  new G4PVPlacement(
      0,
      global_coordinates +
          G4ThreeVector(0., 0., -0.5 * (thickness_70Zn + thickness_pe_disc)),
      target_pe_bottom_logical, "target_pe_bottom", world_logical, false, 0,
      false);

  source_volume = std::make_shared<SourceVolumeTubs>(target_70Zn_solid, target_70Zn_physical, 1.);
}
