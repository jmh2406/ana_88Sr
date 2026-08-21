#    This file is part of nutr.
#
#    nutr is free software: you can redistribute it and/or modify
#    it under the terms of the GNU General Public License as published by
#    the Free Software Foundation, either version 3 of the License, or
#    (at your option) any later version.
#
#    nutr is distributed in the hope that it will be useful,
#    but WITHOUT ANY WARRANTY; without even the implied warranty of
#    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#    GNU General Public License for more details.
#
#    You should have received a copy of the GNU General Public License
#    along with nutr.  If not, see <https://www.gnu.org/licenses/>.
#
#    Copyright (C) 2020-2022 Udo Friman-Gayer and Oliver Papst


set(COAXIAL_B4
    "HPGe_ANL_41203"
    CACHE STRING "Detector at position B4")
set_property(CACHE COAXIAL_B4 PROPERTY STRINGS "HPGe_ANL_41203"
                                       "HPGe_ANL_31670")
set(COAXIAL_B4_DEWAR
    "${COAXIAL_B4}_Dewar"
    CACHE STRING "Dewar of detector B4")
option(USE_TARGET "Place the target at the target position" ON)
configure_file(
  "${CMAKE_CURRENT_LIST_DIR}/DetectorConstructionConfig.hh.in"
  "${PROJECT_BINARY_DIR}/src/geometry/clover_array/2022-10-18_to_2022-11-25/DetectorConstructionConfig.hh"
)


add_library(detectorConstruction_2022-10-18_to_2022-11-25 DetectorConstruction.cc)
target_include_directories(detectorConstruction_2022-10-18_to_2022-11-25 PUBLIC ${PROJECT_SOURCE_DIR}/include/detectors ${PROJECT_SOURCE_DIR}/include/geometry ${PROJECT_SOURCE_DIR}/include/geometry/clover_array/2022-10-18_to_2022-11-25 ${PROJECT_SOURCE_DIR}/include/geometry/clover_array/array ${PROJECT_SOURCE_DIR}/include/sensitive_detector/${SENSITIVE_DETECTOR_DIR} ${PROJECT_BINARY_DIR}/src/geometry/clover_array/2022-10-18_to_2022-11-25)
target_link_libraries(detectorConstruction_2022-10-18_to_2022-11-25 beamPipe beamPipe_GV cebr3_2x2 collimatorRoom gamma_vault mechanical nDetectorConstruction hpgeCoaxial hpgeClover hpgeTUNL labr3ce_3x3 leadShieldingUTR_2022-01-21_to_2022-03-07 molly SensitiveDetector zero_degree_mechanical targetSrCO targetSrCO_GV)

file(MAKE_DIRECTORY ${PROJECT_BINARY_DIR}/2022-10-18_to_2022-11-25)
add_executable(gps_2022-10-18_to_2022-11-25 ${PROJECT_SOURCE_DIR}/src/fundamentals/nutr.cc)
set_target_properties(gps_2022-10-18_to_2022-11-25 PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/2022-10-18_to_2022-11-25)
target_include_directories(gps_2022-10-18_to_2022-11-25 PUBLIC ${PROJECT_SOURCE_DIR}/include/fundamentals ${PROJECT_SOURCE_DIR}/include/geometry ${PROJECT_SOURCE_DIR}/include/physics)
target_link_libraries(gps_2022-10-18_to_2022-11-25 actionInitialization_2022-10-18_to_2022-11-25 ${Boost_LIBRARIES} detectorConstruction_2022-10-18_to_2022-11-25 physics ${Geant4_LIBRARIES})

add_executable(angcorr_2022-10-18_to_2022-11-25 ${PROJECT_SOURCE_DIR}/src/fundamentals/nutr.cc)
set_target_properties(angcorr_2022-10-18_to_2022-11-25 PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/2022-10-18_to_2022-11-25)
target_include_directories(angcorr_2022-10-18_to_2022-11-25 PUBLIC ${PROJECT_SOURCE_DIR}/include/fundamentals ${PROJECT_SOURCE_DIR}/include/geometry ${PROJECT_SOURCE_DIR}/include/physics)
target_link_libraries(angcorr_2022-10-18_to_2022-11-25 actionInitialization_2022-10-18_to_2022-11-25_angcorr ${Boost_LIBRARIES} detectorConstruction_2022-10-18_to_2022-11-25 physics ${Geant4_LIBRARIES})
