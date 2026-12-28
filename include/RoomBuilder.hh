#pragma once
// RoomBuilder: the EAR2 hall and the services around the set-up from nTof_x17/ear2_room (holistic3/room 2026-12-27).
// Reads the table of export_room.py and places every part into the world volume.  Overlaps are solved here: a part inside another becomes its
// daughter, otherwise the larger one is cut by the smaller one; the MX17_Full_Geant set-up always wins; vacuum is always the one that is cut.
#include "SimConfig.hh"
#include <map>
#include <string>
class G4LogicalVolume;
namespace room {
void Build(G4LogicalVolume* world, const SimConfig& cfg);
const std::map<std::string, std::string>& Tags();       // logical volume name (without #segment) -> tag; "setup" for the rest
}
