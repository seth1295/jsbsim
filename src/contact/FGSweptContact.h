// SPDX-License-Identifier: LGPL-2.1-or-later
#pragma once
#include "../JSBSim_API.h"
#include <array>
#include <limits>
#include <vector>

namespace JSBSim {
class FGFDMExec;
namespace SweptContact {
using Vec = std::array<double, 3>;
using Face = std::array<unsigned, 3>;
struct Hull { std::vector<Vec> vertices; std::vector<Face> faces; };
struct Triangle { Vec a, b, c; };
// NED metres, positive down; basis columns map body FRD to NED.
// Angular sweep is a world-axis rotation vector in radians over the step.
struct Motion {
  Vec origin{}, displacement{}, angularSweep{};
  std::array<Vec,3> basis{{{1,0,0},{0,1,0},{0,0,1}}};
};
struct Hit {
  double t;
  Vec normal, point;
  double penetration, patchArea;
};
struct ContactStats { unsigned constraints = 0; Vec forceNED{}, momentNED{}; };
// Diagnostic narrowphase for one closed outward-wound convex hull and a triangle.
// Returns +inf t when separated for the whole step; throws on unresolved sweep.
JSBSIM_API Hit Sweep(const Hull&, const Motion&, const Triangle&);
// Call once before Run, using the current CG in the same local NED frame as
// the triangles. The usual JSBSim Run updates all dynamics and ground reactions.
JSBSIM_API ContactStats QueueTerrain(FGFDMExec&, Vec cgNED,
    const std::vector<Hull>&, const std::vector<Triangle>&);
}
}
