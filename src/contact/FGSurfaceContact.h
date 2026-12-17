// SPDX-License-Identifier: LGPL-2.1-or-later
#pragma once
#include "../JSBSim_API.h"
#include <array>
#include <cstdint>
#include <functional>
#include <vector>
namespace JSBSim {
class FGFDMExec;
namespace SurfaceContact {
// World coordinates: common local NED, SI. Hull vertices are body FRD metres
// relative to CG. Supply closed, triangulated, outward-wound, nonoverlapping
// convex pieces. No hull union.
using V = std::array<double, 3>;
using Face = std::array<unsigned, 3>;
struct Piece {
  unsigned id;
  std::vector<V> vertices;
  std::vector<Face> faces;
};
struct Triangle {
  unsigned id;
  V a, b, c;
};
struct Body {
  unsigned id;
  FGFDMExec *fdm;
  V cgNED;
  const std::vector<Piece> *pieces;
};
struct Water {
  double surfaceDown;
  V velocityNED;
  double density = 1025.;
};
using WaterAt = std::function<Water(const V &)>;
enum class Kind { Terrain, Water, Body };
struct Hit {
  Kind kind;
  unsigned body, piece, other, otherPiece;
  double timeFraction;
  V pointNED, forceNED;
  double wetArea = 0.;
};
struct World {
  std::vector<Triangle> terrain;
  WaterAt water;
};
class JSBSIM_API Batch {
  bool initialized = false;
  std::uint64_t previous = 0;

public:
  // Call once, before Run, on the full group's same-tick states; FDMExec
  // consumes each load once.
  std::vector<Hit> prepare(std::uint64_t tick, const std::vector<Body> &,
                           const World &);
};
} // namespace SurfaceContact
} // namespace JSBSim
