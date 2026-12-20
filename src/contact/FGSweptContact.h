// SPDX-License-Identifier: LGPL-2.1-or-later
#pragma once
#include "../JSBSim_API.h"
#include <array>
#include <cstdint>
#include <limits>
#include <memory>
#include <vector>

namespace JSBSim {
class FGFDMExec;
namespace SweptContact {
using Vec = std::array<double, 3>;
using Face = std::array<unsigned, 3>;
struct Hull { std::vector<Vec> vertices; std::vector<Face> faces;
#ifdef JSBSIM_STRUCTURAL_CONTACT
  std::uint64_t componentId=0; // zero means unbound
#endif
};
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
struct ContactStats {
  unsigned constraints=0, staticConstraints=0, movingConstraints=0;
  double earliest=std::numeric_limits<double>::infinity();
  Vec forceNED{}, momentNED{};
  double wetArea=0., wetDepth=0.;
  unsigned wetPieces=0;
  Vec waterForceNED{}, waterMomentNED{};
  Hit strongest{};
  double strongestNormalImpulse=0.;
};
// Convex shape topology is checked and prepared once, independent of the FDM
// instance or world. Offsets are the body's FRD coordinates in metres.
class Assembly;
struct Surface;
// Height field in the same local NED frame as cg and triangles. N/E and
// down are metres; normal is unit length, towards air, with negative D;
// velocity is local fluid velocity (m/s NED), not wave phase velocity.
struct WaterSample {
  double down=0.;
  Vec normal{0.,0.,-1.}, velocity{};
};
class WaterField {
public:
  virtual ~WaterField()=default;
  virtual WaterSample Sample(const Vec& pointNED, double simSeconds) const=0;
};
struct WaterPlane {
  double down=0.; // level in the snapshot's local NED metres
  Vec velocity{}; // current, metres/second in that frame
#ifdef JSBSIM_STRUCTURAL_CONTACT
  Vec cgFRD{}; // CG position relative to fixed body datum, metres
#endif
  // Optional synchronous, non-owning height-field query. When null, use
  // the legacy uniform plane/current. No provider survives QueueMeshContacts.
  const WaterField* field=nullptr;
};
// Submit the complete solid/water scene, replacing any earlier submission
// for this substep. A null water pointer means no water and no wet observations.
// A call at a held/suspended clock clears the pending submission and returns
// empty stats; re-submit the current scene on an active step after resuming.
JSBSIM_API ContactStats QueueMeshContacts(FGFDMExec&, Vec, const Assembly&, const std::vector<Surface>&, const WaterPlane* = nullptr);
class JSBSIM_API Assembly {
public:
  explicit Assembly(std::vector<Hull>);
  ~Assembly();
  Assembly(Assembly&&) noexcept;
  Assembly& operator=(Assembly&&) noexcept;
  Assembly(const Assembly&)=delete;
  Assembly& operator=(const Assembly&)=delete;
private:
  struct Impl;
  std::unique_ptr<Impl> impl;
  friend ContactStats QueueMeshContacts(FGFDMExec&,Vec,const Assembly&,
    const std::vector<Surface>&, const WaterPlane*);
};
// Ground mesh remains external to FDM. Vertices and pivot are in the same
// local NED frame as CG, at the published snapshot time. Motion is rigid,
// with constant world-axis velocities over the short prediction horizon.
// Triangles must be nondegenerate. Their winding need not match one another.
struct Surface {
  const std::vector<Triangle>* triangles=nullptr;
  Vec pivot{}, velocity{}, angularVelocity{};
  double elapsed=0., friction=.45;
  bool moving=false;
  bool excludesWater=false; // terrain footprint, not a deck over the sea
};

// Diagnostic narrowphase for one closed outward-wound convex hull and a triangle.
// Returns +inf t when separated for the whole step; throws on unresolved sweep.
JSBSIM_API Hit Sweep(const Hull&, const Motion&, const Triangle&);
// The triangle is given at t=0 in NED, and rotates around targetMotion.origin
// with the specified axis-angle/displacement (its basis must be identity).
JSBSIM_API Hit SweepMoving(const Hull&, const Motion&, const Triangle&, const Motion&);
// Call once before Run, using the current CG in the same local NED frame as
// the triangles. The usual JSBSim Run updates all dynamics and ground reactions.
JSBSIM_API ContactStats QueueTerrain(FGFDMExec&, Vec cgNED,
    const std::vector<Hull>&, const std::vector<Triangle>&);
}
}
