# Optional native convex surface contact (v1.3.3)
The opt-in library uses separately linked BulletCollision and LinearMath for contact geometry. No Bullet dynamics world or body integration is created. FGFDMExec still advances its ordinary atmosphere, aerodynamics, gear, propulsion and rigid-body equations. The helper adds one-step body force and moment, alongside (not in place of) existing loads. This adds fields to FGFDMExec: rebuild native clients against matching headers and library. Do not mix an old binary and the new headers.

## Build and run
Use CMake 3.18+, C++17 and a separate Bullet install (3.24 tested).
```
cmake -S . -B build -DJSBSIM_SURFACE_CONTACT=ON -DBUILD_SHARED_LIBS=ON -DBUILD_PYTHON_MODULE=OFF
cmake --build build --target surface_contact_fixture
ctest --test-dir build -R native_surface_contact --output-on-failure
```
No Bullet source is vendored. Feature defaults off; build headers/ABI and runtime must match on all platforms.

## Native interface
See src/contact/FGSurfaceContact.h and check.cpp here. Give each aircraft an FGFDMExec, a consistent aircraft ID, the CG position in a common local north/east/down frame (metres), and its approved list of convex pieces. Preserve each ID and outward-wound triangle list. Convert model-space vertices into JSBSim forward/right/down axes and metres about the actual CG (including any CG movement) when loading the asset. Do not use mesh object origins as separate world origins. The client owns render assets and performs coordinate conversions; this fork does not load a scene or know aircraft names. A disabled body should be left out. Avoid duplicate ground reactions at wheels already owned by ordinary gear contacts.

Construct World with nearby bounded terrain triangles (metres, same world frame); provide only spatially nearby world geometry, not a whole archipelago. Optional water callback returns instantaneous surface down coordinate, local fluid velocity and density. Hold the surface snapshot constant for a tick. Convex decomposition input must be relatively nonoverlapping and closed; degenerate triangles, overlaps or internal coincident faces can distort drag and volume. Clipping a face against a highly curved sub-triangle wave is an approximation, not free-surface CFD. A change of floating origin must move bodies and terrain together. For geographically separated groups, use local common tangent frames and do not compare widely separated local axes.

Once per local group step: gather ALL states at the same time and dt, call Batch::prepare(tick,bodies,world), then Run() each FDM exactly once. Do not prepare twice before the FDM consumes the previous sample. A repeated or out-of-order tick is rejected. Body pairs are visited once per convex-piece pair; the equal-and-opposite response is delivered to both FDMs. No rendering, transport, synchronization or network authority is assumed. Native load is consumed when FGAircraft assembles forces; no stale value persists on the following dry/unprepared step. A queued FGFDMExec load uses body axes in lbf and lbf*ft; SI conversion is internal to Batch. FDM propagation order remains stock, including how previous-frame accelerations enter integration. The returned Hit log records SI values; terrain IDs occupy other for terrain hits. Pair telemetry records force on A; B receives its negative. Water hits report each wetted subtriangle.

## What the tests cover
A synthetic offset convex arm rotates across a finite triangle that was clear at both endpoint attitudes. A moving flat fixture scrapes a bounded surface at 480 Hz. One wetted stock FDM experiences hydrostatic and velocity-dependent loads and exits cleanly. A local head-on touch on two stock C172 FDMs checks matching times, opposite forces and duplicate-batch rejection. These are numerical regressions, not validation of an actual aircraft or a game build. The renderer, production aircraft meshes and starting scenes are not required or included.
