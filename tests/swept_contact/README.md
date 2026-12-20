# Native swept mesh contact

For the current integrated contact and moving-water contract, read [NativeBaseline.md](NativeBaseline.md). The initial solid-contact prototype below is retained for provenance.

Reviewed, closed, convex body hulls against bounded static terrain triangles.
No Bullet, Jolt, point probes, runtime pose takeover, game code or release
changes. The prototype is opt-in (JSBSIM_SWEPT_CONTACT defaults OFF).

Windows MSVC + Ninja:
```
cmake -S . -B build-native -G Ninja -DCMAKE_BUILD_TYPE=Release ^
  -DCMAKE_TRY_COMPILE_CONFIGURATION=Release -DBUILD_DOCS=OFF ^
  -DBUILD_PYTHON_MODULE=OFF -DBUILD_SHARED_LIBS=OFF -DJSBSIM_SWEPT_CONTACT=ON
cmake --build build-native --target native_swept_fixture --parallel 3
ctest --test-dir build-native --output-on-failure -V
```

## Data and scheduling
- Feed convex hull vertices in metres in body FRD relative to current CG.
  Faces must be tightly indexed, closed, triangulated and outward-wound.
- Provide bounded nearby terrain geometry and CG in one local NED frame in
  metres. Bounds are conservatively culled by the swept radius. No broadphase
  spatial index or cooked hull cache has been added yet.
- At fixed dt, call QueueTerrain once before FGFDMExec::Run. SAT uses face
  normals and real edge pairs for a convex hull and a triangle at each pose;
  time advances only by a lower bound on remaining separation divided by the
  maximum projected translational + rotational point speed. The angular
  motion is axis/angle across the entire step, not endpoint interpolation.
  The 0.1 mm tolerance is a geometric near-contact band; convergence is
  bounded with an explicit exception, not a silent miss.
- In persistent flat contact, clip incident support polygons against triangle
  boundaries and combine coplanar areas and first moments before forming one
  constraint per convex hull/plane. In the 3 mm support band, a damped,
  compliant normal load prevents repeated one-shot restitution. A triangle
  seam does not become another
  friction impulse. Non-coplanar corners and overlapping pieces need more
  tests; a single scalar friction rule is intentional for this prototype.
- Calculate bounded normal/friction impulses, turn them into one-step loads,
  and sum forces/moments into the native FGFDMExec eAircraft input. Load
  aggregation runs **after** ePropagate and **before** eAccelerations: the
  integrator uses current frame derivatives in the next propagation. The
  approach does not split/replay the time step at the hit time or teleport the
  aircraft to it. Landing gear and existing aero are left in place. The
  prototype uses SI internally and converts only at the FDM interface.
- The fixture tests exact initial/final poses plus a pure rotation sweep, a
  real FDM rotation contact and one-shot force, 240 ticks of scraping over
  equivalent terrain triangulations, and 600 matching-tick comparisons
  of default runway gear and a translating ground callback with no hull
  submitted. The moving callback is synthetic; it is not the game carrier.

This initial solid-contact milestone did not cover water/hydrodynamics,
translating terrain geometry, aircraft-to-aircraft,
shipping performance, production asset fidelity and Carrier Trap integration
in its tests.
