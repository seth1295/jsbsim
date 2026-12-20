# Land and kinematic surfaces inside JSBSim

This work extends the dependency-free v1.3.3 swept-contact prototype. It handles
a simulated, force-responsive convex assembly contacting supplied, stationary or
kinematic triangle surfaces. It does not transfer or replace FDM ownership.

## Integration contract

1. Build with `JSBSIM_SWEPT_CONTACT=ON`. The option is off by default.
2. Construct an `Assembly` once from closed, consistently outward-wound,
   convex pieces in metres/FRD, relative to the simulated CG. Construction
   prepares unique face normals, true edges and bounding radii; triangulation
   diagonals are not treated as convex-hull edges. Publish a replacement assembly
   when geometry or its local CG offset changes materially. Callers own each
   assembly and keep it alive on the simulation thread.
3. On each FDM substep, supply the current CG and a bounded neighborhood of
   triangles in the same local NED metres. Each `Surface` can be fixed, or
   move with an arbitrary world-aligned translation and rotation about a
   pivot. Provide the triangles and pivot as of a common snapshot and the
   time elapsed since that snapshot. Motion is held constant over the small
   substep. No render-time rays or individual airframe point probes are used.
4. Call `QueueMeshContacts` before `FGFDMExec::Run`. Hard contacts queue a
   one-shot linear/angular momentum change just before JSBSim propagation.
   They do not contaminate the multistep acceleration history with a pulse.
   For slower sustained support, native force aggregation adds a one-step
   NED load using the post-propagation NED-to-body transform. JSBSim
   still advances attitude and translation; aerodynamics, external actuators
   and the legacy wheel/hook suspension inputs are not disabled.
5. Returned stats count force-producing static and moving constraints. The
   earliest fraction is within that substep; infinity means no force-producing
   contact, not a promise that no surfaces were touching without force.

## Implementation

The sweep uses the complete separating-axes set for convex polyhedron/triangle:
both sets of face normals and edge-pair cross products. Its step size uses a
bound on closing motion along the current separating axis, including both
bodies' angular radii. A moving target is reevaluated at each tested fraction;
both frame endpoints may be clear even when midstep contact exists. Conservative
broadphase uses the swept body radius and target rotation/translation bounds.
For shallow initial support and positive-area swept touchdown, the clipped
polygons of each convex hull form one constraint per edge-connected,
coplanar patch with matching friction and a common arrival time.
Stationary triangles may be split across any number of `Surface` records:
grouping uses overlapping edge spans inside the loaded footprint (including
T-junctions), not record identity or the contact centroids' proximity. A gap,
a corner-only touch, or a shared terrain edge outside the loaded footprint
does not connect two patches. Geometry must meet within a small numerical
tolerance; a step, crease, or friction boundary is not a tile seam. Each moving
`Surface` is its own motion owner and cannot merge across records, even where
snapshots or velocities happen to match. To tessellate one moving platform,
supply its faces in one record. Swept polygons use each touched triangle at
its resolved time of impact. The entire joined patch must fit within one
arrival window of 1e-5 substep fractions; initial-tick and in-step contacts
are never mixed. Zero-area witnesses do not connect area patches. A seam
point is redundant only if it coincides with a clipped boundary of a
compatible loaded polygon at that arrival, or repeats the same point.
A capped two-axis index filters the local clipped spans before exact 3-D
checks when many triangles touch. This is not impact time splitting. For kinematic surfaces, friction and contact approach speed
use the relative contact-point velocity, including platform angular motion.

No adaptive hard-impact time splitting or complementary constraint system is
claimed. Rotating/translation conditions are approximations over one short
physics step. Hard impulses apply at the substep boundary, not at a split
midstep time of impact; diagnostics report equivalent force (impulse / dt),
not an actual hard-contact external-force entry. Caller-provided meshes
must already be bounded nearby and free of duplicate faces; this module is
not a scene BVH. Unconverged sweeps are reported rather than silently counted
as a clean miss. Do not rely on this prototype for real flight or engineering.
It does not implement hydrodynamic or force-responsive-body pair contact.

## Provenance and tests

JSBSim LGPL-2.1-or-later upstream v1.3.3 (`66f7fafc`). Native motion and contact
additions are original fork code under the same source license. No dependency
on Bullet, Jolt, Blender, private assets, or any game engine.
The native fixture executable exercises both endpoints and rotating/translating
sweep times, relative deck friction, aerodynamics continuity, 240-tick scrape
across three triangulations, and legacy gear with the module enabled and idle.
It also checks centered and off-center tile seams with equal native load and
torque, reversed submission order, split diagonals and T-junctions, and verifies
that separate footprints, materials and motion owners stay separate. The
separate touchdown fixture begins 20 mm above the seam at 15 m/s downward,
and compares body velocity and angular rates after the actual swept impulse.
