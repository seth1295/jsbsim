# Native contact baseline

Contact and suspension are opt-in parts of the same FGFDMExec. They require no external physics engine. `JSBSIM_SWEPT_CONTACT` enables body contact and water. `JSBSIM_NATIVE_SUSPENSION` enables wheel suspension. The pre-existing `JSBSIM_STRUCTURAL_CONTACT` option enables a generic observation interface only; no private provider is needed. All three options default OFF. Build the library and its consumers with matching options (use the exported CMake target); the options affect C++ object layout.

## One substep, one owner

1. Before each fixed step, stage a single shared surface snapshot. The host supplies bounded static terrain or rigidly moving triangle surfaces and optional water. Include only body geometry in the swept assembly; do not add duplicate wheel/strut geometry or a solid ocean plane.
2. The native suspension mount owns each leg assigned to it. Exclude any stock gear definition or host force duplicating that leg. Stock ground reactions for other contacts are not globally disabled. Wheel probes use the same solid surface motion as the body solver.
3. Call `QueueMeshContacts` with the complete scene and then `Run()`. A successful mesh submission replaces the previous queued hull load **and** impact, including a dry/miss submission. Do not submit different surfaces as additive calls. The suspension mount is independent. No staged loads are applied again on the next unstaged step.

## Water contract

A null water argument means no water. A `WaterPlane` without a field keeps the original height and uniform-current calculation. For a varying field, set `WaterPlane::field` to a `WaterField` implementation. It is borrowed for the synchronous call only. Flat scalar settings are ignored on this path. This is a height field; overturning waves and multivalued surfaces are not represented.

`Sample(pointNED, simSeconds)` receives the world point in the same **local** north/east/down metre frame as the mesh submission, not geodetic coordinates or body axes. The time is the FDM clock at the predicted midpoint (`GetSimTime() + GetDeltaT()/2`) in seconds. Return:

- `down`: surface D at the requested N/E and time, in metres (a crest is a smaller number). Independent of query depth.
- `normal`: unit local NED vector pointing out of the water, with negative D component. Reject nonfinite or invalid samples; no silent fallback to calm water.
- `velocity`: local fluid-particle velocity at the query point in m/s, NED. Not propagation speed of the crest. A host may vary this with query depth.

The solver samples each hull vertex at the predicted midpoint pose. On each edge it linearly interpolates signed normal distances to find the wet/dry intersection. Both faces sharing an edge therefore use the same intersection. Clipped edges carry zero depth. Each clipped triangle uses linearly interpolated vertical depth for the existing bounded buoyancy law and samples fluid velocity at its wet centroid for drag and torque. A dry-land mask compares terrain height to field height at that centroid. Existing buoyancy is a bounded simulation approximation; this adds no wave generator or calibrated hydrodynamic model. Features narrower than a face can be missed if no vertex samples them: choose hull resolution appropriate to the spatial scale of interest.

## Regression checks

The original flat-water fixture is still in `tests/swept_contact/structural.cpp`: its trace has 16 substeps at 480 Hz, followed by the longer continuity run. `native_structural_fixture <source-root> new.txt reference.txt` checks exact equality on the same engine revision/toolchain. Keep old reference traces separate; upstream FDM initialization changes can legitimately change trajectories.

The three native CTests cover solid sweeps, moving deck velocity, wheel load ownership, no stale forces, dry/re-entry, uniform plane compatibility and travelling-wave response. In the wave fixture opposed hull sections alternate wet/dry, signed torque switches sides and changing only the current reverses drag. Callbacks validate midpoint time on every sample. `native_swept_fixture` also checks stock runway/deck behavior (mock moving deck, no game dependency).

To compare stock aircraft without enabling any custom contacts in the model, run
`python tests/swept_contact/compare_stock.py <pristine-master-cli> <candidate-cli> <source-root>`.
Both CLIs read the same stock aircraft/scripts. The comparison requires clean process exits as well as byte-identical altitude, velocity, attitude and three wheel-contact traces. On Windows, the unmodified 737 can intermittently exit with status 0xC0000008 **after** the final sample and normal end-of-script message. This was observed on pristine master as well as the candidate and is reported, not counted as a clean run.

Synthetic fixtures do not certify a particular aircraft's hull/gear setup, a full game water entry, visual synchronization, or a cure for intermittent host step failures.
