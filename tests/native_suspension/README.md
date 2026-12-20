# Native suspension (opt-in)

Enable `JSBSIM_NATIVE_SUSPENSION` at configure time, then build and run
`native_suspension_fixture`. It uses a synthetic leg and checks settling,
the sign of moving-surface friction, zero load when disabled, and free
strut rebound when active but unsupported. This option defaults off and does not change stock
JSBSim ground reactions or require third-party libraries.

## Host integration

1. Construct one `Suspension::Mount` per FDM with the application's
   existing leg coefficients. Lengths and velocities at this interface
   are SI; coefficients and damping/force telemetry are SI. Body and NED
   axes are forward/north, right/east, down. Place mount and wheel
   coordinates relative to the design attachment frame. Set a per-leg
   attachment offset where needed to express that frame relative to the
   current CG. Supply valid positive mass, tire radius, stroke, cylinder
   length and pressure, positive tire section, and a nonzero slip angle
   limit. `Mat` must be an orthonormal rotation for standalone StepLeg.
2. Attach the mount to FGFDMExec and stage each physical substep before
   calling `Run()`. Submit one StepInput per leg (active state, controls,
   attachments and optional comparison planes) and design weight in
   pounds. Kind 0 (`Disabled`) stows/disables the leg: do not probe or
   advance it, and apply zero force and moment. Preserve travel, travel
   speed and history, and clear instantaneous support/load readings.
   Kinds 1 (`MovingSupport`), 2 (`PlaneFallback`) and 3
   (`FixedSupport`) name support planes. Kind 4 (`Airborne`) advances an
   active/free strut without tyre support. A mesh probe can find support
   for any active leg; on a miss it uses an explicit kind-2 fallback if
   supplied, otherwise the leg is airborne. An unsupported but active
   leg may still produce a strut reaction without tyre load or weight
   on wheels. `ContactKinds()` returns 0 when no support is carrying
   load, whether the leg is disabled or airborne. These identifiers do
   not enable hull contact. No stage means no new suspension force.
3. For mesh sampling, stage the same static/moving surface records as
   swept contact, including each moving mesh's time, pivot, translation and
   angular velocity. The host owns triangle storage, and must keep it
   alive through Run. The mount intersects the existing wheel probe
   with those faces and uses the normal and point velocity at contact.
   Without mesh sampling the mount uses the explicitly staged support plane.
4. The configured legs advance inside Run, before propagation. The
   mount adds one body-frame force and moment to the aircraft's existing
   load sum. Read state through the mount to render travel and contact
   or invoke the optional observer for same-step control updates. The
   host must disable its legacy suspension forces when the mount is
   active; stock JSBSim landing gear should likewise not duplicate a
   modeled leg. Catapult, hook, aerodynamic and other independent
   loads are unaffected by this API.

Do not toggle the mount in a running FDM to compare legacy and native;
compare fresh starts carrying the same gear configuration. The mounting
interface preserves the input damping law and integration controls, not
the exact time of facet changes when probing more frequently. This
module does not implement hull drag, buoyancy, aircraft pairs or impact
damage.
