# K.1 native water observation fixture

The opt-in JSBSIM_STRUCTURAL_CONTACT option requires JSBSIM_SWEPT_CONTACT.
Use headers from the same configured build or installation as the library.
They supply the matching feature macros for aggregate and executive layouts.
Rebuild consumers after toggling options.
The mock lives exclusively in the fixture.

## Contract

- Bind one shared Structural::Provider per FDM with GetStructuralContact().Bind().
  Bind or reset between steps only. Commit runs after all model passes once
  per active Run, including steps with no observations. Its sequence is local
  to this FDM. A held/suspended Run or mesh submission discards staged data. Only the
  next step may consume the newly published IsOpen state. Clear persistent
  state on scenario reset by binding a fresh provider.
- Hull::componentId is an opaque nonzero ID assigned before Assembly preparation.
  Zero skips reporting. Assembly geometry remains CG-relative. WaterPlane::cgFRD
  is the current CG from a fixed body datum, in FRD metres. Subtract that offset
  from datum-based piece vertices before preparing the assembly. Refresh the
  CG-relative geometry when that offset changes. The hook rotates the wet
  centroid and relative velocity back from local NED with the midpoint basis
  and adds the offset only to position. Velocity is relative to the current.
- The last successful mesh submission replaces all prior staged observations,
  hull load and impact for the substep. Dry and null-water (solid-only)
  submissions replace observations with an empty batch. Repeated queries
  never sum results. Submit one combined solid/water scene per active
  substep; do not use separate queries to accumulate scenes.
- One area-weighted observation per wet piece. For repeated IDs retain the
  largest area with deterministic ties. Sort by ID. More than 64 distinct
  wet IDs invalidates the entire batch (overflow=true, count=0). Preserve
  state on overflow and report it to host diagnostics. An empty batch is
  never an instruction to close an opening.
- Only the provider persists the synthetic opening. It emits no force and
  changes no mass. No ingress, rendering, or gameplay response is implemented.
  A later mass hook would replace the structural contribution in FGMassBalance,
  with retained dry mass, centroid and full centroidal tensor in fixed FRD axes.
  Convert units and coordinates once at the boundary. Aggregate fuel, payload
  and any water mass separately once, translating each to the combined CG.
  Never add retained dry mass on top of the original empty contribution.

## Windows PowerShell replay

Run at the source root with a static Windows Release build and CMake 3.19+
using a fresh build directory. The reference archive and build are disposable.
The helper injects a test executable into the original build without editing
the reference source. Use the same compiler and flags on both sides.

```powershell
$root = (Get-Location).Path
$w = Join-Path $env:TEMP ("water-review-" + [guid]::NewGuid())
New-Item -ItemType Directory "$w/ref" -Force | Out-Null
git archive -o "$w/base.tar" bdd129274992c771fc00591c93826431d33177cf
tar -xf "$w/base.tar" -C "$w/ref"
Copy-Item tests/swept_contact/structural.cpp "$w/k1check.cpp"
Copy-Item tests/swept_contact/reference.cmake "$w/inject.cmake"
$flags = @('-DJSBSIM_SWEPT_CONTACT=ON','-DJSBSIM_NATIVE_SUSPENSION=ON','-DBUILD_PYTHON_MODULE=OFF','-DBUILD_DOCS=OFF')
$hook = "$w/inject.cmake".Replace('\','/')
cmake -S "$w/ref" -B "$w/base" @flags "-DCMAKE_PROJECT_JSBSim_INCLUDE=$hook"
cmake --build "$w/base" --config Release --target k1_baseline native_swept_fixture native_suspension_fixture
ctest --test-dir "$w/base" -C Release -R '^native_' --output-on-failure
& "$w/base/Release/k1_baseline.exe" "$w/ref" "$w/old.txt"
if ($LASTEXITCODE) { throw 'Reference failed' }
cmake -S . -B "$w/on" @flags -DJSBSIM_STRUCTURAL_CONTACT=ON
cmake --build "$w/on" --config Release --target native_structural_fixture native_swept_fixture native_suspension_fixture
ctest --test-dir "$w/on" -C Release -R '^native_' --output-on-failure
1..7 | ForEach-Object {
  & "$w/on/Release/native_structural_fixture.exe" $root "$w/new.txt" "$w/old.txt"
  if ($LASTEXITCODE) { throw 'Comparison failed' }
}
Get-FileHash "$w/old.txt","$w/new.txt"
```

## Reading the output

Each trace has 16 rows at 1/480 s, with zero-based step, then three axis
blocks (water force NED N, water moment NED Nm, velocity NED ft/s, PQR
rad/s, total external body force lbf and moment lbf ft), then altitude ft,
latitude and longitude radians. Straight equality targets the same build
environment. The trace is a synthetic fixed water sample, not a free
water-entry trajectory. Native pose evolves during the run.

Modes 0/1/2/3 mean unbound, indestructible, persistent opening, and persistent
opening with three identical queues. Each compares all 16 rows with mode 0.
External load residuals check the single water plus suspension sum and each
mount observer must run once. Timings cover queue through Run after 32 warmup
steps, excluding snapshot construction and staging. Allocation counts cover
ordinary replaceable C++ new/new[] in the static executable on this thread,
not aligned allocations, direct malloc or process-wide heap traffic.
