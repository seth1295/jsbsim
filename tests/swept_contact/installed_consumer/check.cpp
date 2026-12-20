// SPDX-License-Identifier: LGPL-2.1-or-later
// Contact header first: the public layout may not depend on include order.
#include <contact/FGSweptContact.h>
#include <contact/FGSuspensionMount.h>
#include <FGFDMExec.h>

#if !defined(JSBSIM_SWEPT_CONTACT) || !defined(JSBSIM_NATIVE_SUSPENSION) || !defined(JSBSIM_STRUCTURAL_CONTACT)
# error "The installed headers did not expose their enabled native ABI"
#endif

int main() {
  using namespace JSBSim;
  using namespace JSBSim::SweptContact;
  FGFDMExec fdm;
  fdm.SetDebugLevel(0);
  fdm.Hold();
  Hull hull{};
  hull.componentId=27;
  WaterPlane sea{};
  sea.cgFRD={1.,2.,3.};
  Assembly empty({});
  auto mount=std::make_shared<Suspension::Mount>(std::vector<Suspension::LegParams>(1));
  fdm.SetSuspensionMount(mount);
  const auto staged=QueueMeshContacts(fdm,{},empty,{},&sea);
  if(staged.constraints || staged.wetPieces || fdm.GetStructuralContact().Current())return 1;
  if(fdm.GetSuspensionMount()!=mount || fdm.GetSuspensionMount()->States().size()!=1)return 2;
  Suspension::StepInput disabled{};
  Suspension::LegState state{};
  return Suspension::StepLeg(Suspension::LegParams{},state,disabled).supported?3:0;
}
