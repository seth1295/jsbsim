// SPDX-License-Identifier: LGPL-2.1-or-later
#pragma once

#include "FGSuspensionStep.h"
#include "FGSweptContact.h"
#include "../math/FGColumnVector3.h"
#include <functional>
#include <vector>

namespace JSBSim {
class FGFDMExec;
namespace Suspension {

struct Snapshot {
  // Mode 1 compares against pre-sampled planes (provenance fixture only).
  // Mode 2 resolves wheel support from the shared land/deck triangle snapshot.
  bool sampleMeshes=false;
  SweptContact::Vec cgNed{};
  std::vector<SweptContact::Surface> surfaces;
  std::vector<StepInput> legs;
  double designWeightLb=0.;
};

// One FDM owns this state and evaluates it in Run before propagation.
// A staged snapshot and all non-owned surface geometry are valid through
// that Run. No previously submitted force is reused on unstaged steps.
class JSBSIM_API Mount {
public:
  explicit Mount(std::vector<LegParams> definitions);
  void Stage(Snapshot,std::function<void(const Mount&)> observer={});
  void Advance(FGFDMExec&,bool enabled);
  void ClearPeaks();
  void Repair();
  const std::vector<LegState>& States() const noexcept {return states_;}
  const std::vector<int>& ContactKinds() const noexcept {return kinds_;}
  const std::vector<double>& Damping() const noexcept {return damping_;}
  const FGColumnVector3& Force() const noexcept {return force_;}
  const FGColumnVector3& Moment() const noexcept {return moment_;}
private:
  std::vector<LegParams> definitions_;
  std::vector<LegState> states_;
  std::vector<int> kinds_;
  std::vector<double> damping_;
  Snapshot next_;
  std::function<void(const Mount&)> observer_;
  FGColumnVector3 force_,moment_;
  bool pending_=false;
};
}
}
