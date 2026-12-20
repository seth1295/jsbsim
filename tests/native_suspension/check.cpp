// SPDX-License-Identifier: LGPL-2.1-or-later
#include "../../src/contact/FGSuspensionStep.h"
#include <stdexcept>
#include <cmath>
#include <iostream>
using namespace JSBSim::Suspension;
namespace { void require(bool ok) { if(!ok) throw std::runtime_error("Native suspension fixture failed"); } }
int main() {
  LegParams p{}; p.wheel={0,0,.9}; p.trunnion={0,0,.4}; p.unsprung=25;
  p.stroke=.25; p.area=.003; p.p1=2e5; p.l1=.4; p.n=1.3;
  p.radius=.4; p.rimRadius=.28; p.section=.12;
  p.k1=1.6e5; p.k3=1e6; p.ct=1000; p.rimK=4e5;
  p.cComp=150; p.cReb=120; p.cLin=250;
  p.kTop=1e5; p.cTop=800; p.kBottom=5e5; p.cBottom=800;
  p.meterStart=1; p.meterEnd=1; p.alphaSat=.4;
  p.muRoll=.01; p.muSide=.5; p.muMax=.7;
  p.limit=1e6; p.ultimateFactor=2; p.burstFrac=1.5; p.burstSide=1e6;
  StepInput in{}; in.bodyToNed={{{1,0,0},{0,1,0},{0,0,1}}};
  in.dt=1./480; in.surfaceKind=1; in.planePointNed={0,0,1.28};
  LegState s{}; Load load{};
  for(int j=0;j<1200;++j) {
    in.simTime=j*in.dt; load=StepLeg(p,s,in);
    require(std::isfinite(load.forceNed.z) && std::isfinite(load.dampingN));
  }
  require(s.wow && load.supported && load.forceNed.z<0);
  std::cout<<"settled "<<s.s<<" "<<s.tyreN<<" "<<load.dampingN<<"\n";
  in.cgVelocityNed={4,0,0}; in.planeVelocityNed={5,0,0};
  require(StepLeg(p,s,in).forceNed.x>0);
  in.planeVelocityNed={3,0,0};
  require(StepLeg(p,s,in).forceNed.x<0);
  in.surfaceKind=Disabled;
  const LegState before=s;
  const auto disabled=StepLeg(p,s,in);
  require(!disabled.supported && disabled.dampingN==0.);
  require(disabled.forceNed.x==0. && disabled.forceNed.y==0. && disabled.forceNed.z==0.);
  require(s.s==before.s && s.sdot==before.sdot && s.peak==before.peak && s.stage==before.stage);
  require(!s.wow && s.tyreN==0. && s.strutN==0. && s.side==0. && s.defl==0.);
  in.surfaceKind=Airborne;
  const auto free=StepLeg(p,s,in);
  require(!free.supported && !s.wow && s.tyreN==0.);
  require(free.forceNed.z!=0. && s.s!=before.s);
  std::cout<<"PASS signed moving deck friction, disabled zero load and active airborne rebound\n";
}
