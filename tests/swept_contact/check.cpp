// SPDX-License-Identifier: LGPL-2.1-or-later
#include "FGFDMExec.h"
#include "contact/FGSweptContact.h"
#include "initialization/FGInitialCondition.h"
#include "models/FGAircraft.h"
#include "models/FGGroundReactions.h"
#include "input_output/FGGroundCallback.h"
#include "models/FGInertial.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

using namespace JSBSim;
using namespace JSBSim::SweptContact;
#define CHECK(x) do { if (!(x)) throw std::runtime_error(#x); } while(0)
Hull box(Vec c,Vec d) {
  Hull h{{},{{0,2,1},{0,3,2},{4,5,6},{4,6,7},{0,1,5},{0,5,4},
    {1,2,6},{1,6,5},{2,3,7},{2,7,6},{3,0,4},{3,4,7}}};
  for(Vec q:std::vector<Vec>{{-1,-1,-1},{1,-1,-1},{1,1,-1},{-1,1,-1},
    {-1,-1,1},{1,-1,1},{1,1,1},{-1,1,1}})
    h.vertices.push_back({c[0]+d[0]*q[0],c[1]+d[1]*q[1],c[2]+d[2]*q[2]});
  return h;
}
Motion roll(double a, double b) {
  Motion m;
  m.basis={{{1,0,0},{0,std::cos(a),std::sin(a)},{0,-std::sin(a),std::cos(a)}}};
  m.angularSweep={b-a,0,0};
  return m;
}
// Native landing gear receives deck velocity through the existing ECEF
// callback. This is a regression proxy, not Carrier Trap's carrier fixture.
class MovingDeck : public FGDefaultGroundCallback {
public:
  MovingDeck():FGDefaultGroundCallback(20925646.32546,20855486.5951) {}
  double GetAGLevel(double t,const FGLocation& loc,FGLocation& contact,
      FGColumnVector3& normal,FGColumnVector3& v,FGColumnVector3& w) const override {
    double height=FGDefaultGroundCallback::GetAGLevel(t,loc,contact,normal,v,w);
    v=loc.GetTl2ec()*FGColumnVector3(32.,0.,0.);
    return height;
  }
};
void setup(FGFDMExec& e,const char* path,double dt,bool runway=false,bool deck=false) {
  e.SetDebugLevel(0);
  e.SetRootDir(SGPath(path));
  e.SetAircraftPath(SGPath("aircraft"));
  e.SetEnginePath(SGPath("engine"));
  e.SetSystemsPath(SGPath("systems"));
  CHECK(e.LoadModel("c172p"));
  e.Setdt(dt);
  if(deck)e.GetInertial()->SetGroundCallback(new MovingDeck);
  const auto c=e.GetIC();
  c->SetAltitudeASLFtIC(runway?4.5:6000.);
  c->SetVNorthFpsIC(runway?0.:10./.3048);
  c->SetVDownFpsIC(runway?0.:.4/.3048);
  CHECK(e.RunIC());
}
void run(FGFDMExec& e) {
  const double t=e.GetSimTime();
  CHECK(e.Run());
  CHECK(std::abs(e.GetSimTime()-t-e.GetDeltaT())<1.e-9);
}
struct Result { unsigned ticks=0,longest=0; double maxDepth=0,v=0,roll=0,jz=0; };
Result scrape(const char* path,const std::vector<Triangle>& t) {
  FGFDMExec e;
  setup(e,path,1./480);
  const auto p=e.GetPropagate();
  const auto z=p->GetAltitudeASL();
  Result r;
  const std::vector<Hull> hs{box({}, {.5,.75,.3})};
  Vec cg{0,0,-.3};
  unsigned current=0;
  for(int i=0;i<240;++i) {
    cg[2]=-.3+(z-p->GetAltitudeASL())*.3048;
    r.maxDepth=std::max(r.maxDepth,cg[2]+.3);
    const auto h=QueueTerrain(e,cg,hs,t);
    CHECK(h.constraints<=1);
    r.jz+=h.forceNED[2]*e.GetDeltaT();
    if(h.constraints){++r.ticks;++current;r.longest=std::max(r.longest,current);}
    else current=0;
    run(e);
    cg[0]+=p->GetVel(1)*.3048*e.GetDeltaT();
    cg[1]+=p->GetVel(2)*.3048*e.GetDeltaT();
  }
  r.v=p->GetVel(1)*.3048;r.roll=p->GetEuler(1);
  std::cout<<"scrape detected="<<r.ticks<<" contiguous="<<r.longest
    <<" max_depth_m="<<r.maxDepth<<" roll_rad="<<r.roll<<" remaining_mps="<<r.v
    <<" impulse_Ns="<<r.jz<<" time_s="<<e.GetSimTime()<<'\n';
  return r;
}
int main(int argc,char** argv) {
  try {
    CHECK(argc==2);
    std::cout<<std::setprecision(12);
    constexpr double angle=.5235987755982988;
    const Hull beam=box({0,1,0},{.15,1,.04});
    const Triangle wall{{-.3,1.99,-.2},{.3,1.99,-.2},{0,1.99,.2}};
    CHECK(!std::isfinite(Sweep(beam,roll(-angle,-angle),wall).t));
    CHECK(!std::isfinite(Sweep(beam,roll(angle,angle),wall).t));
    const auto h=Sweep(beam,roll(-angle,angle),wall);
    CHECK(h.t>0 && h.t<1);
    std::cout<<"rotation_only endpoints=clear toi="<<h.t<<'\n';
    // Along a separated axis away from the bounded triangle, even when the
    // infinite triangle plane would be crossed.
    const Triangle distant{{50,1.99,-.2},{51,1.99,-.2},{50,1.99,.2}};
    CHECK(!std::isfinite(Sweep(beam,roll(-angle,angle),distant).t));
    FGFDMExec spin;
    setup(spin,argv[1],.1);
    const auto initial=spin.GetIC();
    initial->SetPhiDegIC(-30.);
    initial->SetVNorthFpsIC(0);
    initial->SetVDownFpsIC(0);
    initial->SetPRadpsIC(2.*angle/.1);
    CHECK(spin.RunIC());
    const auto load=QueueTerrain(spin,{}, {beam}, {wall});
    CHECK(load.constraints==1);
    run(spin);
    CHECK(spin.GetAircraft()->in.ExternalForce.Magnitude()>1.);
    CHECK(spin.GetAircraft()->in.AeroForce.Magnitude()>0.);
    run(spin);
    CHECK(spin.GetAircraft()->in.ExternalForce.Magnitude()<1.e-9);
    std::cout<<"rotation_coupling load_seen=yes next_step_cleared=yes aero_live=yes set_dt="
      <<spin.GetDeltaT()<<'\n';
    const Vec a{-20,-20,0},b{20,-20,0},c{20,20,0},d{-20,20,0},o{0,0,0};
    const Result r1=scrape(argv[1],{{a,b,c},{a,c,d}});
    const Result r2=scrape(argv[1],{{a,b,d},{b,c,d}});
    const Result r3=scrape(argv[1],{{a,b,o},{b,c,o},{c,d,o},{d,a,o}});
    for(const auto r:{r1,r2,r3}) {
      CHECK(r.ticks>=230 && r.longest>=200 && r.maxDepth<.02 && r.v>0 && r.v<10);
      CHECK(std::abs(r.v-r1.v)<1.e-6 && std::abs(r.roll-r1.roll)<1.e-7);
      CHECK(std::abs(r.jz-r1.jz)<1.e-4);
    }
    for(bool deck:{false,true}) {
      FGFDMExec left,right;
      setup(left,argv[1],1./120,true,deck);
      setup(right,argv[1],1./120,true,deck);
      int wheelOnGround=0;
      for(int i=0;i<600;++i) {
        auto z=QueueTerrain(right,{}, {},{});
        CHECK(z.constraints==0);
        run(left);run(right);
        wheelOnGround+=left.GetGroundReactions()->GetWOW()?1:0;
        CHECK(left.GetGroundReactions()->GetWOW()==right.GetGroundReactions()->GetWOW());
        for(int k=1;k<=3;++k) {
          CHECK(left.GetPropagate()->GetVel(k)==right.GetPropagate()->GetVel(k));
          CHECK(left.GetPropagate()->GetPQR(k)==right.GetPropagate()->GetPQR(k));
        }
        CHECK(left.GetPropagate()->GetAltitudeASL()==right.GetPropagate()->GetAltitudeASL());
      }
      CHECK(wheelOnGround>0);
      std::cout<<(deck?"moving_deck_proxy":"runway_gear")
        <<" 600 identical ticks; WOW_ticks="<<wheelOnGround<<'\n';
    }
    std::cout<<"PASS\n";
  } catch(const std::exception& e) {
    std::cerr<<"FAIL "<<e.what()<<'\n';return 1;
  }
}
