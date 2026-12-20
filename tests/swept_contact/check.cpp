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
// A repeatable travelling height field; orbital velocity is a separate input.
struct Wave final : WaterField {
  double phase=0., flow=0., expectedTime=0.;
  bool flat=false, invalid=false;
  mutable double minE=1e99,maxE=-1e99;
  mutable unsigned calls=0;
  WaterSample Sample(const Vec& pointNED,double t) const override {
    const double e=pointNED[1];
    CHECK(t==expectedTime);
    ++calls;minE=std::min(minE,e);maxE=std::max(maxE,e);
    const double a=1.5707963267948966*e-3.*t+phase;
    const double slope=flat?0.:.8*1.5707963267948966*std::cos(a);
    const double norm=std::sqrt(1.+slope*slope);
    return {flat?0.:.8*std::sin(a),{0.,slope/norm,invalid?1.:-1./norm},
            {flow*(flat?1.:std::sin(a)/(1.+std::abs(pointNED[2]))),0.,0.}};
  }
};
void waves(const char* path) {
  FGFDMExec e, control;
  setup(e,path,1./480);setup(control,path,1./480);
  const Assembly pair({box({0,-1,0},{.2,.2,.2}),box({0,1,0},{.2,.2,.2})});
  WaterPlane water{}, constant{};
  Wave wf;water.field=&wf;
  wf.expectedTime=e.GetSimTime()+e.GetDeltaT()*.5;
  auto stage=[&](Vec cg){return QueueMeshContacts(e,cg,pair,{},&water);};
  auto first=stage({});
  CHECK(first.wetPieces==1 && wf.calls>16 && wf.minE<-.8 && wf.maxE>.8);
  wf.phase+=3.141592653589793;
  auto other=stage({});
  CHECK(other.wetPieces==1 && first.waterMomentNED[0]*other.waterMomentNED[0]<0.);
  wf.flow=25.;auto co=stage({});wf.flow=-25.;auto counter=stage({});
  CHECK(co.waterForceNED[0]*counter.waterForceNED[0]<0.);
  wf.flat=true;wf.flow=0.;
  auto a=stage({0,0,-.08}),b=QueueMeshContacts(e,{0,0,-.08},pair,{},&constant);
  CHECK(a.wetPieces==b.wetPieces && std::abs(a.wetArea-b.wetArea)<1.e-12);
  for(unsigned k=0;k<3;++k) {
    CHECK(std::abs(a.waterForceNED[k]-b.waterForceNED[k])<1.e-7);
    CHECK(std::abs(a.waterMomentNED[k]-b.waterMomentNED[k])<1.e-7);
  }
  wf.invalid=true;
  bool rejected=false;
  try {stage({});} catch(const std::invalid_argument&) {rejected=true;}
  CHECK(rejected);wf.invalid=false;
  // A dry re-query must clear the previous wet load in the SAME substep.
  CHECK(stage({0,0,-5}).wetPieces==0);
  run(e);run(control);
  CHECK(e.GetAircraft()->in.ExternalForce.Magnitude()==0.);
  CHECK(e.GetAircraft()->in.ExternalMoment.Magnitude()==0.);
  for(int k=1;k<=3;++k) {
    CHECK(e.GetPropagate()->GetVel(k)==control.GetPropagate()->GetVel(k));
    CHECK(e.GetPropagate()->GetPQR(k)==control.GetPropagate()->GetPQR(k));
  }
  // Multiple active substeps: callback clock advances with the actual FDM.
  wf.flat=false;
  for(int i=0;i<16;++i) {
    wf.expectedTime=e.GetSimTime()+e.GetDeltaT()*.5;
    CHECK(stage({}).wetPieces==1);run(e);
  }
  run(e);CHECK(e.GetAircraft()->in.ExternalForce.Magnitude()==0.);
  std::cout<<"travelling field: opposite sides wet, current reversal, midpoint time, "
              "flat parity, invalid normal and wet/dry replacement passed\n";
}
void movingExclusion(const char* path) {
  FGFDMExec e;
  setup(e,path,1./480);
  const Assembly body({box({},{.2,.2,.3})});
  const WaterPlane sea{};
  const std::vector<Triangle> patch{{{-2.,-2.,-1.},{2.,-2.,-1.},{2.,2.,-1.}},
                                    {{-2.,-2.,-1.},{2.,2.,-1.},{-2.,2.,-1.}}};
  Surface surface{}; surface.triangles=&patch; surface.excludesWater=true;
  CHECK(QueueMeshContacts(e,{0,0,-.1},body,{surface},&sea).wetPieces==0);
  surface.moving=true; surface.velocity={10.,0.,0.}; surface.elapsed=6.;
  CHECK(QueueMeshContacts(e,{0,0,-.1},body,{surface},&sea).wetPieces==1);
  const auto moved=QueueMeshContacts(e,{60.,0,-.1},body,{surface},&sea);
  CHECK(moved.wetPieces==0 && moved.waterForceNED==Vec{});

  // With no snapshot age, the triangle still moves within this substep.
  // A quarter-turn about a remote pivot at the sampling midpoint places the
  // footprint at (10,-10), not where it started at (0,0).
  FGFDMExec spin;
  setup(spin,path,.1);
  surface.pivot={10.,0.,0.}; surface.velocity={}; surface.elapsed=0.;
  surface.angularVelocity={0.,0.,3.141592653589793/.1};
  const auto rotated=QueueMeshContacts(spin,{9.5,-10.,-.1},body,{surface},&sea);
  const auto previous=QueueMeshContacts(spin,{-.5,0.,-.1},body,{surface},&sea);
  CHECK(rotated.wetPieces==0 && previous.wetPieces==1);
  std::cout<<"water exclusion follows translated and midpoint-rotated triangle footprint\n";
}
int main(int argc,char** argv) {
  try {
    CHECK(argc==2);
    waves(argv[1]);
    movingExclusion(argv[1]);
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
    // Inverse-rotated obstacle: both endpoints clear, only the moving triangle
    // sweeps across the stationary convex shape. Also exercise a pure translate.
    auto rotate=[&](Vec q,double a){
      return Vec{q[0],q[1]*std::cos(a)-q[2]*std::sin(a),q[1]*std::sin(a)+q[2]*std::cos(a)};
    };
    auto wallAt=[&](double a) {
      return Triangle{rotate(wall.a,a),rotate(wall.b,a),rotate(wall.c,a)};
    };
    CHECK(!std::isfinite(Sweep(beam,{},wallAt(angle)).t));
    CHECK(!std::isfinite(Sweep(beam,{},wallAt(-angle)).t));
    Motion moving;
    moving.angularSweep={-2.*angle,0.,0.};
    const auto rotatingTarget=SweepMoving(beam,{},wallAt(angle),moving);
    CHECK(std::abs(rotatingTarget.t-h.t)<1.e-5);
    const Hull skid=box({}, {.5,.75,.3});
    const Triangle wallPlus{{1.4,-3.,-3.},{1.4,3.,-3.},{1.4,0.,5.}};
    const Triangle wallMinus{{-1.4,-3.,-3.},{-1.4,3.,-3.},{-1.4,0.,5.}};
    CHECK(!std::isfinite(Sweep(skid,{},wallPlus).t));
    CHECK(!std::isfinite(Sweep(skid,{},wallMinus).t));
    moving={}; moving.displacement={-2.8,0.,0.};
    const auto translatingTarget=SweepMoving(skid,{},wallPlus,moving);
    CHECK(std::abs(translatingTarget.t-.9/2.8)<1.e-4);
    std::cout<<"moving_target endpoints=clear rotating_toi="<<rotatingTarget.t
      <<" translating_toi="<<translatingTarget.t<<'\n';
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
    CHECK(spin.GetPropagate()->GetVel().Magnitude()>.01);
    CHECK(spin.GetAircraft()->in.ExternalForce.Magnitude()<1.e-9);
    CHECK(spin.GetAircraft()->in.AeroForce.Magnitude()>0.);
    run(spin);
    CHECK(spin.GetAircraft()->in.ExternalForce.Magnitude()<1.e-9);
    std::cout<<"rotation_coupling impact_delta_seen=yes no_force_history=yes aero_live=yes set_dt="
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
    {
      FGFDMExec receiving;
      setup(receiving,argv[1],1./480);
      const Assembly assembly({skid});
      const std::vector<Triangle> planes{{a,b,c},{a,c,d}};
      const auto subtractDeck=QueueMeshContacts(receiving,{0,0,-.299},assembly,
        {{&planes,{},{8.,0.,0.},{},0.,.45,true}});
      CHECK(subtractDeck.movingConstraints==1 && subtractDeck.staticConstraints==0);
      CHECK(subtractDeck.forceNED[0]<0.);
      const auto addDeck=QueueMeshContacts(receiving,{0,0,-.299},assembly,
        {{&planes,{},{12.,0.,0.},{},.004,.45,true}});
      CHECK(addDeck.movingConstraints==1 && addDeck.forceNED[0]>0.);
      run(receiving);
      CHECK(receiving.GetAircraft()->in.ExternalForce.Magnitude()>1.);
      std::cout<<"deck_relative_friction slower_Fnorth="<<subtractDeck.forceNED[0]
        <<" faster_Fnorth="<<addDeck.forceNED[0]<<'\n';
    }
    {
      FGFDMExec e;
      setup(e,argv[1],1./480);
      const Assembly pair({box({0,-1,0},{.5,.5,.4}),box({0,1,0},{.5,.5,.4})});
      const WaterPlane sea{};
      const auto clear=QueueMeshContacts(e,{0,0,-2},pair,{},&sea);
      CHECK(clear.wetPieces==0 && clear.waterForceNED==Vec{});
      const auto partial=QueueMeshContacts(e,{0,0,-.2},pair,{},&sea);
      const auto deep=QueueMeshContacts(e,{0,0,.4},pair,{},&sea);
      CHECK(partial.wetPieces==2 && partial.wetArea>0 && partial.wetArea<deep.wetArea);
      CHECK(partial.waterForceNED[0]<0 && partial.waterForceNED[2]<0);
      CHECK(deep.waterForceNED[0]<partial.waterForceNED[0] && deep.waterForceNED[2]<partial.waterForceNED[2]);
      const std::vector<Triangle> dry{{{-20,-20,-1},{20,-20,-1},{20,20,-1}},
                                    {{-20,-20,-1},{20,20,-1},{-20,20,-1}}};
      const auto land=QueueMeshContacts(e,{0,0,-.2},pair,{{&dry,{},{},{},0.,.45,false,true}},&sea);
      CHECK(land.wetPieces==0);
      const auto dryAgain=QueueMeshContacts(e,{0,0,-2},pair,{},&sea);
      CHECK(dryAgain.wetPieces==0 && dryAgain.waterForceNED==Vec{});
      const auto reentry=QueueMeshContacts(e,{0,0,-.2},pair,{},&sea);
      CHECK(reentry.waterForceNED==partial.waterForceNED);
      run(e);
      CHECK(e.GetAircraft()->in.ExternalForce.Magnitude()>1.);
      std::cout<<"water_level wet_area="<<partial.wetArea<<" more_immersed="<<deep.wetArea
        <<" drag="<<partial.waterForceNED[0]<<" shore_mask=yes dry_again=yes reentry=yes\n";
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
