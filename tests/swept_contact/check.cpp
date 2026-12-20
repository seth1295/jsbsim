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
std::vector<Triangle> pad(double n0,double n1,double e0,double e1,double d=0.) {
  const Vec a{n0,e0,d},b{n1,e0,d},c{n1,e1,d},e{n0,e1,d};
  return {{a,b,c},{a,c,e}};
}
std::vector<Triangle> joined(std::vector<Triangle> left,const std::vector<Triangle>& right) {
  left.insert(left.end(),right.begin(),right.end());return left;
}
void terrainTileSeams(const char* path) {
  auto level=[&](FGFDMExec& model) {
    setup(model,path,1./480);
    const auto ic=model.GetIC();
    ic->SetVNorthFpsIC(0.);ic->SetVDownFpsIC(0.);
    ic->SetPhiDegIC(0.);ic->SetThetaDegIC(0.);ic->SetPsiDegIC(0.);
    CHECK(model.RunIC());
  };
  const Assembly body({box({},{.5,.75,.3})});
  const auto left=pad(-2.,2.,-2.,0.),right=pad(-2.,2.,0.,2.);
  const auto packed=joined(left,right);
  auto reverseTriangles=packed;std::reverse(reverseTriangles.begin(),reverseTriangles.end());
  const auto reversedLeft=std::vector<Triangle>(left.rbegin(),left.rend());
  const auto reversedRight=std::vector<Triangle>(right.rbegin(),right.rend());
  FGFDMExec e;level(e);
  auto sample=[&](Vec cg,const std::vector<Surface>& surfaces){return QueueMeshContacts(e,cg,body,surfaces);};
  auto near=[&](const ContactStats& a,const ContactStats& b) {
    CHECK(a.constraints==1 && b.constraints==1 && a.staticConstraints==1 && b.staticConstraints==1);
    for(unsigned i=0;i<3;++i) {
      CHECK(std::abs(a.forceNED[i]-b.forceNED[i])<1.e-7);
      CHECK(std::abs(a.momentNED[i]-b.momentNED[i])<1.e-7);
    }
  };
  for(double offset:{0.,-.2,.2}) {
    const Vec cg{0.,offset,-.295}; // 5 mm of supported contact
    const auto one=sample(cg,{{&packed}});
    if(one.constraints!=1 || one.forceNED[2]>=-1000.)
      std::cerr<<"packed E="<<offset<<" n="<<one.constraints<<" Fdown_N="<<one.forceNED[2]<<'\n';
    CHECK(one.constraints==1 && one.forceNED[2]<-1000.);
    for(const auto& order:std::vector<std::vector<Surface>>{
         {{&left},{&right}},{{&reversedRight},{&reversedLeft}},{{&reverseTriangles}}}) {
      const auto tiles=sample(cg,order);
      if(tiles.constraints!=1)
        std::cerr<<"seam mismatch at E="<<offset<<" packed="<<one.constraints<<","<<one.forceNED[2]<<","<<one.momentNED[0]
                 <<" tiled="<<tiles.constraints<<","<<tiles.forceNED[2]<<","<<tiles.momentNED[0]<<'\n';
      CHECK(tiles.constraints==1 && tiles.staticConstraints==1);
      CHECK(tiles.forceNED==one.forceNED && tiles.momentNED==one.momentNED);
    }
    std::cout<<"tile offset_m="<<offset<<" support count="<<one.constraints
             <<" Fdown_N="<<one.forceNED[2]<<" roll_Nm="<<one.momentNED[0]<<'\n';
  }
  const Vec cg{0.,0.,-.295};
  const auto base=sample(cg,{{&packed}});
  const auto diagonal=pad(-2.,2.,-2.,2.);
  const std::vector<Triangle> diagA{diagonal[0]},diagB{diagonal[1]};
  near(base,sample(cg,{{&diagA},{&diagB}}));
  // The right side splits a long left tile edge at N=0: a T-junction.
  const auto upper=pad(-2.,0.,0.,2.),lower=pad(0.,2.,0.,2.);
  near(base,sample(cg,{{&lower},{&left},{&upper}}));

  // Check the same staged body wrench, not only return-value diagnostics.
  FGFDMExec control;level(control);
  QueueMeshContacts(control,cg,body,{{&packed}});
  sample(cg,{{&right},{&left}});
  run(control);run(e);
  CHECK(e.GetAircraft()->in.ExternalForce==control.GetAircraft()->in.ExternalForce);
  CHECK(e.GetAircraft()->in.ExternalMoment==control.GetAircraft()->in.ExternalMoment);

  const auto nearSide=pad(-2.,2.,-2.,-.02),farSide=pad(-2.,2.,.02,2.);
  const auto gap=joined(nearSide,farSide);
  // Single faces isolate the physical step from any internal diagonals.
  const std::vector<Triangle> lowerStep{{{-3.,0.,0.},{3.,0.,0.},{0.,-3.,0.}}};
  const std::vector<Triangle> upperStep{{{-3.,0.,-.002},{0.,3.,-.002},{3.,0.,-.002}}};
  const auto pointLeft=pad(-2.,0.,-2.,0.),pointRight=pad(0.,2.,0.,2.);
  const auto point=joined(pointLeft,pointRight);
  const auto sharesRemoteEdge=std::vector<Triangle>{{{0.,0.,0.},{1.,0.,0.},{7.,-1.5,0.}},
                                                   {{1.,0.,0.},{0.,0.,0.},{7.,1.5,0.}}};
  Surface normal{&left},slippery{&right};slippery.friction=.1;
  Surface movingA{&left},movingB{&right};
  movingA.moving=movingB.moving=true; // same velocity, but independent motion owners
  auto separate=[&](const char* name,Vec at,const std::vector<Surface>& surfaces,bool moving=false) {
    FGFDMExec fresh;level(fresh);
    const auto loads=QueueMeshContacts(fresh,at,body,surfaces);
    if(loads.constraints!=2)std::cerr<<name<<" constraints="<<loads.constraints<<'\n';
    CHECK(loads.constraints==2);
    CHECK(loads.movingConstraints==(moving?2:0) && loads.staticConstraints==(moving?0:2));
  };
  separate("gap in one record",cg,{{&gap}});
  separate("gap in two records",cg,{{&nearSide},{&farSide}});
  separate("step",cg,{{&lowerStep},{&upperStep}});
  separate("point-only join",cg,{{&point}});
  separate("shared edge outside contact", {3.,0.,-.295},{{&sharesRemoteEdge}});
  separate("material boundary",cg,{normal,slippery});
  separate("independent moving contact",cg,{movingA,movingB},true);
  Surface movingTogether{&packed};movingTogether.moving=true;
  const auto moving=sample(cg,{movingTogether});
  CHECK(moving.constraints==1 && moving.movingConstraints==1);

  std::cout<<"terrain seams: exact staged/load order parity, diagonal and T-junction, "
              "gap/step/point/remote-edge/material/motion distinctions passed\n";
}
void tiledTouchdown(const char* path) {
  const Assembly body({box({},{.5,.75,.3})});
  const auto left=pad(-2.,2.,-2.,0.),right=pad(-2.,2.,0.,2.);
  const auto packed=joined(left,right);
  const auto reversedLeft=std::vector<Triangle>(left.rbegin(),left.rend());
  const auto reversedRight=std::vector<Triangle>(right.rbegin(),right.rend());
  const std::vector<std::vector<Triangle>> facets{{packed[0]},{packed[1]},{packed[2]},{packed[3]}};
  const std::vector<Surface> onePerRecord{{&facets[2]},{&facets[0]},{&facets[3]},{&facets[1]}};
  struct Touchdown {ContactStats contact; FGColumnVector3 velocity,rates;};
  auto drop=[&](Vec cg,const std::vector<Surface>& terrain) {
    FGFDMExec e;setup(e,path,1./480.);
    auto ic=e.GetIC();
    ic->SetVNorthFpsIC(0.);ic->SetVDownFpsIC(15./.3048);
    ic->SetPhiDegIC(0.);ic->SetThetaDegIC(0.);ic->SetPsiDegIC(0.);
    CHECK(e.RunIC());
    const auto stats=QueueMeshContacts(e,cg,body,terrain);
    // This must be a real swept arrival, not a supported t=0 load.
    CHECK(stats.earliest>.60 && stats.earliest<.68);
    run(e);
    CHECK(e.GetAircraft()->in.ExternalForce.Magnitude()==0.);
    CHECK(e.GetAircraft()->in.ExternalMoment.Magnitude()==0.);
    return Touchdown{stats,e.GetPropagate()->GetVel(),e.GetPropagate()->GetPQR()};
  };
  for(double offset:{0.,-.2,.2}) {
    const Vec cg{0.,offset,-.32}; // 20 mm clear at t=0
    const auto one=drop(cg,{{&packed}});
    CHECK(one.contact.constraints==1 && one.contact.staticConstraints==1);
    CHECK(std::abs(one.velocity(3))<1.);
    if(!offset)CHECK(std::abs(one.rates(1))<1.e-4);
    for(const auto& order:std::vector<std::vector<Surface>>{
        {{&left},{&right}},{{&reversedRight},{&reversedLeft}},onePerRecord}) {
      const auto two=drop(cg,order);
      std::cout<<"hard touchdown E="<<offset<<" at fraction="<<two.contact.earliest
               <<" constraints packed/tiled="<<one.contact.constraints<<'/'<<two.contact.constraints
               <<" vD_ft_s="<<one.velocity(3)<<'/'<<two.velocity(3)
               <<" p_rad_s="<<one.rates(1)<<'/'<<two.rates(1)<<'\n';
      CHECK(two.contact.constraints==1 && two.contact.staticConstraints==1);
      CHECK(two.contact.earliest==one.contact.earliest);
      CHECK(two.contact.forceNED==one.contact.forceNED && two.contact.momentNED==one.contact.momentNED);
      CHECK(two.velocity==one.velocity && two.rates==one.rates);
    }
  }

  const Vec cg{0.,0.,-.32};
  Surface leftSurface{&left},differentFriction{&right};
  differentFriction.friction=.1;
  const auto mu=drop(cg,{leftSurface,differentFriction});
  CHECK(mu.contact.constraints==2);
  Surface movingA{&left},movingB{&right};
  movingA.moving=movingB.moving=true;
  const auto independent=drop(cg,{movingA,movingB});
  CHECK(independent.contact.constraints==2 && independent.contact.movingConstraints==2);
  const auto gappedLeft=pad(-2.,2.,-2.,-.02),gappedRight=pad(-2.,2.,.02,2.);
  const auto gapped=joined(gappedLeft,gappedRight);
  CHECK(drop(cg,{{&gapped}}).contact.constraints==2);
  // Right tile is lower: independent TOIs, not a coplanar manifold.
  const auto lower=pad(-2.,2.,0.,2.,.002);
  CHECK(drop(cg,{{&left},{&lower}}).contact.constraints==2);
  std::cout<<"hard touchdown tiling/order and material/motion/gap/arrival separation passed\n";
}
int main(int argc,char** argv) {
  try {
    CHECK(argc==2);
    waves(argv[1]);
    movingExclusion(argv[1]);
    terrainTileSeams(argv[1]);
    tiledTouchdown(argv[1]);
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
