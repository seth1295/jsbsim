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
void setup(FGFDMExec& e,const char* path,double dt) {
  e.SetDebugLevel(0);
  e.SetRootDir(SGPath(path));
  e.SetAircraftPath(SGPath("aircraft"));
  e.SetEnginePath(SGPath("engine"));
  e.SetSystemsPath(SGPath("systems"));
  CHECK(e.LoadModel("c172p"));
  e.Setdt(dt);
  const auto c=e.GetIC();
  c->SetAltitudeASLFtIC(6000.);
  c->SetVNorthFpsIC(10./.3048);
  c->SetVDownFpsIC(.4/.3048);
  CHECK(e.RunIC());
}
void run(FGFDMExec& e) {
  const double t=e.GetSimTime();
  CHECK(e.Run());
  CHECK(std::abs(e.GetSimTime()-t-e.GetDeltaT())<1.e-9);
}

#include "contact/FGSuspensionMount.h"
#include <chrono>
#include <sstream>
#include <cstdlib>
#include <fstream>
#include <new>

static thread_local bool measuring=false;
static thread_local size_t allocations=0;
void* operator new(size_t n) {
  if(measuring)++allocations;
  if(void* p=std::malloc(n?n:1))return p;
  throw std::bad_alloc();
}
void operator delete(void* p) noexcept {std::free(p);}
void operator delete(void* p,size_t) noexcept {std::free(p);}
void* operator new[](size_t n){return ::operator new(n);}
void operator delete[](void* p) noexcept {std::free(p);}
void operator delete[](void* p,size_t) noexcept {std::free(p);}

using namespace JSBSim::Suspension;
LegParams definition(){

  LegParams p{}; p.wheel={0,0,.9}; p.trunnion={0,0,.4}; p.unsprung=25;
  p.stroke=.25; p.area=.003; p.p1=2e5; p.l1=.4; p.n=1.3;
  p.radius=.4; p.rimRadius=.28; p.section=.12;
  p.k1=1.6e5; p.k3=1e6; p.ct=1000; p.rimK=4e5;
  p.cComp=150; p.cReb=120; p.cLin=250;
  p.kTop=1e5; p.cTop=800; p.kBottom=5e5; p.cBottom=800;
  p.meterStart=1; p.meterEnd=1; p.alphaSat=.4;
  p.muRoll=.01; p.muSide=.5; p.muMax=.7;
  p.limit=1e6; p.ultimateFactor=2; p.burstFrac=1.5; p.burstSide=1e6;

  return p;
}
void stage(Mount& m,int& calls) {
  Snapshot ss{};
  ss.designWeightLb=2400;
  StepInput leg{};
  leg.surfaceKind=1;
  leg.planePointNed={0,0,1.28};
  ss.legs.push_back(leg);
  m.Stage(std::move(ss),[&calls](const Mount&){++calls;});
}
#ifdef JSBSIM_STRUCTURAL_CONTACT
struct Mock final : Structural::Provider {
  bool enabled=false, opened=false, valid=true;
  unsigned calls=0, changes=0;
  Structural::Batch last;
  bool IsOpen(Structural::Id id)const noexcept override {return id==102 && opened;}
  void Commit(Structural::Id step,double dt,const Structural::Batch& b) noexcept override {
    ++calls;
    valid=valid && step==calls && dt==1./480 && !b.overflow;
    last=b;
    for(unsigned i=0;i<b.count;++i)
      if(enabled && b.items[i].component==102 && b.items[i].wetArea>0 && !opened){
        opened=true;
        ++changes;
      }
  }
};
#endif
using XYZ=JSBSim::SweptContact::Vec;
Assembly four(bool reverse=false,XYZ shift={}) {
  std::vector<Hull> pieces;
  for(int i=0;i<4;i++){
    auto h=box({(i<2?-.8:.8)-shift[0],(i%2?-1.:1.)-shift[1],-shift[2]}, {.5,.5,.4});
#ifdef JSBSIM_STRUCTURAL_CONTACT
    h.componentId=101+i;
#endif
    pieces.push_back(std::move(h));
  }
  if(reverse)std::reverse(pieces.begin(),pieces.end());
  return Assembly(std::move(pieces));
}
std::string sample(const char* path,int mode){
  FGFDMExec e;
  setup(e,path,1./480);
  auto mount=std::make_shared<Mount>(std::vector<LegParams>{definition()});
  e.SetSuspensionMount(mount);
  auto pieces=four();
  WaterPlane sea{};
  int calls=0;
#ifdef JSBSIM_STRUCTURAL_CONTACT
  auto mock=std::make_shared<Mock>();
  mock->enabled=mode>=2;
  if(mode)e.GetStructuralContact().Bind(mock);
#endif
  std::ostringstream trace;
  trace<<std::setprecision(17);
  std::vector<double> timings;
  timings.reserve(1024);
  size_t count=0;
  for(int i=0;i<1056;i++){
    stage(*mount,calls);
    auto start=std::chrono::steady_clock::now();
    allocations=0; measuring=true;
    if(mode==3) {
      QueueMeshContacts(e,{0,0,-.2},pieces,{},&sea);
      QueueMeshContacts(e,{0,0,-.2},pieces,{},&sea);
    }
    auto c=QueueMeshContacts(e,{0,0,-.2},pieces,{},&sea);

    run(e);
    measuring=false;
    auto elapsed=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();
    if(i>=32){timings.push_back(elapsed);count+=allocations;}
    CHECK(calls==i+1);
#ifdef JSBSIM_STRUCTURAL_CONTACT
    if(mode){
      CHECK(mock->valid && mock->calls==unsigned(i+1));
      CHECK(mock->changes==unsigned(mode>=2));
    }
#endif
    if(i<16){
      CHECK(c.wetPieces==4);
      const auto p=e.GetPropagate();
      trace<<i;
      for(int j=1;j<=3;j++){
        trace<<' '<<c.waterForceNED[j-1]<<' '<<c.waterMomentNED[j-1]
             <<' '<<p->GetVel(j)<<' '<<p->GetPQR(j)
             <<' '<<e.GetAircraft()->in.ExternalForce(j)<<' '<<e.GetAircraft()->in.ExternalMoment(j);
      }
      trace<<' '<<p->GetAltitudeASL()<<' '<<p->GetLatitude()<<' '<<p->GetLongitude()<<'\n';
      const auto local=p->GetTl2b();
      auto convert=[&](XYZ a){return local*FGColumnVector3(a[0],a[1],a[2]);};
      auto df=e.GetAircraft()->in.ExternalForce-mount->Force()-convert(c.waterForceNED)/4.4482216152605;
      auto dm=e.GetAircraft()->in.ExternalMoment-mount->Moment()-convert(c.waterMomentNED)/(4.4482216152605*.3048);
      if(df.Magnitude()>1e-7||dm.Magnitude()>1e-7)std::cerr<<"step="<<i<<" residual="<<df.Magnitude()<<","<<dm.Magnitude()<<"\n";
      CHECK(df.Magnitude()<1e-7 && dm.Magnitude()<1e-7);
      if(!i)CHECK(mount->Force().Magnitude()>0 && convert(c.waterForceNED).Magnitude()>0);
    }
  }
  std::sort(timings.begin(),timings.end());
  std::cout<<"mode="<<mode<<" median_us="<<timings[512]<<" p95_us="<<timings[972]
           <<" allocations="<<count<<"/1024\n";
  return trace.str();
}
#ifdef JSBSIM_STRUCTURAL_CONTACT
Structural::Batch first(const char* path,bool reverse,XYZ offset){
  FGFDMExec e;
  setup(e,path,1./480);
  auto mock=std::make_shared<Mock>();
  e.GetStructuralContact().Bind(mock);
  auto pieces=four(reverse,offset);
  WaterPlane sea{};
  sea.cgFRD=offset;
  QueueMeshContacts(e,{offset[0],offset[1],-.2+offset[2]},pieces,{},&sea);
  CHECK(!mock->calls);
  run(e);
  CHECK(mock->last.count==4);
  return mock->last;
}
void replacement(const char* path) {
  enum Mode { Suspended, Held, NoWater };
  for(auto mode:{Suspended,Held,NoWater}) {
    FGFDMExec e,control;
    setup(e,path,1./480); setup(control,path,1./480);
    auto mock=std::make_shared<Mock>(); mock->enabled=true;
    e.GetStructuralContact().Bind(mock);
    auto pieces=four();
    WaterPlane sea{};
    const std::vector<Triangle> wall{{{1.31,-5.,-5.},{1.31,5.,-5.},{1.31,0.,5.}}};
    Surface solid{}; solid.triangles=&wall;
    const auto wet=QueueMeshContacts(e,{0,0,-.2},pieces,{solid},&sea);
    CHECK(wet.wetPieces==4 && wet.constraints>0);
    if(mode==Suspended)e.SuspendIntegration();
    if(mode==Held)e.Hold();
    // No intervening inactive Run: the replacement itself must invalidate
    // the pending wet load, observation batch and queued hard impact.
    const auto dry=QueueMeshContacts(e,{0,0,-4.},pieces,{},mode==NoWater?nullptr:&sea);
    CHECK(dry.wetPieces==0 && dry.constraints==0);
    if(mode==Suspended)e.ResumeIntegration();
    if(mode==Held)e.Resume();
    run(e); run(control);
    CHECK(e.GetAircraft()->in.ExternalForce.Magnitude()==0.);
    CHECK(e.GetAircraft()->in.ExternalMoment.Magnitude()==0.);
    CHECK(mock->calls==1 && mock->last.count==0 && !mock->opened);
    CHECK(e.GetPropagate()->GetVel()==control.GetPropagate()->GetVel());
    CHECK(e.GetPropagate()->GetPQR()==control.GetPropagate()->GetPQR());
  }
  std::cout<<"PASS held, suspended and null-water replacement discard pending load, impulse and observations\n";
}
void boundaries(const char* path){
  auto a=first(path,false,{}),b=first(path,true,{}),c=first(path,false,{.4,-.7,0});
  for(unsigned i=0;i<4;i++){
    CHECK(a.items[i].component==101+i && b.items[i].component==101+i && c.items[i].component==101+i);
    CHECK(a.items[i].pointFRD==b.items[i].pointFRD);
    for(int j=0;j<3;j++)CHECK(std::abs(a.items[i].pointFRD[j]-c.items[i].pointFRD[j])<1e-8);
    CHECK(std::abs(a.items[i].pointFRD[0]-(i<2?-.8:.8))<1e-8);
    CHECK(std::abs(a.items[i].pointFRD[1]-(i%2?-1.:1.))<1e-8);
  }
  FGFDMExec e;
  setup(e,path,1./480);
  auto mock=std::make_shared<Mock>();
  mock->enabled=true;
  e.GetStructuralContact().Bind(mock);
  auto pieces=four();
  WaterPlane sea{};
  auto queue=[&](double z=-.2){return QueueMeshContacts(e,{0,0,z},pieces,{},&sea);};
  queue(); e.Hold(); CHECK(e.Run()); CHECK(!mock->calls);
  e.Resume(); run(e); CHECK(mock->calls==1 && !mock->last.count);
  queue(); e.SuspendIntegration(); CHECK(e.Run()); e.ResumeIntegration();
  CHECK(mock->calls==1 && !mock->opened);
  queue(); queue(-4); run(e); CHECK(mock->calls==2 && !mock->last.count);
  queue(); queue(); queue();
  CHECK(!mock->IsOpen(102) && mock->calls==2);
  run(e);
  CHECK(mock->calls==3 && mock->last.count==4 && mock->changes==1);
  CHECK(e.GetStructuralContact().Current()->IsOpen(102));
  for(int i=0;i<16;i++){queue();queue();run(e);}
  queue(-4);run(e);queue();run(e);
  CHECK(mock->valid && mock->changes==1 && mock->calls==21);
  Structural::Batch batch;
  for(unsigned i=1;i<=65;i++)batch.Add({i,{},{},1.});
  CHECK(batch.overflow && batch.count==64);
  batch={};
  batch.Add({7,{},{},2.});batch.Add({7,{},{},1.});
  CHECK(batch.count==1 && batch.items[0].wetArea==2.);
  std::cout<<"PASS shifted CG, reordered pieces, hold, suspended integration, duplicate queues, continuous contact and re-entry\n";
}
#endif
void disabledGear(const char* path) {
  FGFDMExec e;
  setup(e,path,1./480);
  auto mount=std::make_shared<Mount>(std::vector<LegParams>{definition()});
  e.SetSuspensionMount(mount);
  std::vector<Triangle> floor{{{-10,-10,1.28},{10,-10,1.28},{0,10,1.28}}};
  Surface surface{}; surface.triangles=&floor;
  // A disabled leg ignores a real floor. A deployed wheel with a missed
  // mesh probe has the same reaction as an explicitly airborne leg.
  for(auto kind:{Disabled,Airborne,FixedSupport}) {
    Snapshot snap{};
    snap.designWeightLb=2400.;
    snap.legs.resize(1);
    snap.legs.front().surfaceKind=kind;
    snap.sampleMeshes=kind!=Airborne;
    if(kind==Disabled)snap.surfaces={surface};
    if(kind==FixedSupport)mount->Repair();
    mount->Stage(std::move(snap));
    run(e);
    CHECK(mount->ContactKinds().front()==0 && mount->States().front().tyreN==0.);
    if(kind==Disabled) {
      CHECK(mount->Force().Magnitude()==0. && mount->Moment().Magnitude()==0.);
      CHECK(e.GetAircraft()->in.ExternalForce.Magnitude()==0.);
      CHECK(e.GetAircraft()->in.ExternalMoment.Magnitude()==0.);
      CHECK(mount->States().front().s==0.);
    } else {
      CHECK(mount->Force().Magnitude()>1.);
      CHECK(mount->States().front().s!=0.);
      CHECK((e.GetAircraft()->in.ExternalForce-mount->Force()).Magnitude()==0.);
      CHECK((e.GetAircraft()->in.ExternalMoment-mount->Moment()).Magnitude()==0.);
    }
  }
  std::cout<<"PASS disabled wheel on valid floor, explicit airborne leg, active leg without mesh support\n";
}
void sharedFloor(const char* path) {
  // Stock gear is clear of the physical ground; the synthetic raised floor
  // is visible to the native mount and body only. Body hull omits wheels.
  for(bool moving:{false,true}) {
    FGFDMExec e;setup(e,path,1./480);
    auto mount=std::make_shared<Mount>(std::vector<LegParams>{definition()});
    e.SetSuspensionMount(mount);
    Assembly body({box({0,0,0},{.3,.3,.2})});
    std::vector<Triangle> mesh{{{-10,-10,1.28},{10,-10,1.28},{10,10,1.28}},
                               {{-10,-10,1.28},{10,10,1.28},{-10,10,1.28}}};
    Surface surface{};surface.triangles=&mesh;surface.moving=moving;
    if(moving)surface.velocity={2.,0.,0.};
    Snapshot ss{};ss.designWeightLb=2400.;ss.sampleMeshes=true;
    ss.surfaces={surface};ss.legs.resize(1);ss.legs[0].surfaceKind=3;
    int calls=0;mount->Stage(std::move(ss),[&](const Mount&){++calls;});
    auto hull=QueueMeshContacts(e,{},body,{surface});
    run(e);
    CHECK(hull.constraints==0 && !e.GetGroundReactions()->GetWOW());
    CHECK(calls==1 && mount->ContactKinds()[0]==(moving?1:3));
    CHECK(mount->Force().Magnitude()>1.);
    CHECK((e.GetAircraft()->in.ExternalForce-mount->Force()).Magnitude()<1e-8);
    CHECK((e.GetAircraft()->in.ExternalMoment-mount->Moment()).Magnitude()<1e-8);
    run(e);CHECK(calls==1 && mount->Force().Magnitude()==0.);
    CHECK(e.GetAircraft()->in.ExternalForce.Magnitude()==0.);
    CHECK(e.GetAircraft()->in.ExternalMoment.Magnitude()==0.);
  }
  std::cout<<"PASS shared static/moving floor: wheels only, exactly one load, no stale load\n";
}
int main(int argc,char** argv)try{
  CHECK(argc>=2);
  sharedFloor(argv[1]);
  disabledGear(argv[1]);
  auto baseline=sample(argv[1],0);
  if(argc>2){std::ofstream file(argv[2]);file<<baseline;file.close();CHECK(file.good());}
  if(argc>3){
    std::ifstream old(argv[3]);
    CHECK(old.good());
    std::ostringstream text;
    text<<old.rdbuf();
    CHECK(baseline==text.str());
    std::cout<<"PASS reference trace (16 steps)\n";
  }
#ifdef JSBSIM_STRUCTURAL_CONTACT
  CHECK(sample(argv[1],1)==baseline);
  CHECK(sample(argv[1],2)==baseline);
  CHECK(sample(argv[1],3)==baseline);
  boundaries(argv[1]);
  replacement(argv[1]);
#endif
  std::cout<<"PASS\n";
}catch(const std::exception& err){std::cerr<<"FAIL "<<err.what()<<'\n';return 1;}
