// SPDX-License-Identifier: LGPL-2.1-or-later
#include "FGSuspensionMount.h"
#include "../FGFDMExec.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace JSBSim::Suspension {
namespace {
constexpr double eps=1.e-9, ft=.3048, in=.0254, lbf=4.4482216152605;
using W=SweptContact::Vec;
Vec v(W a){return {a[0],a[1],a[2]};}
Vec add(Vec a,Vec b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
Vec sub(Vec a,Vec b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
Vec mul(Vec a,double b){return {a.x*b,a.y*b,a.z*b};}
double dot(Vec a,Vec b){return a.x*b.x+a.y*b.y+a.z*b.z;}
Vec cross(Vec a,Vec b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
double norm(Vec a){return std::sqrt(dot(a,a));}
Vec unit(Vec a){return mul(a,1./norm(a));}
FGColumnVector3 fg(Vec a){return {a.x,a.y,a.z};}
Mat fromEuler(double phi,double theta,double psi) {
  const double cf=std::cos(phi),sf=std::sin(phi),ct=std::cos(theta),st=std::sin(theta),cp=std::cos(psi),sp=std::sin(psi);
  return {{{ct*cp,sf*st*cp-cf*sp,cf*st*cp+sf*sp},{ct*sp,sf*st*sp+cf*cp,cf*st*sp-sf*cp},{-st,sf*ct,cf*ct}}};
}
Vec move(Vec point,const SweptContact::Surface& s) {
  if(!s.moving)return point;
  const auto pivot=v(s.pivot);
  const auto omega=v(s.angularVelocity);
  const double speed=norm(omega);
  Vec offset=sub(point,pivot);
  if(speed>eps) {
    const auto a=mul(omega,1./speed);
    const double c=std::cos(speed*s.elapsed),sin=std::sin(speed*s.elapsed);
    offset=add(add(mul(offset,c),mul(cross(a,offset),sin)),mul(a,(1.-c)*dot(a,offset)));
  }
  return add(add(pivot,mul(v(s.velocity),s.elapsed)),offset);
}
struct WheelPlane {double fraction=2.;Vec point{},normal{0.,0.,-1.},velocity{};int kind=0;};
WheelPlane sample(const std::vector<SweptContact::Surface>& surfaces,Vec start,Vec delta) {
  WheelPlane best;
  for(const auto& s:surfaces) {
    if(!s.triangles)continue;
    for(const auto& t:*s.triangles) {
      const Vec a=move(v(t.a),s), b=move(v(t.b),s), c=move(v(t.c),s);
      const Vec e1=sub(b,a),e2=sub(c,a);
      const Vec n0=cross(e1,e2);
      if(norm(n0)<eps)continue;
      Vec n=unit(n0);
      if(n.z>0.)n=mul(n,-1.);
      // Existing wheel support rejects steep vertical/sheared faces.
      // The hull module can still contact them.
      if(n.z>-.50||dot(n,delta)>=-eps)continue;
      const double f=dot(n,sub(a,start))/dot(n,delta);
      if(f<0.||f>1.||f>=best.fraction)continue;
      const Vec p=add(start,mul(delta,f)), ap=sub(p,a);
      const double d00=dot(e1,e1),d01=dot(e1,e2),d11=dot(e2,e2);
      const double d20=dot(ap,e1),d21=dot(ap,e2),den=d00*d11-d01*d01;
      if(den<eps*eps)continue;
      const double u=(d11*d20-d01*d21)/den,v0=(d00*d21-d01*d20)/den;
      if(u<-1.e-8||v0<-1.e-8||u+v0>1.+1.e-8)continue;
      const Vec pvt=add(v(s.pivot),mul(v(s.velocity),s.elapsed));
      const Vec velocity=s.moving?add(v(s.velocity),cross(v(s.angularVelocity),sub(p,pvt))):Vec{};
      best={f,p,n,velocity,s.moving?MovingSupport:FixedSupport};
    }
  }
  return best;
}
}

Mount::Mount(std::vector<LegParams> definitions)
  : definitions_(std::move(definitions)),states_(definitions_.size()),
    kinds_(definitions_.size()),damping_(definitions_.size()) {
  if(definitions_.empty())throw std::invalid_argument("empty suspension configuration");
}

void Mount::Stage(Snapshot s,std::function<void(const Mount&)> observer) {
  if(s.legs.size()!=states_.size()||!std::isfinite(s.designWeightLb)||s.designWeightLb<=0.)
    throw std::invalid_argument("invalid suspension snapshot");
  next_=std::move(s);observer_=std::move(observer);pending_=true;
}

void Mount::Advance(FGFDMExec& e,bool enabled) {
  force_.InitMatrix();moment_.InitMatrix();
  if(!pending_)return;
  pending_=false;
  if(!enabled){observer_={};return;}
  const auto prop=[&](const char* property){return e.GetPropertyValue(property);};
  const Mat attitude=fromEuler(prop("attitude/phi-rad"),prop("attitude/theta-rad"),prop("attitude/psi-rad"));
  const Vec rates{prop("velocities/p-rad_sec"),prop("velocities/q-rad_sec"),prop("velocities/r-rad_sec")};
  const Vec speed{ft*prop("velocities/v-north-fps"),ft*prop("velocities/v-east-fps"),ft*prop("velocities/v-down-fps")};
  const double t=e.GetSimTime(),dt=e.GetDeltaT();
  const double wt=prop("inertia/weight-lbs"),scale=wt>1.?wt/next_.designWeightLb:1.;
  for(std::size_t i=0;i<definitions_.size();++i) {
    const auto& leg=definitions_[i];
    auto input=next_.legs[i];
    input.bodyToNed=attitude;
    input.bodyRates=rates;
    input.cgVelocityNed=speed;
    input.dt=dt;
    input.simTime=t;
    if(next_.sampleMeshes&&input.surfaceKind!=Disabled) {
      const Vec cg=v(next_.cgNed),down=attitude.mul({0.,0.,1.});
      const Vec wheel=add(cg,attitude.mul(add(leg.wheel,input.attachmentOffsetBody)));
      const double reach=leg.radius+1.;
      const auto plane=sample(next_.surfaces,sub(wheel,mul(down,2.5)),mul(down,2.5+reach));
      if(plane.kind) {
        input.planePointNed=sub(plane.point,cg);
        input.planeNormalNed=plane.normal;
        input.planeVelocityNed=plane.velocity;
        input.surfaceKind=plane.kind;
        input.displacementNed={};
        input.elapsed=0.;
      } else if(input.surfaceKind!=PlaneFallback) input.surfaceKind=Airborne;
    }
    const auto load=StepLeg(leg,states_[i],input);
    kinds_[i]=load.supported?input.surfaceKind:Disabled;
    damping_[i]=load.dampingN;
    const auto f=fg(mul(attitude.tmul(load.forceNed),scale/lbf));
    force_+=f;
    moment_+=(fg(mul(load.pointBody,1./ft))*f);
  }
  if(observer_)observer_(*this);
  observer_={};
}
void Mount::ClearPeaks() {
  for(auto& state:states_) {state.peak=state.peakS=0.;state.bottomed=0;}
}
void Mount::Repair() {
  std::fill(states_.begin(),states_.end(),LegState{});
  std::fill(kinds_.begin(),kinds_.end(),0);
  std::fill(damping_.begin(),damping_.end(),0.);
}
}
