// SPDX-License-Identifier: LGPL-2.1-or-later
#include "FGSweptContact.h"
#include "../FGFDMExec.h"
#include "../models/FGMassBalance.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <tuple>
#include <stdexcept>

namespace JSBSim::SweptContact {
namespace {
constexpr double eps=1.e-9, skin=1.e-4, ft=.3048, slug=14.5939029372, lbf=4.4482216152605;
constexpr double inf=std::numeric_limits<double>::infinity();
Vec add(Vec a,Vec b){return {a[0]+b[0],a[1]+b[1],a[2]+b[2]};}
Vec sub(Vec a,Vec b){return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
Vec mul(Vec a,double s){return {a[0]*s,a[1]*s,a[2]*s};}
double dot(Vec a,Vec b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
Vec cross(Vec a,Vec b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
double mag(Vec a){return std::sqrt(dot(a,a));}
Vec unit(Vec a){return mul(a,1./mag(a));}
Vec vec(const FGColumnVector3& a){return {a(1),a(2),a(3)};}
FGColumnVector3 fg(Vec a){return {a[0],a[1],a[2]};}
void finite(Vec a){ if(!std::isfinite(dot(a,a))) throw std::invalid_argument("nonfinite coordinate"); }

struct CompiledHull {
  const Hull& mesh;
  double radius=0., volume=0.;
  std::vector<Vec> edges, normals;
  explicit CompiledHull(const Hull& hull):mesh(hull) {
    if(hull.vertices.size()<4||hull.faces.size()<4)
      throw std::invalid_argument("hull must be a closed outward convex polyhedron");
    auto axisUnique=[](std::vector<Vec>& axes, Vec n) {
      if(std::none_of(axes.begin(),axes.end(),[&](Vec v){return std::abs(dot(n,v))>1.-1.e-12;}))
        axes.push_back(n);
    };
    for(Vec p:hull.vertices){ finite(p); radius=std::max(radius,mag(p)); }
    struct Edge { Vec normal; int count=0, winding=0; bool seam=false; };
    std::map<std::pair<unsigned,unsigned>,Edge> topology;
    for(Face f:hull.faces) {
      for(auto i:f) if(i>=hull.vertices.size()) throw std::invalid_argument("face index out of range");
      auto a=hull.vertices[f[0]], b=hull.vertices[f[1]], c=hull.vertices[f[2]];
      Vec n=cross(sub(b,a),sub(c,a));
      if(mag(n)<eps) throw std::invalid_argument("degenerate hull face");
      volume+=dot(a,cross(b,c))/6.;
      n=unit(n);
      double hi=-inf,lo=inf;
      for(Vec p:hull.vertices) {
        double x=dot(n,sub(p,a));hi=std::max(hi,x);lo=std::min(lo,x);
      }
      if(hi>1.e-7||lo>-1.e-9) throw std::invalid_argument("nonconvex, zero-volume or inward hull");
      axisUnique(normals,n);
      for(int i=0;i<3;++i) {
        unsigned u=f[i],v=f[(i+1)%3];
        auto& e=topology[{std::min(u,v),std::max(u,v)}];
        if(e.count&&dot(n,e.normal)>1.-1.e-12)e.seam=true;
        e.normal=n;++e.count;e.winding+=u<v?1:-1;
      }
    }
    for(const auto& item:topology) {
      if(item.second.count!=2||item.second.winding)
        throw std::invalid_argument("hull is not an oriented closed mesh");
      if(!item.second.seam)
        axisUnique(edges,unit(sub(hull.vertices[item.first.first],hull.vertices[item.first.second])));
    }
  }
};

struct Target {
  std::array<Vec,3> p, edges;
  Vec n;
  explicit Target(const Triangle& t):p{t.a,t.b,t.c},edges{sub(t.b,t.a),sub(t.c,t.b),sub(t.a,t.c)} {
    for(Vec v:p) finite(v);
    const auto a=cross(edges[0],edges[1]);
    if(mag(a)<eps)throw std::invalid_argument("degenerate terrain triangle");
    n=unit(a);
    for(Vec& e:edges)e=unit(e);
  }
};
struct Pose {
  const Motion& m;
  Vec origin,axis;
  double c=1,s=0;
  Pose(const Motion& motion,double t):m(motion),origin(add(m.origin,mul(m.displacement,t))) {
    double rad=mag(m.angularSweep);
    if(rad>eps){axis=mul(m.angularSweep,1./rad);c=std::cos(rad*t);s=std::sin(rad*t);}
    else axis={1,0,0};
  }
  Vec dir(Vec v) const {
    Vec x=add(add(mul(m.basis[0],v[0]),mul(m.basis[1],v[1])),mul(m.basis[2],v[2]));
    return add(add(mul(x,c),mul(cross(axis,x),s)),mul(axis,(1-c)*dot(axis,x)));
  }
};

struct Gap { double d=-inf; Vec n{}; };
Gap separate(const CompiledHull& h, const Pose& q,const Target& target,std::vector<Vec>& v) {
  v.clear();
  for(Vec p:h.mesh.vertices)v.push_back(add(q.origin,q.dir(p)));
  Gap result;
  auto project=[&](Vec n) {
    if(dot(n,n)<1.e-20)return;
    n=unit(n);
    double aLo=inf,aHi=-inf,bLo=inf,bHi=-inf;
    for(Vec p:v){double x=dot(n,sub(p,target.p[0]));aLo=std::min(aLo,x);aHi=std::max(aHi,x);}
    for(Vec p:target.p){double x=dot(n,sub(p,target.p[0]));bLo=std::min(bLo,x);bHi=std::max(bHi,x);}
    double plus=aLo-bHi,minus=bLo-aHi;
    if(plus>=minus){if(plus>result.d)result={plus,n};}
    else if(minus>result.d)result={minus,mul(n,-1)};
  };
  project(target.n);
  for(Vec n:h.normals)project(q.dir(n));
  for(Vec e:h.edges) {
    Vec r=q.dir(e);
    for(Vec k:target.edges)project(cross(r,k));
  }
  return result;
}

std::vector<Vec> clip(const std::vector<Vec>& polygon,Vec n,Vec p,double limit) {
  std::vector<Vec> out;
  if(polygon.empty())return out;
  Vec a=polygon.back();
  double x=dot(n,sub(a,p))-limit;
  for(Vec b:polygon){
    const double y=dot(n,sub(b,p))-limit;
    if((x<=0)!=(y<=0))out.push_back(add(a,mul(sub(b,a),x/(x-y))));
    if(y<=0)out.push_back(b);
    a=b;x=y;
  }
  return out;
}

// One waterline intersection per mesh edge. Adjacent faces use the same
// endpoint distances; independent tangent planes per face would leave gaps.
struct WetVertex { Vec point; double depth, distance; };
struct WetPolygon { std::array<WetVertex,4> v{}; size_t count=0; };
WetPolygon wetTriangle(const std::vector<WetVertex>& vertices,Face face) {
  WetPolygon p;
  auto a=vertices[face[2]];
  for(auto index:face) {
    const auto b=vertices[index];
    if((a.distance>0 && b.distance<0)||(a.distance<0 && b.distance>0)) {
      // Order by sign for the same arithmetic in opposite windings.
      const auto& wet=a.distance>0?a:b;
      const auto& dry=a.distance>0?b:a;
      const double t=wet.distance/(wet.distance-dry.distance);
      p.v[p.count++]={add(wet.point,mul(sub(dry.point,wet.point),t)),0.,0.};
    }
    if(b.distance>=0)p.v[p.count++]=b;
    a=b;
  }
  return p;
}

Vec onTriangle(Vec q,const Target& k) {
  Vec foot=sub(q,mul(k.n,dot(k.n,sub(q,k.p[0]))));
  bool inside=true;
  for(int i=0;i<3;++i)
    if(dot(cross(k.edges[i],sub(foot,k.p[i])),k.n)<-eps)inside=false;
  if(inside)return foot;
  Vec best{};double d=inf;
  for(int i=0;i<3;++i){
    Vec a=k.p[i],b=k.p[(i+1)%3],edge=sub(b,a);
    Vec v=add(a,mul(edge,std::clamp(dot(sub(q,a),edge)/dot(edge,edge),0.,1.)));
    double l=dot(sub(q,v),sub(q,v));
    if(l<d){best=v;d=l;}
  }
  return best;
}

// Compare only portions of triangle edges actually covered by the support
// polygons. A corner touch, gap, or remote terrain edge is not a seam.
constexpr double seamTolerance=1.e-8, arrivalTolerance=1.e-5; // metres and step fraction
struct SupportEdge { Vec a,b; std::size_t patch; };

Hit witness(const CompiledHull& h, const Target& k,const std::vector<Vec>& v,Gap g,double t,double band=skin,
            std::vector<SupportEdge>* edges=nullptr,std::size_t patch=0) {
  double area=0;
  Vec weighted{};
  if(std::abs(dot(k.n,g.n))>.999) {
    // Integrate the projected, clipped support polygons; a triangulation
    // partitions their area, not the number or strength of contact impulses.
    const std::array<Vec,3> boundary{cross(k.edges[0],k.n),cross(k.edges[1],k.n),cross(k.edges[2],k.n)};
    for(Face f:h.mesh.faces) {
      std::vector<Vec> poly{v[f[0]],v[f[1]],v[f[2]]};
      Vec norm=unit(cross(sub(poly[1],poly[0]),sub(poly[2],poly[0])));
      if(dot(norm,g.n)>-.95)continue;
      poly=clip(poly,g.n,k.p[0],band+eps);
      for(int i=0;i<3;++i)poly=clip(poly,boundary[i],k.p[i],0);
      const double previousArea=area;
      for(std::size_t i=1;i+1<poly.size();++i) {
        const double a=std::abs(dot(cross(sub(poly[i],poly[0]),sub(poly[i+1],poly[0])),k.n))*.5;
        Vec p=mul(add(add(poly[0],poly[i]),poly[i+1]),1./3.);
        p=sub(p,mul(k.n,dot(k.n,sub(p,k.p[0]))));
        weighted=add(weighted,mul(p,a));area+=a;
      }
      if(edges && area>previousArea+eps) {
        for(int i=0;i<3;++i) {
          double lo=inf,hi=-inf;
          for(Vec p:poly) {
            const Vec r=sub(p,k.p[i]);
            if(std::abs(dot(r,boundary[i]))>seamTolerance)continue;
            const double along=dot(r,k.edges[i]);
            lo=std::min(lo,along);hi=std::max(hi,along);
          }
          // Keep isolated boundary points for suppressing duplicate
          // zero-area witnesses. Only nonzero spans can join area patches.
          if(hi>=lo)
            edges->push_back({add(k.p[i],mul(k.edges[i],lo)),
                              add(k.p[i],mul(k.edges[i],hi)),patch});
        }
      }
    }
  }
  if(area>eps)return {t,g.n,mul(weighted,1./area),std::max(0.,-g.d),area};
  double support=inf;
  for(Vec p:v)support=std::min(support,dot(g.n,p));
  // Closest bounded terrain point to the incident support feature.
  Vec best{};double d=inf;
  for(Vec p:v)if(dot(g.n,p)<=support+skin) {
    Vec q=onTriangle(p,k);const double dist=dot(sub(p,q),sub(p,q));
    if(dist<d){best=q;d=dist;}
  }
  return {t,g.n,best,std::max(0.,-g.d),0};
}

// Derive the support patch independently of triangle-edge SAT axes. Those
// axes are essential for bounded sweeps, but on a triangulated flat surface
// the seam is not a physical wall. A slightly wider proximity band gives
// compliant contact a small hysteresis around zero penetration.
constexpr double supportBand=.003;
Hit support(const CompiledHull& h,const Target& k,const std::vector<Vec>& vertices,
            std::vector<SupportEdge>& edges,std::size_t patch) {
  const Hit none{inf,{},{},0,0};
  Vec center{};
  for(Vec a:vertices)center=add(center,sub(a,k.p[0]));
  const Vec n=dot(k.n,center)>=0.?k.n:mul(k.n,-1.);
  double gap=inf;
  for(Vec v:vertices)gap=std::min(gap,dot(n,sub(v,k.p[0])));
  if(gap>supportBand||gap<-.02)return none;
  const auto begin=edges.size();
  auto contact=witness(h,k,vertices,{gap,n},0.,supportBand,&edges,patch);
  if(contact.patchArea>eps)return contact;
  edges.resize(begin);
  return none;
}

Vec transform(const Pose& pose,Vec p) {
  return add(pose.origin,pose.dir(sub(p,pose.m.origin)));
}
Target moved(const Target& t,const Motion& m,double f) {
  const Pose p(m,f);
  return Target({transform(p,t.p[0]),transform(p,t.p[1]),transform(p,t.p[2])});
}
double radius(const Target& k,Vec pivot) {
  return std::max({mag(sub(k.p[0],pivot)),mag(sub(k.p[1],pivot)),mag(sub(k.p[2],pivot))});
}
bool candidate(const CompiledHull& h,const Motion& m,const Target& k,const Motion* tm) {
  const double angular=tm ? mag(tm->angularSweep)*radius(k,tm->origin) : 0.;
  for(int i=0;i<3;++i) {
    double a=m.origin[i], b=a+m.displacement[i];
    double lo=std::min({k.p[0][i],k.p[1][i],k.p[2][i]});
    double hi=std::max({k.p[0][i],k.p[1][i],k.p[2][i]});
    if(tm){lo+=std::min(0.,tm->displacement[i])-angular;hi+=std::max(0.,tm->displacement[i])+angular;}
    if(std::min(a,b)-h.radius-supportBand>hi||std::max(a,b)+h.radius+supportBand<lo)return false;
  }
  return true;
}
Hit sweep(const CompiledHull& h,const Motion& m,const Target& k,const Motion* tm=nullptr,
          std::vector<SupportEdge>* edges=nullptr,std::size_t patch=0) {
  const Hit none{inf,{},{},0,0};
  if(!candidate(h,m,k,tm))return none;
  const Vec relative=sub(m.displacement,tm?tm->displacement:Vec{});
  const double targetRadius=tm?radius(k,tm->origin):0.;
  const auto closingBound=[&](Vec n) {
    // The projected speed from a world-axis rotation is (n x omega) dot r.
    // Rotation parallel to a separating axis cannot close that axis.
    return std::abs(dot(n,relative))+mag(cross(n,m.angularSweep))*h.radius
      +(tm?mag(cross(n,tm->angularSweep))*targetRadius:0.);
  };
  std::vector<Vec> vertices;
  vertices.reserve(h.mesh.vertices.size());
  double t=0.;
  for(int i=0;i<512;++i) {
    const Target geometry=tm?moved(k,*tm,t):k;
    Gap g=separate(h,Pose(m,t),geometry,vertices);
    if(g.d<=skin+eps)return witness(h,geometry,vertices,g,t,skin,edges,patch);
    // A fixed separating axis stays valid for at least gap / maximum projected
    // point speed. The angular radius bound includes midstep rotation.
    const double speed=closingBound(g.n);
    if(speed<=eps||g.d-skin>speed*(1.-t))return none;
    t+=.95*(g.d-skin)/speed;
  }
  // Grazing separation can make conservative advancement asymptotically
  // slow. On the remaining interval, certify exclusion using midpoint SAT
  // and a projected travel bound, resolving the earliest surviving interval
  // first. At 1 micrometre of uncertainty, report conservative near-contact.
  struct Interval { double lo,hi; };
  std::vector<Interval> pending{{t,1.}};
  constexpr double resolution=1.e-6;
  unsigned evaluated=0;
  while(!pending.empty()) {
    if(++evaluated>65536)throw std::range_error("swept-contact interval budget exceeded");
    const auto interval=pending.back();
    pending.pop_back();
    const double mid=.5*(interval.lo+interval.hi);
    const Target geometry=tm?moved(k,*tm,mid):k;
    const Gap g=separate(h,Pose(m,mid),geometry,vertices);
    const double travel=closingBound(g.n)*.5*(interval.hi-interval.lo);
    if(g.d>skin+travel+eps)continue;
    if(travel<=resolution||mid==interval.lo||mid==interval.hi)
      return witness(h,geometry,vertices,g,mid,skin,edges,patch);
    pending.push_back({mid,interval.hi});
    pending.push_back({interval.lo,mid});
  }
  return none;
}

struct Constraint { Hit h; const Surface* surface; };
struct PointWitness { Constraint contact; bool boundary; };

void combine(Hit& a,const Hit& b) {
  const double area=a.patchArea+b.patchArea;
  if(area>eps)a.point=mul(add(mul(a.point,a.patchArea),mul(b.point,b.patchArea)),1./area);
  else if(b.point<a.point)a.point=b.point;
  a.patchArea=area;
  a.penetration=std::max(a.penetration,b.penetration);
}

bool sharedSupport(const Constraint& a,const Constraint& b) {
  // No coalescing across friction changes or separate kinematic owners.
  if(a.surface!=b.surface && (a.surface->moving||b.surface->moving))return false;
  return a.surface->friction==b.surface->friction
    // Do not turn a resting load into a TOI impulse or join distinct arrivals.
    && ((a.h.t==0.)==(b.h.t==0.)) && std::abs(a.h.t-b.h.t)<arrivalTolerance
    && mag(sub(a.h.normal,b.h.normal))<=seamTolerance
    && std::abs(dot(a.h.normal,sub(a.h.point,b.h.point)))<=seamTolerance;
}

bool overlap(const SupportEdge& a,const SupportEdge& b) {
  const Vec d=sub(a.b,a.a);
  const double length=mag(d);
  if(length<=seamTolerance)return false;
  const Vec axis=mul(d,1./length);
  const Vec b0=sub(b.a,a.a), b1=sub(b.b,a.a);
  if(mag(cross(axis,b0))>seamTolerance||mag(cross(axis,b1))>seamTolerance)return false;
  const double s=dot(axis,b0),t=dot(axis,b1);
  return std::min(length,std::max(s,t))-std::max(0.,std::min(s,t))>seamTolerance;
}

bool contains(Vec a,Vec b,Vec point) {
  const Vec delta=sub(b,a),q=sub(point,a);
  const double length=mag(delta);
  if(length<=seamTolerance)return mag(q)<=seamTolerance;
  const Vec axis=mul(delta,1./length);
  const double along=dot(q,axis);
  return along>=-seamTolerance && along<=length+seamTolerance &&
         mag(cross(q,axis))<=seamTolerance;
}

void appendPatches(const std::vector<Constraint>& patches,const std::vector<SupportEdge>& edges,
                    std::vector<Constraint>& out) {
  if(patches.empty())return;
  if(patches.size()==1) {out.push_back(patches.front());return;}
  std::vector<std::size_t> parents(patches.size()),order(patches.size());
  // Retain each group's full time window; adjacent tolerance matches must
  // not chain together impacts that do not share one arrival.
  std::vector<std::array<double,2>> arrivals;
  if(std::any_of(patches.begin(),patches.end(),[](const Constraint& p){return p.h.t>0.;})) {
    arrivals.reserve(patches.size());
    for(const auto& p:patches)arrivals.push_back({p.h.t,p.h.t});
  }
  std::iota(parents.begin(),parents.end(),0);
  std::iota(order.begin(),order.end(),0);
  auto root=[&](std::size_t i) {
    while(parents[i]!=i) {parents[i]=parents[parents[i]];i=parents[i];}
    return i;
  };
  struct Bounds {Vec lo,hi;};
  std::vector<Bounds> bounds;
  bounds.reserve(edges.size());
  Vec lo{inf,inf,inf},hi{-inf,-inf,-inf};
  for(const auto& e:edges) {
    Bounds b;
    for(unsigned i=0;i<3;++i) {
      b.lo[i]=std::min(e.a[i],e.b[i]);b.hi[i]=std::max(e.a[i],e.b[i]);
      lo[i]=std::min(lo[i],b.lo[i]);hi[i]=std::max(hi[i],b.hi[i]);
    }
    bounds.push_back(b);
  }
  auto join=[&](std::size_t i,std::size_t j) {
    const auto& a=edges[i];const auto& b=edges[j];
    if(a.patch==b.patch)return;
    const auto& x=bounds[i];const auto& y=bounds[j];
    for(unsigned k=0;k<3;++k)
      if(x.hi[k]+seamTolerance<y.lo[k]||y.hi[k]+seamTolerance<x.lo[k])return;
    const auto l=root(a.patch),r=root(b.patch);
    if(l==r || !sharedSupport(patches[a.patch],patches[b.patch]) || !overlap(a,b))return;
    const auto leader=std::min(l,r);
    if(!arrivals.empty()) {
      const double first=std::min(arrivals[l][0],arrivals[r][0]);
      const double last=std::max(arrivals[l][1],arrivals[r][1]);
      if(last-first>=arrivalTolerance)return;
      arrivals[leader]={first,last};
    }
    parents[std::max(l,r)]=leader;
  };
  if(edges.size()<48) {
    for(std::size_t i=0;i<edges.size();++i)for(std::size_t j=0;j<i;++j)join(i,j);
  } else {
    // Bucket by the two widest footprint axes rather than scanning past
    // every edge whose interval overlaps only one axis. The capped grid is
    // just a candidate filter: exact 3-D overlap decides, once per pair.
    const auto extent=sub(hi,lo);
    std::array<unsigned,3> axes{0,1,2};
    std::sort(axes.begin(),axes.end(),[&](unsigned a,unsigned b){return extent[a]>extent[b];});
    const unsigned side=std::clamp(static_cast<unsigned>(std::sqrt(edges.size())),4u,16u);
    std::vector<std::vector<std::size_t>> cells(side*side);
    std::vector<std::size_t> visited(edges.size(),edges.size());
    auto cell=[&](double p,unsigned axis) {
      const double size=extent[axis];
      if(size<=seamTolerance)return 0u;
      return static_cast<unsigned>(std::clamp((p-lo[axis])*side/size,0.,double(side-1)));
    };
    const unsigned x=axes[0],y=axes[1];
    for(std::size_t i=0;i<edges.size();++i) {
      const auto& b=bounds[i];
      const unsigned x0=cell(b.lo[x]-seamTolerance,x),x1=cell(b.hi[x]+seamTolerance,x);
      const unsigned y0=cell(b.lo[y]-seamTolerance,y),y1=cell(b.hi[y]+seamTolerance,y);
      for(unsigned v=y0;v<=y1;++v)for(unsigned u=x0;u<=x1;++u) {
        auto& bucket=cells[v*side+u];
        for(auto j:bucket)if(visited[j]!=i) {visited[j]=i;join(i,j);}
        bucket.push_back(i);
      }
    }
  }
  // Sum in geometry order, independent of Surface/triangle submission order.
  std::sort(order.begin(),order.end(),[&](std::size_t a,std::size_t b){
    auto key=[](const Hit& h){return std::tie(h.t,h.normal,h.point,h.patchArea,h.penetration);};
    return key(patches[a].h)<key(patches[b].h);
  });
  std::vector<std::size_t> groups(patches.size(),std::numeric_limits<std::size_t>::max());
  for(auto i:order) {
    auto& group=groups[root(i)];
    if(group==std::numeric_limits<std::size_t>::max()) {
      group=out.size();out.push_back(patches[i]);
    } else combine(out[group].h,patches[i].h);
  }
}
void appendPoints(const std::vector<PointWitness>& points,const std::vector<Constraint>& patches,
                  const std::vector<SupportEdge>& edges,std::vector<Constraint>& out) {
  std::vector<const PointWitness*> kept;
  for(const auto& w:points) {
    const auto& c=w.contact;
    // A zero-area witness at a shared mesh edge is redundant if the same
    // arrival is already represented by a loaded polygon at that location.
    // It must never connect two otherwise disjoint area patches.
    if(w.boundary && std::any_of(edges.begin(),edges.end(),[&](const SupportEdge& e){
      return contains(e.a,e.b,c.h.point) && sharedSupport(c,patches[e.patch]);
    }))continue;
    if(std::any_of(kept.begin(),kept.end(),[&](const PointWitness* k){
      return mag(sub(k->contact.h.point,c.h.point))<=seamTolerance &&
             sharedSupport(k->contact,c) &&
             ((k->boundary && w.boundary)||k->contact.surface==c.surface);
    }))continue;
    kept.push_back(&w);
    out.push_back(c);
  }
}
struct TargetInWorld {
  Target geometry;
  const Surface* source;
  Motion motion;
};
}

Hit Sweep(const Hull& h,const Motion& m,const Triangle& tri) {
  finite(m.origin);finite(m.displacement);finite(m.angularSweep);
  return sweep(CompiledHull(h),m,Target(tri));
}

Hit SweepMoving(const Hull& h,const Motion& m,const Triangle& tri,const Motion& target) {
  finite(m.origin);finite(m.displacement);finite(m.angularSweep);
  finite(target.origin);finite(target.displacement);finite(target.angularSweep);
  return sweep(CompiledHull(h),m,Target(tri),&target);
}

struct Assembly::Impl {
  std::vector<Hull> source;
  std::vector<CompiledHull> compiled;
  double volume=0.;
  explicit Impl(std::vector<Hull> hs):source(std::move(hs)) {
    compiled.reserve(source.size());
    for(const Hull& h:source) {
      compiled.emplace_back(h);
      volume+=compiled.back().volume;
    }
  }
};
Assembly::Assembly(std::vector<Hull> h):impl(std::make_unique<Impl>(std::move(h))) {}
Assembly::~Assembly()=default;
Assembly::Assembly(Assembly&&) noexcept=default;
Assembly& Assembly::operator=(Assembly&&) noexcept=default;

ContactStats QueueMeshContacts(FGFDMExec& e,Vec cg,const Assembly& assembly,
    const std::vector<Surface>& surfaces,const WaterPlane* water) {
  const double dt=e.GetDeltaT();
  if(e.Holding()||e.IntegrationSuspended()||dt<=0.) {
    // A submission on a paused clock cannot represent the next physical
    // substep. Discard any older queued submission even if no Run intervenes.
    e.ClearSweptContactStage();
    return {};
  }
  finite(cg);
  const auto p=e.GetPropagate();
  const auto mass=e.GetMassBalance();
  const auto tb=p->GetTb2l(), tl=tb.Transposed(), ji=mass->GetJinv();
  const Vec v=mul(vec(p->GetVel()),ft),w=vec(tb*p->GetPQR());
  const double invMass=1./(mass->GetMass()*slug);
  if(!std::isfinite(invMass)||invMass<=0)throw std::invalid_argument("invalid mass");
  Motion motion;
  motion.origin=cg;motion.displacement=mul(v,dt);motion.angularSweep=mul(w,dt);
  for(unsigned j=0;j<3;++j)for(unsigned i=0;i<3;++i)motion.basis[j][i]=tb(i+1,j+1);
  auto invI=[&](Vec x){return mul(vec(tb*(ji*(tl*fg(x)))),1./(slug*ft*ft));};
  ContactStats result;
  Vec dv{},dw{},velocityJump{},angularJump{},softForce{},softMoment{};
  std::vector<TargetInWorld> targets;
  for(const auto& surface:surfaces) {
    if(!surface.triangles||surface.triangles->empty())continue;
    finite(surface.pivot);finite(surface.velocity);finite(surface.angularVelocity);
    if(!std::isfinite(surface.elapsed)||surface.elapsed<0.||!std::isfinite(surface.friction)||surface.friction<0.)
      throw std::invalid_argument("invalid surface motion or friction");
    Motion elapsed,step;
    elapsed.origin=surface.pivot;
    elapsed.displacement=mul(surface.velocity,surface.elapsed);
    elapsed.angularSweep=mul(surface.angularVelocity,surface.elapsed);
    step.origin=add(elapsed.origin,elapsed.displacement);
    step.displacement=mul(surface.velocity,dt);
    step.angularSweep=mul(surface.angularVelocity,dt);
    for(const auto& t:*surface.triangles) {
      Target k(t);
      if(surface.moving&&surface.elapsed>0.)k=moved(k,elapsed,1.);
      targets.push_back({k,&surface,step});
    }
  }
  std::vector<Constraint> all;
  if(!assembly.impl)throw std::invalid_argument("moved-from contact assembly");
  for(const auto& hull:assembly.impl->compiled) {
    std::vector<Constraint> patches;
    std::vector<PointWitness> points;
    std::vector<SupportEdge> edges;
    std::vector<Vec> initialVertices;
    for(const auto& t:targets) {
      const Motion* targetMotion=t.source->moving?&t.motion:nullptr;
      if(!candidate(hull,motion,t.geometry,targetMotion))continue;
      // Every initial support probe uses the same pose; transform once per
      // hull, lazily, rather than once per nearby triangle.
      if(initialVertices.empty()) {
        const Pose p(motion,0.);
        initialVertices.reserve(hull.mesh.vertices.size());
        for(Vec v:hull.mesh.vertices)initialVertices.push_back(add(p.origin,p.dir(v)));
      }
      Hit h=support(hull,t.geometry,initialVertices,edges,patches.size());
      if(std::isfinite(h.t)) {
        patches.push_back({h,t.source});
        continue;
      }
      const auto begin=edges.size();
      h=sweep(hull,motion,t.geometry,targetMotion,&edges,patches.size());
      if(!std::isfinite(h.t))continue;
      if(h.patchArea>eps) {
        patches.push_back({h,t.source});
        continue;
      }
      edges.resize(begin);
      const auto geometry=targetMotion?moved(t.geometry,*targetMotion,h.t):t.geometry;
      bool boundary=false;
      for(unsigned i=0;i<3;++i)boundary=boundary||
        contains(geometry.p[i],geometry.p[(i+1)%3],h.point);
      points.push_back({{h,t.source},boundary});
    }
    appendPatches(patches,edges,all);
    appendPoints(points,patches,edges,all);
  }
  std::sort(all.begin(),all.end(),[](const Constraint& a,const Constraint& b){
    if(a.h.t!=b.h.t)return a.h.t<b.h.t;
    if(a.h.normal!=b.h.normal)return a.h.normal<b.h.normal;
    return a.h.point<b.h.point;
  });
  for(const auto& c:all) {
    const auto& h=c.h;
    const Vec r=sub(h.point,add(cg,mul(motion.displacement,h.t)));
    Vec surfaceVelocity{};
    if(c.surface->moving) {
      const Vec pivot=add(c.surface->pivot,mul(c.surface->velocity,c.surface->elapsed+dt*h.t));
      surfaceVelocity=add(c.surface->velocity,cross(c.surface->angularVelocity,sub(h.point,pivot)));
    }
    auto velocity=[&](){return sub(add(add(v,dv),cross(add(w,dw),r)),surfaceVelocity);};
    auto eff=[&](Vec n){return invMass+dot(n,cross(invI(cross(r,n)),r));};
    const double vn=dot(velocity(),h.normal);
    const double bias=std::min(.15,.12*std::max(0.,h.penetration-.0005)/dt);
    const double invEffectiveMass=eff(h.normal);
    const bool sustained=h.t==0.&&h.patchArea>eps&&std::abs(vn)<1.5&&h.penetration<.02;
    // Hard impacts are discontinuous changes in momentum. Feeding J/dt to
    // a multistep acceleration integrator reuses it in later steps. Slow,
    // sustained pad loads remain regular forces and can coexist with aero.
    auto apply=[&](Vec i) {
      const Vec j=cross(r,i), dv1=mul(i,invMass), dw1=invI(j);
      const Vec f=mul(i,1./dt), m=mul(j,1./dt);
      dv=add(dv,dv1);dw=add(dw,dw1);
      result.forceNED=add(result.forceNED,f);
      result.momentNED=add(result.momentNED,m);
      if(sustained) {
        softForce=add(softForce,f);softMoment=add(softMoment,m);
      } else {
        velocityJump=add(velocityJump,dv1);angularJump=add(angularJump,dw1);
      }
    };
    const double omega=std::min(110.,.20/dt);
    const double correction=sustained
      ? dt*(omega*omega*h.penetration-1.65*omega*vn)
      : bias-vn;
    const double jn=std::max(0.,correction/invEffectiveMass);
    if(jn<=0.)continue;
    if(jn>result.strongestNormalImpulse) {
      result.strongestNormalImpulse=jn;
      result.strongest=h;
    }
    apply(mul(h.normal,jn));
    const Vec u=velocity(),tangent=sub(u,mul(h.normal,dot(u,h.normal)));
    const double rate=mag(tangent);
    if(rate>eps) {
      const Vec n=mul(tangent,1./rate);
      apply(mul(n,-std::min(rate/eff(n),c.surface->friction*jn)));
    }
    ++result.constraints;
    if(c.surface->moving)++result.movingConstraints;
    else ++result.staticConstraints;
    result.earliest=std::min(result.earliest,h.t);
  }
#ifdef JSBSIM_STRUCTURAL_CONTACT
  Structural::Batch observations;
  const bool observe=e.GetStructuralContact().Current()!=nullptr;
#endif
  if(water) {
#ifdef JSBSIM_STRUCTURAL_CONTACT
    if(observe)finite(water->cgFRD);
#endif
    if(!water->field) {
      if(!std::isfinite(water->down))throw std::invalid_argument("invalid water level");
      finite(water->velocity);
    }
    const double sampleTime=e.GetSimTime()+dt*.5;
    auto query=[&](Vec p) {
      const auto s=water->field->Sample(p,sampleTime);
      finite(s.normal); finite(s.velocity);
      if(!std::isfinite(s.down)||std::abs(dot(s.normal,s.normal)-1.)>1e-5||s.normal[2]>=0.)
        throw std::invalid_argument("invalid water field sample");
      return s;
    };
    if(assembly.impl->volume>eps) {
      // Evaluate wet area on the same convex geometry as the solid solver. At
      // normal motion the midpoint makes entry smooth; forces are computed
      // anew each substep, including during resurfacing (no latched crash flag).
      const Pose wetPose(motion,.5);
      const Vec up{0,0,-1};
      const Vec waterOrigin{0,0,water->down};
      Vec drag{}, dragMoment{}, buoy{}, buoyMoment{};
      const double m=1./invMass;
      // Game-scale buoyancy. A fully immersed rigid proxy has 2.2 x weight
      // upward reserve, independent of art scale or actual watertight volume.
      // Neither water density nor loads represent a specific real vehicle.
      const double pressure=2.2*m*9.81/assembly.impl->volume;
      // Evaluate the exclusion footprint in the same predicted midpoint
      // frame as the hull and water query. Targets are already advanced
      // from their published snapshot to the start of this substep.
      std::vector<std::array<Vec,3>> exclusions;
      for(const auto& t:targets) {
        if(!t.source->excludesWater)continue;
        exclusions.push_back(t.source->moving?moved(t.geometry,t.motion,.5).p:t.geometry.p);
      }
      auto isDryTerrain=[&](Vec point,double level) {
        for(const auto& t:exclusions) {
          const Vec a=sub(t[1],t[0]), b=sub(t[2],t[0]), p=sub(point,t[0]);
          const double den=a[0]*b[1]-a[1]*b[0];
          if(std::abs(den)<eps)continue;
          const double u=(p[0]*b[1]-p[1]*b[0])/den;
          const double v=(a[0]*p[1]-a[1]*p[0])/den;
          if(u>=-eps&&v>=-eps&&u+v<=1.+eps&&t[0][2]+u*a[2]+v*b[2]<level-eps)
            return true;
        }
        return false;
      };
      std::vector<Vec> wetVertices;
      std::vector<WetVertex> fieldVertices;
      for(const auto& h:assembly.impl->compiled) {
        if(!water->field && wetPose.origin[2]+h.radius<=water->down)continue;
        wetVertices.clear();
        for(Vec p:h.mesh.vertices)wetVertices.push_back(add(wetPose.origin,wetPose.dir(p)));
        if(water->field) {
          fieldVertices.clear();
          for(const auto& point:wetVertices) {
            const auto s=query(point);
            const double d=point[2]-s.down;
            fieldVertices.push_back({point,d,-s.normal[2]*d});
          }
        }
        bool pieceWet=false;
#ifdef JSBSIM_STRUCTURAL_CONTACT
        double areaSum=0.;
        Vec pointSum{}, velocitySum{};
#endif
        for(Face face:h.mesh.faces) {
          WetPolygon poly;
          if(water->field) poly=wetTriangle(fieldVertices,face);
          else {
            const auto flat=clip({wetVertices[face[0]],wetVertices[face[1]],wetVertices[face[2]]},up,waterOrigin,0.);
            for(const auto& p:flat)poly.v[poly.count++]={p,p[2]-water->down,0.};
          }
          for(std::size_t i=1;i+1<poly.count;++i) {
            const Vec a=poly.v[0].point, b=poly.v[i].point, c=poly.v[i+1].point;
            const Vec areaVector=mul(cross(sub(b,a),sub(c,a)),.5);
            const double area=mag(areaVector);
            if(area<=eps)continue;
            const Vec centre=mul(add(add(a,b),c),1./3.);
            const double da=poly.v[0].depth, db=poly.v[i].depth, dc=poly.v[i+1].depth, ds=da+db+dc;
            const double depth=water->field?ds/3.:centre[2]-water->down;
            if(depth<=eps)continue;
            const WaterSample fluid=water->field?query(centre):WaterSample{water->down,up,water->velocity};
            if(isDryTerrain(centre,fluid.down))continue;
            pieceWet=true;
            result.wetArea+=area;
            result.wetDepth=std::max(result.wetDepth,std::max({da,db,dc}));
            // Only the leading face contributes pressure drag; skin drag keeps
            // sliding faces coupled. Both terms oppose local wet-surface motion,
            // so offset patches can change attitude without adding kinetic energy.
            const Vec r=sub(centre,wetPose.origin), normal=mul(areaVector,1./area);
            const Vec vr=sub(add(add(v,dv),cross(add(w,dw),r)),fluid.velocity);
#ifdef JSBSIM_STRUCTURAL_CONTACT
            if(observe && h.mesh.componentId) {
              areaSum+=area;
              pointSum=add(pointSum,mul(r,area));
              velocitySum=add(velocitySum,mul(vr,area));
            }
#endif
            const double flow=dot(vr,normal), speed=mag(vr);
            const Vec viscous=mul(vr,-area*(12.+6.*speed));
            const Vec impact=mul(normal,-area*60.*std::max(0.,flow)*std::max(0.,flow));
            const Vec f=add(viscous,impact);
            drag=add(drag,f);
            dragMoment=add(dragMoment,cross(r,f));
            // Integral of linear pressure over the triangle, with its pressure
            // centroid. Vertical component integrates enclosed displaced volume.
            const Vec pressureCentre=mul(add(add(mul(a,ds+da),mul(b,ds+db)),mul(c,ds+dc)),.25/ds);
            const Vec lift=mul(up,pressure*areaVector[2]*depth);
            buoy=add(buoy,lift);
            buoyMoment=add(buoyMoment,cross(sub(pressureCentre,wetPose.origin),lift));
          }
        }
#ifdef JSBSIM_STRUCTURAL_CONTACT
        if(areaSum>0.) {
          auto meanFRD=[&](Vec sum) {
            return Vec{dot(sum,wetPose.dir({1,0,0}))/areaSum,
                       dot(sum,wetPose.dir({0,1,0}))/areaSum,
                       dot(sum,wetPose.dir({0,0,1}))/areaSum};
          };
          observations.Add({h.mesh.componentId,add(water->cgFRD,meanFRD(pointSum)),
                            meanFRD(velocitySum),areaSum});
        }
#endif
        if(pieceWet)++result.wetPieces;
      }
      // Joint bounds preserve force/torque direction and passive drag. The
      // bounds cover malformed art and a large entry-speed transient, not a
      // velocity/position clamp. Solid impulses still use the existing solver.
      auto bound=[&](Vec& force,Vec& moment,double a,double alpha) {
        const double scale=std::max({1.,mag(force)/(m*a),mag(invI(moment))/alpha});
        force=mul(force,1./scale);moment=mul(moment,1./scale);
      };
      if(buoy[2]>0.) { buoy={};buoyMoment={}; } // no downward 'buoyancy' at a clipped shoreline
      bound(buoy,buoyMoment,2.2*9.81,18.);
      bound(drag,dragMoment,95.,35.);
      result.waterForceNED=add(buoy,drag);
      result.waterMomentNED=add(buoyMoment,dragMoment);
      softForce=add(softForce,result.waterForceNED);
      softMoment=add(softMoment,result.waterMomentNED);
    }
  }
  e.ClearSweptContactStage();
  if(mag(softForce)>eps||mag(softMoment)>eps)
    e.SetSweptContactLoad(fg(softForce)/lbf,fg(softMoment)/(lbf*ft));
  if(mag(velocityJump)>eps||mag(angularJump)>eps)
    e.SetSweptImpactDelta(fg(velocityJump)/ft,fg(angularJump));
#ifdef JSBSIM_STRUCTURAL_CONTACT
  if(observe && water)e.GetStructuralContact().Stage(observations);
#endif
  return result;
}
ContactStats QueueTerrain(FGFDMExec& e,Vec cg,const std::vector<Hull>& hulls,
                          const std::vector<Triangle>& terrain) {
  return QueueMeshContacts(e,cg,Assembly(hulls),{{&terrain}});
}

}
