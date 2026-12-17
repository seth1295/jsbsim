// SPDX-License-Identifier: LGPL-2.1-or-later
#include "FGSurfaceContact.h"
#include "../FGFDMExec.h"
#include "../models/FGMassBalance.h"
#include <BulletCollision/CollisionShapes/btTriangleShape.h>
#include <BulletCollision/NarrowPhaseCollision/btContinuousConvexCollision.h>
#include <BulletCollision/NarrowPhaseCollision/btGjkEpaPenetrationDepthSolver.h>
#include <BulletCollision/NarrowPhaseCollision/btGjkPairDetector.h>
#include <BulletCollision/NarrowPhaseCollision/btPointCollector.h>
#include <BulletCollision/NarrowPhaseCollision/btVoronoiSimplexSolver.h>
#include <algorithm>
#include <btBulletCollisionCommon.h>
#include <cmath>
#include <memory>
#include <set>
#include <stdexcept>
namespace JSBSim {
namespace SurfaceContact {
namespace {
using B = btVector3;
using T = btTransform;
using M = btMatrix3x3;
constexpr double ft = .3048, slug = 14.5939029372, lbf = 4.4482216152605;
B b(const V &v) { return B(v[0], v[1], v[2]); }
V out(B v) { return {{v.x(), v.y(), v.z()}}; }
B b(const FGColumnVector3 &v) { return B(v(1), v(2), v(3)); }
M mat(const FGMatrix33 &m) {
  return M(m(1, 1), m(1, 2), m(1, 3), m(2, 1), m(2, 2), m(2, 3), m(3, 1),
           m(3, 2), m(3, 3));
}
struct Hull {
  const Piece *p;
  std::unique_ptr<btConvexHullShape> shape;
  double radius;
};
struct State {
  const Body &body;
  T t;
  B v, w, f{0, 0, 0}, m{0, 0, 0}, dv{0, 0, 0}, dw{0, 0, 0};
  M invJ;
  double mass, dt;
  std::vector<Hull> hulls;
  State(State &&) noexcept = default;
  State(const State &) = delete;
  State(const Body &body) : body(body) {
    auto prop = body.fdm->GetPropagate();
    auto massModel = body.fdm->GetMassBalance();
    M basis = mat(prop->GetTb2l());
    t.setBasis(basis);
    t.setOrigin(b(body.cgNED));
    v = b(prop->GetVel()) * ft;
    w = basis * b(prop->GetPQR());
    mass = massModel->GetMass() * slug;
    dt = body.fdm->GetDeltaT();
    invJ = basis * mat(massModel->GetJinv()) * basis.transpose();
    invJ = invJ * btScalar(1. / (slug * ft * ft));
    if (!(dt > 0 && mass > 0))
      throw std::invalid_argument("invalid FDM mass or timestep");
    std::set<unsigned> ids;
    for (auto &p : *body.pieces) {
      if (p.vertices.size() < 4 || p.faces.size() < 4 ||
          !ids.insert(p.id).second)
        throw std::invalid_argument("invalid convex piece");
      auto shape = std::make_unique<btConvexHullShape>();
      double radius = 0;
      shape->setMargin(.0005);
      for (auto &point : p.vertices) {
        B q = b(point);
        if (!std::isfinite(q.length2()))
          throw std::invalid_argument("nonfinite vertex");
        shape->addPoint(q, false);
        radius = std::max(radius, double(q.length()));
      }
      for (auto &face : p.faces)
        for (auto i : face)
          if (i >= p.vertices.size())
            throw std::invalid_argument("invalid triangle index");
      shape->recalcLocalAabb();
      hulls.push_back({&p, std::move(shape), radius});
    }
  }
  T pose(double a) const {
    T z = t;
    double angle = w.length() * dt * a;
    if (angle > 1e-10)
      z.setRotation(btQuaternion(w.normalized(), angle) * t.getRotation());
    z.setOrigin(t.getOrigin() + v * (dt * a));
    return z;
  }
  B velocity(B p) const { return v + dv + (w + dw).cross(p - t.getOrigin()); }
  void impulse(B j, B p) {
    B r = p - t.getOrigin();
    dv += j / mass;
    dw += invJ * r.cross(j);
    f += j / dt;
    m += r.cross(j) / dt;
  }
  double effective(B r, B n) const {
    return 1. / mass + n.dot((invJ * r.cross(n)).cross(r));
  }
};
struct Contact {
  int a, b;
  unsigned pa, pb, world;
  double t, depth;
  B pos, n;
};
bool probe(const btConvexShape &a, const btConvexShape &b, const T &ta,
           const T &tb, B &n, B &p, double &depth) {
  btVoronoiSimplexSolver s;
  btGjkEpaPenetrationDepthSolver e;
  btGjkPairDetector g(&a, &b, &s, &e);
  btDiscreteCollisionDetectorInterface::ClosestPointInput input;
  input.m_transformA = ta;
  input.m_transformB = tb;
  btPointCollector c;
  g.getClosestPoints(input, c, nullptr);
  if (!c.m_hasResult || c.m_distance > .0015 ||
      c.m_normalOnBInWorld.length2() < .5)
    return false;
  n = c.m_normalOnBInWorld.normalized();
  p = c.m_pointInWorld;
  depth = std::max(0., -double(c.m_distance));
  return true;
}
bool hit(const btConvexShape &a, const btConvexShape &b, State &A, State *Bbody,
         Contact &c) {
  const T stationary = T::getIdentity();
  const double sweep = (A.w.length() + (Bbody ? Bbody->w.length() : 0)) * A.dt;
  const int slices = std::max(
      1, int(std::ceil(sweep /
                       .35))); // subarcs guard against shortest-arc ambiguity
  if (slices > 4096)
    throw std::range_error(
        "angular displacement exceeds supported step; use smaller dt");
  for (int i = 0; i < slices; i++) {
    double x = double(i) / slices, y = double(i + 1) / slices;
    T u = A.pose(x), v = A.pose(y), s = Bbody ? Bbody->pose(x) : stationary,
      t = Bbody ? Bbody->pose(y) : stationary;
    if (probe(a, b, u, s, c.n, c.pos, c.depth)) {
      c.t = x;
      return true;
    }
    btVoronoiSimplexSolver simp;
    btGjkEpaPenetrationDepthSolver e;
    btContinuousConvexCollision cast(&a, &b, &simp, &e);
    btConvexCast::CastResult res;
    res.m_fraction = 1;
    if (cast.calcTimeOfImpact(u, v, s, t, res) && res.m_fraction >= 0 &&
        res.m_fraction <= 1 && res.m_normal.length2() > .5) {
      c.n = res.m_normal.normalized();
      c.pos = res.m_hitPoint;
      c.t = x + res.m_fraction * (y - x);
      c.depth = 0;
      return true;
    }
    if (i == slices - 1 && probe(a, b, v, t, c.n, c.pos, c.depth)) {
      c.t = y;
      return true;
    }
  }
  return false;
}
// GJK supplies the feature hit; its arbitrary support point on a nearly flat
// overlapping face is NOT an adequate centre of pressure for a long scrape.
// Intersect the actual convex face polygons with the bounded terrain triangle.
void flatPatch(const Hull &h, const T &t, const Triangle &tri, Contact &c) {
  if (c.t != 0)
    return;
  B tv[3] = {b(tri.a), b(tri.b), b(tri.c)};
  B norm = (tv[1] - tv[0]).cross(tv[2] - tv[0]);
  if (norm.length2() < 1e-14)
    return;
  norm.normalize();
  if (norm.dot(c.n) < 0)
    norm = -norm;
  if (norm.dot(c.n) < .90)
    return;
  auto clip = [](const std::vector<B> &poly, B n, B at, double max) {
    std::vector<B> out;
    if (poly.empty())
      return out;
    B prev = poly.back();
    double d = n.dot(prev - at) - max;
    for (auto cur : poly) {
      double e = n.dot(cur - at) - max;
      if ((e <= 0) != (d <= 0))
        out.push_back(prev + (cur - prev) * (d / (d - e)));
      if (e <= 0)
        out.push_back(cur);
      prev = cur;
      d = e;
    }
    return out;
  };
  double total = 0;
  B weighted(0, 0, 0);
  double pen = 0;
  for (const auto &face : h.p->faces) {
    std::vector<B> poly;
    for (auto i : face)
      poly.push_back(t * b(h.p->vertices[i]));
    B n = (poly[1] - poly[0]).cross(poly[2] - poly[0]);
    if (n.length2() < 1e-15 || n.normalized().dot(norm) > -.95)
      continue;
    poly = clip(poly, norm, tv[0], .002);
    for (int i = 0; i < 3; ++i) {
      B edge = tv[(i + 1) % 3] - tv[i], outside = edge.cross(norm);
      if (outside.dot(tv[(i + 2) % 3] - tv[i]) > 0)
        outside = -outside;
      poly = clip(poly, outside, tv[i], 0);
    }
    for (size_t j = 1; j + 1 < poly.size(); ++j) {
      double a = (poly[j] - poly[0]).cross(poly[j + 1] - poly[0]).length() * .5;
      B q = (poly[0] + poly[j] + poly[j + 1]) / 3;
      total += a;
      weighted += q * a;
      pen += a * std::max(0., -double(norm.dot(q - tv[0])));
    }
  }
  if (total > 1e-8) {
    c.pos = weighted / total;
    c.n = norm;
    c.depth = pen / total;
  }
}
void wet(State &s, const Hull &h, const WaterAt &sea, std::vector<Hit> &logs) {
  struct Pt {
    B v;
    double d;
  };
  const Piece &p = *h.p;
  for (auto &face : p.faces) {
    std::array<Pt, 3> tri;
    std::vector<Pt> poly;
    for (int i = 0; i < 3; i++) {
      B q = s.t * b(p.vertices[face[i]]);
      Water w = sea(out(q));
      tri[i] = {q, q.z() - w.surfaceDown};
    }
    for (int i = 0; i < 3; i++) {
      auto a = tri[i], c = tri[(i + 1) % 3];
      if (a.d > 0)
        poly.push_back(a);
      if ((a.d > 0) != (c.d > 0)) {
        B lo = a.v, hi = c.v;
        for (int j = 0; j < 16; j++) {
          B mid = (lo + hi) * .5;
          bool wet = mid.z() > sea(out(mid)).surfaceDown;
          if (wet == (a.d > 0))
            lo = mid;
          else
            hi = mid;
        }
        poly.push_back({(lo + hi) * .5, 0.});
      }
    }
    for (size_t k = 1; k + 1 < poly.size(); k++) {
      auto a = poly[0], c = poly[k], e = poly[k + 1];
      B cross = (c.v - a.v).cross(e.v - a.v);
      double area = .5 * cross.length();
      if (area < 1e-12)
        continue;
      B n = cross.normalized(), cent = (a.v + c.v + e.v) / 3;
      auto w = sea(out(cent));
      B rel = s.v + s.w.cross(cent - s.t.getOrigin()) - b(w.velocityNED);
      double vn = rel.dot(n);
      B tang = rel - n * vn;
      double sum = a.d + c.d + e.d;
      B fp = -n * (w.density * 9.80665 * area * sum / 3.);
      B fd = -(n * (std::max(0., vn) * std::max(0., vn)) +
               tang * (.006 * tang.length())) *
             (.5 * w.density * area);
      B cp = sum > 1e-10
                 ? (cent * 3 + (a.v * a.d + c.v * c.d + e.v * e.d) / sum) * .25
                 : cent;
      s.f += fp + fd;
      s.m +=
          (cp - s.t.getOrigin()).cross(fp) + (cent - s.t.getOrigin()).cross(fd);
      logs.push_back({Kind::Water, s.body.id, p.id, 0, 0, 0, out(cent),
                      out(fp + fd), area});
    }
  }
}
} // namespace
std::vector<Hit> Batch::prepare(std::uint64_t tick, const std::vector<Body> &bs,
                                const World &world) {
  if (initialized && tick <= previous)
    throw std::invalid_argument("tick repeated or out of order");
  std::set<unsigned> ids;
  std::set<FGFDMExec *> execs;
  std::vector<State> st;
  std::vector<Hit> logs;
  std::vector<Contact> contacts;
  for (auto &b : bs) {
    if (!b.fdm || !b.pieces || !ids.insert(b.id).second ||
        !execs.insert(b.fdm).second)
      throw std::invalid_argument("invalid or duplicate aircraft");
    if (!st.empty() &&
        (std::abs(b.fdm->GetSimTime() - bs.front().fdm->GetSimTime()) > 1e-9 ||
         std::abs(b.fdm->GetDeltaT() - st.front().dt) > 1e-10))
      throw std::invalid_argument("FDMs not at same time/step");
    st.emplace_back(b);
  }
  for (int i = 0; i < (int)st.size(); i++) {
    auto &A = st[i];
    for (auto &ha : A.hulls) {
      if (world.water)
        wet(A, ha, world.water, logs);
      for (auto &tri : world.terrain) {
        B a = b(tri.a), bb = b(tri.b), cc = b(tri.c);
        B lo = a, hi = a;
        lo.setMin(bb);
        lo.setMin(cc);
        hi.setMax(bb);
        hi.setMax(cc);
        B center = A.t.getOrigin(), end = A.pose(1).getOrigin();
        B mn = center, mx = center;
        mn.setMin(end);
        mx.setMax(end);
        B radius(ha.radius + .002, ha.radius + .002, ha.radius + .002);
        mn -= radius;
        mx += radius;
        if (mx.x() < lo.x() || mn.x() > hi.x() || mx.y() < lo.y() ||
            mn.y() > hi.y() || mx.z() < lo.z() || mn.z() > hi.z())
          continue;
        btTriangleShape shape(a, bb, cc);
        shape.setMargin(.0005);
        Contact c{i, -1, ha.p->id, 0, tri.id, 0, 0, B(0, 0, 0), B(0, 0, 0)};
        if (hit(*ha.shape, shape, A, nullptr, c)) {
          flatPatch(ha, A.t, tri, c);
          contacts.push_back(c);
        }
      }
      for (int j = i + 1; j < (int)st.size(); j++) {
        auto &Bb = st[j];
        for (auto &hb : Bb.hulls) {
          double reach =
              ha.radius + hb.radius + ((A.v - Bb.v).length() * A.dt) + .004;
          if ((A.t.getOrigin() - Bb.t.getOrigin()).length2() > reach * reach)
            continue;
          Contact c{i, j, ha.p->id, hb.p->id, 0, 0, 0, B(0, 0, 0), B(0, 0, 0)};
          if (hit(*ha.shape, *hb.shape, A, &Bb, c))
            contacts.push_back(c);
        }
      }
    }
  }
  std::stable_sort(
      contacts.begin(), contacts.end(),
      [](const Contact &a, const Contact &b) { return a.t < b.t; });
  for (auto &c : contacts) {
    auto &A = st[c.a];
    State *D = c.b >= 0 ? &st[c.b] : nullptr;
    B r = c.pos - A.t.getOrigin(),
      rb = D ? c.pos - D->t.getOrigin() : B(0, 0, 0);
    B rv = A.velocity(c.pos) - (D ? D->velocity(c.pos) : B(0, 0, 0));
    double eff = A.effective(r, c.n) + (D ? D->effective(rb, c.n) : 0);
    double vn = rv.dot(c.n),
           bias = std::min(2., .18 * std::max(0., c.depth - .001) / A.dt);
    double jn = std::max(0., (bias - vn) / eff);
    // A settled patch uses implicit spring/damping to support the airframe
    // continuously rather than reissuing a full restitution impulse each tick.
    if (!D && c.t == 0 && std::abs(vn) < 2.) {
      const double w = 65., den = 1 + 2 * w * A.dt + w * w * A.dt * A.dt;
      jn = std::max(0., A.dt * (w * w * c.depth - 2 * w * vn) / (eff * den));
    }
    if (jn <= 1e-10)
      continue;
    B j = c.n * jn, tan = rv - c.n * vn;
    if (tan.length2() > 1e-12) {
      B dir = tan.normalized();
      double kt = A.effective(r, dir) + (D ? D->effective(rb, dir) : 0);
      j -= dir * std::min(.45 * jn, double(tan.length()) / kt);
    }
    A.impulse(j, c.pos);
    if (D)
      D->impulse(-j, c.pos);
    logs.push_back({D ? Kind::Body : Kind::Terrain, A.body.id, c.pa,
                    D ? D->body.id : c.world, c.pb, c.t, out(c.pos),
                    out(j / A.dt)});
  }
  for (auto &s : st) {
    B f = s.t.getBasis().transpose() * s.f / lbf,
      m = s.t.getBasis().transpose() * s.m / (lbf * ft);
    s.body.fdm->SetSurfaceContactLoad(FGColumnVector3(f.x(), f.y(), f.z()),
                                      FGColumnVector3(m.x(), m.y(), m.z()));
  }
  initialized = true;
  previous = tick;
  return logs;
}
} // namespace SurfaceContact
} // namespace JSBSim
