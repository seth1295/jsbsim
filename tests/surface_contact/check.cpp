// SPDX-License-Identifier: LGPL-2.1-or-later
#include "FGFDMExec.h"
#include "contact/FGSurfaceContact.h"
#include "initialization/FGInitialCondition.h"
#include "models/FGAircraft.h"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
using namespace JSBSim;
using namespace JSBSim::SurfaceContact;
#define CHECK(x)                                                               \
  do {                                                                         \
    if (!(x))                                                                  \
      throw std::runtime_error(#x);                                            \
  } while (0)
Piece box(unsigned id, V c, V d) {
  Piece p{id,
          {},
          {{0, 2, 1},
           {0, 3, 2},
           {4, 5, 6},
           {4, 6, 7},
           {0, 1, 5},
           {0, 5, 4},
           {1, 2, 6},
           {1, 6, 5},
           {2, 3, 7},
           {2, 7, 6},
           {3, 0, 4},
           {3, 4, 7}}};
  for (V u : std::vector<V>{{-1, -1, -1},
                            {1, -1, -1},
                            {1, 1, -1},
                            {-1, 1, -1},
                            {-1, -1, 1},
                            {1, -1, 1},
                            {1, 1, 1},
                            {-1, 1, 1}})
    p.vertices.push_back(
        {c[0] + d[0] * u[0], c[1] + d[1] * u[1], c[2] + d[2] * u[2]});
  return p;
}
void init(FGFDMExec &e, const char *dir, double dt, double north = 0,
          double down = 0, double roll = 0, double spin = 0) {
  e.SetDebugLevel(0);
  e.SetRootDir(SGPath(dir));
  e.SetAircraftPath(SGPath("aircraft"));
  e.SetEnginePath(SGPath("engine"));
  e.SetSystemsPath(SGPath("systems"));
  CHECK(e.LoadModel("c172p"));
  e.Setdt(dt);
  auto c = e.GetIC();
  c->SetAltitudeASLFtIC(6000);
  c->SetPhiDegIC(roll);
  c->SetPRadpsIC(spin);
  c->SetVNorthFpsIC(north / .3048);
  c->SetVDownFpsIC(down / .3048);
  CHECK(e.RunIC());
}
void advance(FGFDMExec &e) {
  double t = e.GetSimTime();
  CHECK(e.Run());
  CHECK(std::abs(e.GetSimTime() - t - e.GetDeltaT()) < 1e-9);
}
void dump(const char *test, const Hit &h) {
  std::cout << test << " body=" << h.body << " piece=" << h.piece
            << " other=" << h.other << ":" << h.otherPiece
            << " toi=" << h.timeFraction << " xyz_m=" << h.pointNED[0] << ","
            << h.pointNED[1] << "," << h.pointNED[2]
            << " force_N=" << h.forceNED[0] << "," << h.forceNED[1] << ","
            << h.forceNED[2] << " wet_m2=" << h.wetArea << "\n";
}
int main(int argc, char **argv) {
  try {
    CHECK(argc == 2);
    std::cout << std::setprecision(10);
    const char *dir = argv[1];
    std::vector<Piece> wing{box(7, {0, 1, 0}, {.15, 1, .04})},
        center{box(22, {0, 0, 0}, {.50, .75, .30})};
    {
      FGFDMExec e;
      init(e, dir, .1, 0, 0, -30, 10.4719755);
      Batch batch;
      World world;
      world.terrain.push_back(
          {55, {-.3, 1.99, -.2}, {.3, 1.99, -.2}, {0, 1.99, .2}});
      auto hits = batch.prepare(1, {{1, &e, {0, 0, 0}, &wing}}, world);
      CHECK(!hits.empty());
      dump("rotation_only", hits[0]);
      CHECK(hits[0].timeFraction > 0 && hits[0].timeFraction < 1);
      advance(e);
      CHECK(e.GetAircraft()->in.ExternalForce.Magnitude() > 0);
      advance(e);
      CHECK(e.GetAircraft()->in.ExternalForce.Magnitude() < 1.e-8);
      std::cout << "rotation_end sim_time=" << e.GetSimTime()
                << " unqueued_load=0\n";
    }
    {
      FGFDMExec e;
      init(e, dir, 1. / 480, 10, .4);
      World world;
      world.terrain = {{31, {-100, -50, 0}, {100, -50, 0}, {0, 100, 0}}};
      Batch batch;
      double z0 = e.GetPropagate()->GetAltitudeASL();
      V pos{0, 0, -.3};
      int active = 0, maxRun = 0, run = 0;
      for (int i = 0; i < 240; i++) {
        pos[2] = -.3 + (z0 - e.GetPropagate()->GetAltitudeASL()) * .3048;
        auto hits = batch.prepare(i, {{1, &e, pos, &center}}, world);
        if (!hits.empty()) {
          active++;
          run++;
          if (active < 3)
            dump("scrape", hits[0]);
        } else
          run = 0;
        maxRun = std::max(maxRun, run);
        advance(e);
        pos[0] += e.GetPropagate()->GetVel(1) * .3048 * e.GetDeltaT();
      }
      std::cout << "scrape_ticks=" << active
                << " longest_consecutive=" << maxRun
                << " sim_time=" << e.GetSimTime()
                << " horizontal_mps=" << e.GetPropagate()->GetVel(1) * .3048
                << "\n";
      CHECK(maxRun >= 200);
      CHECK(e.GetPropagate()->GetVel(1) * .3048 > 0);
    }
    {
      FGFDMExec e;
      init(e, dir, .01, 5);
      Batch batch;
      World world;
      double level = 1;
      world.water = [&](V) { return Water{level, {0, 0, 0}, 1000}; };
      Body body{1, &e, {0, 0, 0}, &center};
      CHECK(batch.prepare(0, {body}, world).empty());
      advance(e);
      level = 0;
      auto hits = batch.prepare(1, {body}, world);
      V f{};
      double area = 0;
      for (auto &h : hits) {
        area += h.wetArea;
        for (int i = 0; i < 3; i++)
          f[i] += h.forceNED[i];
      }
      CHECK(!hits.empty());
      dump("water_wet_face", hits[0]);
      advance(e);
      std::cout << "water_total N=" << f[0] << "," << f[1] << "," << f[2]
                << " wet=" << area << "\n";
      CHECK(f[0] < 0 && f[2] < 0);
      CHECK(e.GetAircraft()->in.AeroForce.Magnitude() > 0);
      level = 5;
      CHECK(batch.prepare(2, {body}, world).empty());
      advance(e);
      CHECK(e.GetAircraft()->in.ExternalForce.Magnitude() < 1.e-8);
      std::cout << "water_exit sim_time=" << e.GetSimTime() << " load=0\n";
    }
    {
      FGFDMExec a, b;
      init(a, dir, .02, 4);
      init(b, dir, .02, -4);
      Batch batch;
      World world;
      std::vector<Body> bodies{{11, &a, {-.54, 0, 0}, &center},
                               {12, &b, {.54, 0, 0}, &center}};
      auto hits = batch.prepare(1, bodies, world);
      CHECK(hits.size() == 1);
      dump("pair", hits[0]);
      bool refused = false;
      try {
        batch.prepare(1, bodies, world);
      } catch (std::invalid_argument &) {
        refused = true;
      }
      CHECK(refused);
      advance(a);
      advance(b);
      auto fa = a.GetPropagate()->GetTb2l() * a.GetAircraft()->in.ExternalForce,
           fb = b.GetPropagate()->GetTb2l() * b.GetAircraft()->in.ExternalForce;
      CHECK(fa.Magnitude() > 1);
      CHECK((fa + fb).Magnitude() < .002 * fa.Magnitude());
      std::cout << "pair_sum_lbf=" << (fa + fb).Magnitude()
                << " duplicate_rejected=yes both_at=" << a.GetSimTime() << ","
                << b.GetSimTime() << "\n";
    }
    std::cout << "PASS\n";
    return 0;
  } catch (const std::exception &e) {
    std::cerr << "FAIL " << e.what() << "\n";
    return 1;
  }
}
