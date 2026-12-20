// SPDX-License-Identifier: LGPL-2.1-or-later
#pragma once
#include "../JSBSim_API.h"
#include <string>

namespace JSBSim::Suspension {
struct Vec { double x=0,y=0,z=0; };
struct JSBSIM_API Mat { double m[3][3]; Vec mul(Vec) const; Vec tmul(Vec) const; };
struct LegParams {
    std::string name; int side = 0; bool steerable = false;
    Vec wheel, trunnion;
    double radius, rimRadius, section, k1, k3, ct, rimK;
    double stroke, area, p1, l1, p2, l2, n;
    double cComp, cReb, cLin, kTop, cTop, kBottom, cBottom;
    double meterStart, meterEnd;
    double unsprung;
    double muRoll, muBrake, muSide, alphaSat, muMax, burstMuRoll, burstMuSide;
    double limit, ultimateFactor, bottomRate, burstFrac, burstSide, leak, bendDeg, toeDeg;
};
struct LegState {
    double peakS = 0, s = 0, sdot = 0, strutN = 0, tyreN = 0, defl = 0, side = 0, peak = 0, damageTime = -1;
    int wow = 0, stage = 0, burst = 0, bottomed = 0;
    double leak = 1, bend = 0, toe = 0;
};

// An airborne leg still integrates its strut but has no tyre support.
enum SurfaceKind { Disabled=0, MovingSupport=1, PlaneFallback=2, FixedSupport=3, Airborne=4 };
struct StepInput {
    Mat bodyToNed;
    Vec bodyRates, cgVelocityNed, displacementNed, attachmentOffsetBody;
    Vec planePointNed, planeNormalNed{0,0,-1}, planeVelocityNed;
    int surfaceKind=Disabled;
    double elapsed=0, dt=0, simTime=0, steerDeg=0, brakeL=0, brakeR=0;
    int inner=16;
};
struct Load { Vec forceNed, pointBody; bool supported; double dampingN; };
// DampingN is the signed mean (per inner step) metered oil and linear
// damping plus active stop damping. It excludes gas spring and tyre loads.
JSBSIM_API Load StepLeg(const LegParams&, LegState&, const StepInput&);
}
