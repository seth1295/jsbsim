// SPDX-License-Identifier: LGPL-2.1-or-later
// SI suspension integration ported from the project-owned legacy suspension.
#include "FGSuspensionStep.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace JSBSim::Suspension {
    Vec Mat::mul(Vec v) const { return {m[0][0]*v.x + m[0][1]*v.y + m[0][2]*v.z, m[1][0]*v.x + m[1][1]*v.y + m[1][2]*v.z, m[2][0]*v.x + m[2][1]*v.y + m[2][2]*v.z}; }
    Vec Mat::tmul(Vec v) const { return {m[0][0]*v.x + m[1][0]*v.y + m[2][0]*v.z, m[0][1]*v.x + m[1][1]*v.y + m[2][1]*v.z, m[0][2]*v.x + m[1][2]*v.y + m[2][2]*v.z}; }
namespace {
constexpr double kG=9.80665, kPatm=101325.0, kDeg=3.14159265358979323846/180.0;
inline Vec operator+(Vec a, Vec b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Vec operator-(Vec a, Vec b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Vec operator*(Vec a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline double dot(Vec a, Vec b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec cross(Vec a, Vec b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
inline double len(Vec a) { return std::sqrt(dot(a, a)); }
inline Vec norm(Vec a) { double l = len(a); return l > 1e-12 ? a * (1.0 / l) : Vec{}; }

Vec RotX(Vec v, double a) { double c = std::cos(a), s = std::sin(a); return {v.x, c*v.y - s*v.z, s*v.y + c*v.z}; }
Vec RotY(Vec v, double a) { double c = std::cos(a), s = std::sin(a); return {c*v.x + s*v.z, v.y, -s*v.x + c*v.z}; }
Vec RotZ(Vec v, double a) { double c = std::cos(a), s = std::sin(a); return {c*v.x - s*v.y, s*v.x + c*v.y, v.z}; }

double GasForce(const LegParams& L, double s, double leak) {
    double P1 = L.p1 * leak + kPatm, P2 = L.p2 + kPatm, P;
    s = std::max(0.0, s);
    double v1 = L.l1 - s;
    double p1only = v1 > 0.02 * L.l1 ? P1 * std::pow(L.l1 / v1, L.n) : P1 * std::pow(50.0, L.n) * (1 + (0.02 * L.l1 - v1) / (0.02 * L.l1));
    if (L.l2 <= 0 || p1only < P2) P = p1only;
    else {
        // Two chambers in series once the primary reaches the secondary preload: same pressure, volumes add.
        double rem = L.l1 + L.l2 - s;
        if (rem < 0.01 * (L.l1 + L.l2)) rem = 0.01 * (L.l1 + L.l2);
        double x = std::log(P2), a = std::log(P1), b = std::log(P2);
        for (int i = 0; i < 40; ++i) {
            double t1 = L.l1 * std::exp((a - x) / L.n), t2 = L.l2 * std::exp((b - x) / L.n);
            double g = t1 + t2 - rem, dg = -(t1 + t2) / L.n;
            double step = g / dg; x -= step;
            if (std::fabs(step) < 1e-10) break;
        }
        P = std::exp(x);
    }
    return (P - kPatm) * L.area;
}

double StrutForce(const LegParams& L, const LegState& S, double s, double sdot) {
    // Metering pin: the compression orifice closes as the strut strokes, so damping rises along the stroke.
    double meter = L.meterStart + (L.meterEnd - L.meterStart) * std::clamp(s / L.stroke, 0.0, 1.0);
    double F = GasForce(L, s, S.leak) + L.cLin * sdot + (sdot > 0 ? L.cComp * meter * sdot * sdot : -L.cReb * sdot * sdot);
    if (s < 0) F += L.kTop * s + L.cTop * sdot;
    if (s > L.stroke) F += L.kBottom * (s - L.stroke) + L.cBottom * std::max(0.0, sdot);
    return F;
}
double TyreForce(const LegParams& L, const LegState& S, double d, double ddot) {
    if (d <= 0) return 0;
    double N;
    if (S.burst) N = L.rimK * d + 0.05 * L.rimK * 0.01 * ddot;
    else {
        N = L.k1 * d + L.k3 * d * d * d + L.ct * ddot;
        double flat = 0.95 * L.section;
        if (d > flat) N += L.rimK * (d - flat);
    }
    return std::max(0.0, N);
}

void Damage(const LegParams& L, LegState& S, double F, double t) {
    if (S.stage < 2 && F > L.limit * L.ultimateFactor) { S.stage = 2; S.damageTime = t; }
    bool hardBottom = S.s > L.stroke && S.sdot > L.bottomRate;
    if (S.stage == 0 && (F > L.limit || hardBottom)) {
        S.stage = 1; S.leak = L.leak; S.bend = L.bendDeg; S.toe = L.toeDeg; S.damageTime = t;
    }
}

Vec BentAxis(const LegParams& L, const LegState& S) {
    Vec a{0, 0, 1};
    double b = S.bend * kDeg;
    if (L.side != 0) return RotX(a, L.side < 0 ? b : -b);
    return RotY(a, -b);
}
Vec BentWheel(const LegParams& L, const LegState& S) {
    Vec rel = L.wheel - L.trunnion, out;
    double b = S.bend * kDeg;
    out = L.side != 0 ? RotX(rel, L.side < 0 ? b : -b) : RotY(rel, -b);
    return L.trunnion + out;
}

}
Load StepLeg(const LegParams& L, LegState& S, const StepInput& in) {
    if (in.surfaceKind == Disabled) {
        S.strutN = S.tyreN = S.defl = S.side = 0.; S.wow = 0;
        return {{}, {}, false, 0.};
    }
    if (!(in.dt > 0) || in.inner < 1) throw std::invalid_argument("invalid suspension step");
    const auto& T=in.bodyToNed;
    const auto w=in.bodyRates, vcg=in.cgVelocityNed;
    Vec P = in.planePointNed + in.planeVelocityNed * in.elapsed, n = norm(in.planeNormalNed);
    Vec ab = BentAxis(L, S), wb = BentWheel(L, S) + in.attachmentOffsetBody;
    Vec A = T.mul(ab), W0 = in.displacementNed + T.mul(wb), V0 = vcg + T.mul(cross(w, wb));
    double nA = dot(n, A), dist0 = dot(n, W0 - P), vrel = dot(n, V0 - in.planeVelocityNed);
    double R = S.burst ? L.rimRadius : L.radius;
    double m = L.unsprung, h = in.dt / in.inner, sumAir = 0, sumN = 0, sumD = 0, sumDamping = 0;
    if (S.stage == 2) {
        S.strutN = S.tyreN = S.defl = 0; S.wow = 0;
        return {{}, wb, false, 0.};
    }
    const bool supportPlane = in.surfaceKind == MovingSupport || in.surfaceKind == PlaneFallback ||
                              in.surfaceKind == FixedSupport;
    for (int j = 0; j < in.inner; ++j) {
        double tau = j * h, dist = dist0 + vrel * tau - nA * S.s;
        double d = supportPlane ? R - dist : -1, ddot = -(vrel - nA * S.sdot);
        double N = TyreForce(L, S, d, ddot);
        double F = StrutForce(L, S, S.s, S.sdot);
        double meter = L.meterStart + (L.meterEnd - L.meterStart) * std::clamp(S.s / L.stroke, 0.0, 1.0);
        double damping = L.cLin * S.sdot + (S.sdot > 0 ? L.cComp * meter * S.sdot * S.sdot : -L.cReb * S.sdot * S.sdot);
        if (S.s < 0) damping += L.cTop * S.sdot;
        if (S.s > L.stroke) damping += L.cBottom * std::max(0.0, S.sdot);
        sumDamping += damping;
        double acc = (N * (-nA) - F) / m - kG * A.z;
        S.sdot += acc * h; S.s += S.sdot * h;
        double Fair = F + m * kG * A.z;
        sumAir += Fair; sumN += N; sumD += std::max(0.0, d);

        if (S.s > L.stroke) S.bottomed = 1;
        S.peakS = std::max(S.peakS, S.s);
        S.peak = std::max(S.peak, F);
        Damage(L, S, F, in.simTime);
        if (!S.burst && d > L.burstFrac * L.section) { S.burst = 1; S.damageTime = in.simTime; R = L.rimRadius; }
        if (S.stage == 2) break;
    }
    double Fair = sumAir / in.inner, N = sumN / in.inner;
    S.strutN = Fair; S.tyreN = N; S.defl = sumD / in.inner; S.wow = N > 1.0;
    if (S.stage == 2) { S.strutN = S.tyreN = 0; S.wow = 0; return {{}, wb, false, sumDamping / in.inner}; }
    // Wheel friction (rolling, braking, cornering with a saturating slip-angle curve), friction circle limited.
    Vec Fric{};
    if (N > 0) {
        double yaw = 0;
        if (L.steerable) yaw = in.steerDeg * kDeg;
        if (L.side != 0) yaw = L.side * S.toe * kDeg;
        Vec f = T.mul(RotZ(Vec{1, 0, 0}, yaw));
        f = norm(f - n * dot(f, n));
        Vec sd = cross(n, f);
        Vec vr = V0 - in.planeVelocityNed, vt = vr - n * dot(vr, n);
        double vl = dot(vt, f), vs = dot(vt, sd);
        double brake = L.side < 0 ? in.brakeL : L.side > 0 ? in.brakeR : 0;
        double muL = (S.burst ? L.burstMuRoll : L.muRoll) + L.muBrake * brake;
        double Fl = -muL * N * std::tanh(vl / 0.05);
        double alpha = std::atan2(vs, std::max(std::fabs(vl), 1.5));
        double muS = S.burst ? L.burstMuSide : L.muSide;
        double Fs = -muS * N * std::clamp(alpha / L.alphaSat, -1.0, 1.0);
        double mag = std::hypot(Fl, Fs), cap = L.muMax * N;
        if (mag > cap && mag > 0) { Fl *= cap / mag; Fs *= cap / mag; }
        S.side = Fs;
        if (!S.burst && std::fabs(Fs) > L.burstSide) { S.burst = 1; S.damageTime = in.simTime; }
        Fric = f * Fl + sd * Fs;
    } else S.side = 0;
    Vec up = A * -1.0;
    Vec Ftotal = up * Fair + (n - up * dot(n, up)) * N + Fric;
    Vec pointBody = (wb - ab * S.s) - T.tmul(n) * R;
    return {Ftotal, pointBody, N > 0, sumDamping / in.inner};
}
}
