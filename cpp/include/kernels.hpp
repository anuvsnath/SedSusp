#pragma once
#include <memory>
#include "params.hpp"
#include "vec3.hpp"

// Velocity induced at separation r = x_i - x_j by a force F on particle j.
// F is in velocity units (an isolated particle moves with velocity F).
class Kernel {
public:
    explicit Kernel(double eps) : c_(0.75*eps) {}
    virtual ~Kernel() = default;
    virtual Vec3 velocity(const Vec3& r, const Vec3& F, const Vec3& vj) const = 0;
protected:
    double c_;
};

class Stokeslet : public Kernel {
public:
    using Kernel::Kernel;
    Vec3 velocity(const Vec3& r, const Vec3& F, const Vec3&) const override {
        double R = r.norm();
        if (R == 0) return {};
        Vec3 n = r*(1/R);
        return (F + n*n.dot(F))*(c_/R);
    }
    // (w . grad) of the velocity above, used by the small-St expansion
    Vec3 advect(const Vec3& r, const Vec3& F, const Vec3& w) const {
        double R = r.norm();
        if (R == 0) return {};
        Vec3 n = r*(1/R);
        double nF = n.dot(F), nw = n.dot(w);
        return (F*(-nw) + n*F.dot(w) + w*nF - n*(3*nF*nw))*(c_/(R*R));
    }
};

// Rotne-Prager-Yamakawa, including the overlapping form (positive definite).
class Rpy : public Kernel {
public:
    Rpy(double eps) : Kernel(eps), a_(eps) {}
    Vec3 velocity(const Vec3& r, const Vec3& F, const Vec3&) const override {
        double R = r.norm();
        if (R == 0) return F;
        Vec3 n = r*(1/R);
        double nF = n.dot(F);
        if (R >= 2*a_) {
            double m1 = c_/R, m2 = 0.5*std::pow(a_/R, 3);
            return (F + n*nF)*m1 + (F - n*(3*nF))*m2;
        }
        double q = R/a_;
        return F*(1 - 9*q/32) + n*(nF*3*q/32);
    }
private:
    double a_;
};

// Point force with fore-aft asymmetric Oseen wake.
class Oseen : public Kernel {
public:
    Oseen(const Params& p) : Kernel(p.eps), l_(p.inertial_length),
        Re_(p.Re), RRe_(2*p.eps*p.Re), corr_(p.drag_corr) {}
    Vec3 velocity(const Vec3& r, const Vec3& F, const Vec3& vj) const override {
        double R = r.norm();
        if (R == 0) return {};
        Vec3 n = r*(1/R), p{0, 0, -1};   // p: direction of motion of the source
        double V = vj.norm(), k;
        if (l_ > 0) k = 0.5/l_;
        else { k = 0.5*V*Re_; if (V > 0) p = vj*(1/V); }
        double eta = k*R*(1 + p.dot(n)); // zero directly in the wake
        double E = std::exp(-eta), g, h; // g = (1-E)/eta, h = (E-g)/eta
        if (eta < 1e-4) { g = 1 - eta/2; h = -0.5 + eta/3; }
        else            { g = -std::expm1(-eta)/eta; h = (E - g)/eta; }
        Vec3 s = n + p;
        Vec3 u = F*(2*E - g) + n*(g*n.dot(F)) + s*(-k*R*h*s.dot(F));
        double f = (corr_ && l_ <= 0) ? 1 + 0.15*std::pow(RRe_*V, 0.687) : 1;
        return u*(f*c_/R);
    }
private:
    double l_, Re_, RRe_;
    int corr_;
};

inline std::unique_ptr<Kernel> makeKernel(const Params& p) {
    if (p.kernel == "stokeslet") return std::make_unique<Stokeslet>(p.eps);
    if (p.kernel == "rpy")       return std::make_unique<Rpy>(p.eps);
    if (p.kernel == "oseen")     return std::make_unique<Oseen>(p);
    throw std::runtime_error("unknown kernel: " + p.kernel);
}
