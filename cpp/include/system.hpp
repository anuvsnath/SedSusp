#pragma once
#include <algorithm>
#include <vector>
#ifdef USE_MPI
#include <mpi.h>
#endif
#include "kernels.hpp"

using Field = std::vector<Vec3>;

// out[i] = f(i) for all i, shared between OpenMP threads and/or MPI ranks.
template <class F>
void forEachParticle(Field& out, F f) {
    int n = static_cast<int>(out.size()), lo = 0, hi = n;
#ifdef USE_MPI
    int size, rank;
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    std::vector<int> count(size), disp(size);
    for (int p = 0; p < size; ++p) {
        int a = static_cast<long>(n)*p/size, b = static_cast<long>(n)*(p+1)/size;
        disp[p] = 3*a; count[p] = 3*(b - a);
    }
    lo = disp[rank]/3; hi = lo + count[rank]/3;
#endif
#pragma omp parallel for schedule(static)
    for (int i = lo; i < hi; ++i) out[i] = f(i);
#ifdef USE_MPI
    static_assert(sizeof(Vec3) == 3*sizeof(double), "Vec3 must be packed");
    MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, out.data(), count.data(),
                   disp.data(), MPI_DOUBLE, MPI_COMM_WORLD);
#endif
}

struct State { Field x, v; };

// Right-hand side of dx/dt, dv/dt.
// Units: length = cloud radius, velocity = initial settling speed of the cloud.
class System {
public:
    System(const Params& p) : p_(p), kernel_(makeKernel(p)), VR_(5.0/(6.0*p.N*p.eps)),
        drag_(p.N) {}
    bool inertial() const { return p_.St > 0 && !p_.small_st; }

    State derivative(const State& s) {
        State d{Field(p_.N), Field(p_.N)};
        if (p_.method == "direct") direct(s, d); else mobility(s, d);
        return d;
    }

private:
    const Params& p_;
    std::unique_ptr<Kernel> kernel_;
    double VR_;
    Field drag_;   // last drag solution, used as the next initial guess

    double radius(int i) const { return i < p_.N/2 ? 1 : p_.a2; }
    double density(int i) const { return i < p_.N/2 ? 1 : p_.rho2; }

    // Short-range repulsion F0 alpha / (exp(alpha h) - 1), h = surface gap.
    Vec3 repulsion(const Field& x, int i) const {
        double a = p_.eps, F0 = 5*a*VR_, alpha = 227/a;
        Vec3 sum;
        for (int j = 0; j < p_.N; ++j) {
            Vec3 r = x[i] - x[j];
            double R = r.norm(), h = std::max(R - a*(radius(i) + radius(j)), 0.01*a);
            if (j == i || R == 0 || alpha*h > 50) continue;
            sum += r*(F0*alpha/std::expm1(alpha*h)/R);
        }
        return sum;
    }

    // Point particles in the frame of an isolated (mean) particle.
    void direct(const State& s, State& d) {
        Field u(p_.N);
        forEachParticle(u, [&](int i) {
            Vec3 sum;
            for (int j = 0; j < p_.N; ++j) {
                if (j == i) continue;                  // no self-interaction
                double w = std::pow(radius(j), 3)*density(j);
                sum += kernel_->velocity(s.x[i] - s.x[j], {0, 0, -VR_*w}, {});
            }
            double tau = radius(i)*radius(i)*density(i);
            sum.z += -VR_*(tau - 1);                   // differential settling
            if (p_.repulsion) sum += repulsion(s.x, i)*(1/radius(i));
            return sum;
        });
        if (p_.small_st) {                             // v = u - St (u.grad)u
            auto& st = static_cast<Stokeslet&>(*kernel_);
            forEachParticle(d.x, [&](int i) {
                Vec3 a;
                for (int j = 0; j < p_.N; ++j)
                    if (j != i) a += st.advect(s.x[i] - s.x[j], {0, 0, -VR_}, u[i]);
                return u[i] - a*p_.St;
            });
        } else if (p_.St > 0) {
            for (int i = 0; i < p_.N; ++i) {
                d.x[i] = s.v[i];
                d.v[i] = (u[i] - s.v[i])*(1/(p_.St*radius(i)*radius(i)*density(i)));
            }
        } else d.x = u;
    }

    // y = M f, matrix-free. v sets the Oseen wake direction.
    Field apply(const State& s, const Field& v, const Field& f) const {
        Field y(p_.N);
        forEachParticle(y, [&](int i) {
            Vec3 sum = f[i];
            for (int j = 0; j < p_.N; ++j)
                if (j != i) sum += kernel_->velocity(s.x[i] - s.x[j], f[j], v[j]);
            return sum;
        });
        return y;
    }

    static double dot(const Field& a, const Field& b) {
        double s = 0;
        for (size_t i = 0; i < a.size(); ++i) s += a[i].dot(b[i]);
        return s;
    }
    static Field axpy(const Field& a, double c, const Field& b) {
        Field r(a.size());
        for (size_t i = 0; i < a.size(); ++i) r[i] = a[i] + b[i]*c;
        return r;
    }

    // BiCGSTAB: works for the non-symmetric Oseen matrix, where CG does not.
    void solve(const State& s, const Field& b, Field& f) const {
        Field r = axpy(b, -1, apply(s, s.v, f)), r0 = r, q(p_.N), v(p_.N);
        double rho = 1, alpha = 1, omega = 1, tol = 1e-20*dot(b, b) + 1e-30;
        for (int it = 0; it < 500; ++it) {
            if (dot(r, r) <= tol) return;
            double rho1 = dot(r0, r), beta = (rho1/rho)*(alpha/omega);
            rho = rho1;
            q = axpy(r, beta, axpy(q, -omega, v));
            v = apply(s, s.v, q);
            alpha = rho/dot(r0, v);
            Field h = axpy(r, -alpha, v);
            if (dot(h, h) <= tol) { f = axpy(f, alpha, q); return; }
            Field t = apply(s, s.v, h);
            omega = dot(t, h)/dot(t, t);
            f = axpy(axpy(f, alpha, q), omega, h);
            r = axpy(h, -omega, t);
        }
        throw std::runtime_error("BiCGSTAB did not converge (overlapping particles? try kernel=rpy)");
    }

    // Laboratory frame: gravity on every particle, drag from the mobility matrix.
    void mobility(const State& s, State& d) {
        Field ext(p_.N, Vec3{0, 0, -VR_});
        if (p_.repulsion)
            forEachParticle(ext, [&](int i) { return Vec3{0, 0, -VR_} + repulsion(s.x, i); });
        if (p_.St > 0) {                  // M f = -v ;  St dv/dt = F_ext + f
            solve(s, axpy(Field(p_.N), -1, s.v), drag_);
            d.x = s.v;
            d.v = axpy(Field(p_.N), 1/p_.St, axpy(ext, 1, drag_));
        } else if (p_.kernel == "oseen" && p_.Re > 0) {   // wake depends on v: iterate
            Field v = s.v;
            for (int it = 0; it < 3; ++it) v = apply(s, v, ext);
            d.x = v;
        } else d.x = apply(s, s.v, ext);  // v = M F_ext
    }
};
