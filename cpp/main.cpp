// Sedimentation of hydrodynamically interacting particles.
// Usage: ./settle key=value ...   (see include/params.hpp)
#include <cstdio>
#include <fstream>
#include <iostream>
#include <random>
#include "system.hpp"

static Field initialPositions(const Params& p) {
    Field x;
    if (!p.input.empty()) {
        std::ifstream in(p.input);
        Vec3 r;
        while (static_cast<int>(x.size()) < p.N && in >> r.x >> r.y >> r.z) x.push_back(r);
        if (static_cast<int>(x.size()) != p.N) throw std::runtime_error("input has fewer than N particles");
        return x;
    }
    std::mt19937 gen(p.seed);             // uniform in the unit sphere, reproducible
    auto U = [&] { return 2*(gen()/4294967296.0) - 1; };
    for (long tries = 0; static_cast<int>(x.size()) < p.N; ++tries) {
        if (tries > 1000L*p.N) throw std::runtime_error("cannot place particles: reduce N, eps or min_sep");
        Vec3 r; r.x = U(); r.y = U(); r.z = U();
        if (r.dot(r) > 1) continue;
        bool ok = true;
        for (const Vec3& o : x)
            if ((r - o).norm() < p.min_sep*p.eps) { ok = false; break; }
        if (ok) x.push_back(r);
    }
    return x;
}

static State step(System& sys, const State& s, const State& k1, double dt) {
    auto add = [](const State& a, double c, const State& b) {
        State r = a;
        for (size_t i = 0; i < r.x.size(); ++i) { r.x[i] += b.x[i]*c; r.v[i] += b.v[i]*c; }
        return r;
    };
    // RK4: every particle is advanced together in each stage.
    State y = add(s, dt/2, k1);
    if (!sys.inertial()) y.v = k1.x;
    State k2 = sys.derivative(y);
    y = add(s, dt/2, k2); if (!sys.inertial()) y.v = k2.x;
    State k3 = sys.derivative(y);
    y = add(s, dt, k3);   if (!sys.inertial()) y.v = k3.x;
    State k4 = sys.derivative(y);
    State r = add(add(add(add(s, dt/6, k1), dt/3, k2), dt/3, k3), dt/6, k4);
    if (!sys.inertial()) r.v = k1.x;
    return r;
}

int main(int argc, char** argv) {
    int rank = 0;
#ifdef USE_MPI
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif
    try {
        Params p;
        p.parse(argc, argv);
        System sys(p);
        State s{initialPositions(p), Field(p.N)};
        std::FILE* out = nullptr;
        if (rank == 0 && !(out = std::fopen(p.output.c_str(), "w")))
            throw std::runtime_error("cannot write " + p.output);
        if (out) std::fprintf(out, "# N=%d\n# t x y z vx vy vz\n", p.N);
        long steps = std::lround(p.tmax/p.dt);
        for (long n = 0; n <= steps; ++n) {
            State k1 = sys.derivative(s);
            if (!sys.inertial()) s.v = k1.x;
            if (out && n % p.save_every == 0)
                for (int i = 0; i < p.N; ++i)
                    std::fprintf(out, "%.10g %.10g %.10g %.10g %.10g %.10g %.10g\n", n*p.dt,
                        s.x[i].x, s.x[i].y, s.x[i].z, s.v[i].x, s.v[i].y, s.v[i].z);
            if (n == steps) break;
            s = step(sys, s, k1, p.dt);
            for (const Vec3& r : s.x)
                if (!std::isfinite(r.dot(r))) throw std::runtime_error("blew up: reduce dt");
        }
        if (out) std::fclose(out);
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << '\n';
#ifdef USE_MPI
        MPI_Abort(MPI_COMM_WORLD, 1);
#endif
        return 1;
    }
#ifdef USE_MPI
    MPI_Finalize();
#endif
}
