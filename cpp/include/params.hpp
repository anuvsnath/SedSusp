#pragma once
#include <map>
#include <string>
#include <stdexcept>

// All settings, given on the command line as key=value.
struct Params {
    std::string method = "direct";    // direct | mobility
    std::string kernel = "stokeslet"; // stokeslet | rpy | oseen
    std::string output = "out.txt", input;
    int    N = 500, seed = 1, save_every = 10;
    double eps = 0.01;     // particle radius / cloud radius
    double St = 0;         // Stokes number (0 = no inertia)
    int    small_st = 0;   // 1: first-order-in-St velocity (direct + stokeslet, St>0)
    double inertial_length = 0; // oseen: fixed wake along -z (> 0)
    double Re = 0;         // oseen: wake follows each particle's velocity (mobility only)
    int    drag_corr = 0;  // 1: factor 1+0.15(2 eps Re |v|)^0.687 on the coupling
    int    repulsion = 0;
    double min_sep = 2.0;  // initial centre distance, in particle radii
    double a2 = 1, rho2 = 1;  // second half of particles: radius and density ratio (direct)
    double dt = 0.1, tmax = 10;

    void parse(int argc, char** argv) {
        std::map<std::string, std::string*> s = {{"method",&method},{"kernel",&kernel},
            {"output",&output},{"input",&input}};
        std::map<std::string, int*> n = {{"N",&N},{"seed",&seed},{"save_every",&save_every},
            {"small_st",&small_st},{"drag_corr",&drag_corr},{"repulsion",&repulsion}};
        std::map<std::string, double*> d = {{"eps",&eps},{"St",&St},{"inertial_length",&inertial_length},
            {"Re",&Re},{"min_sep",&min_sep},{"a2",&a2},{"rho2",&rho2},{"dt",&dt},{"tmax",&tmax}};
        for (int i = 1; i < argc; ++i) {
            std::string a = argv[i];
            auto p = a.find('=');
            std::string k = a.substr(0, p), v = p == std::string::npos ? "" : a.substr(p+1);
            if (s.count(k)) *s[k] = v;
            else if (n.count(k)) *n[k] = std::stoi(v);
            else if (d.count(k)) *d[k] = std::stod(v);
            else throw std::runtime_error("unknown option: " + a);
        }
        if (method != "direct" && method != "mobility") throw std::runtime_error("bad method");
        if (N < 1 || dt <= 0 || save_every < 1 || eps <= 0) throw std::runtime_error("bad N, dt, save_every or eps");
        if (kernel == "oseen" && inertial_length <= 0 && !(Re > 0 && method == "mobility"))
            throw std::runtime_error("oseen needs inertial_length>0, or Re>0 with method=mobility");
        if (small_st && !(method == "direct" && kernel == "stokeslet" && St > 0))
            throw std::runtime_error("small_st needs method=direct kernel=stokeslet St>0");
        if ((a2 != 1 || rho2 != 1) && (method != "direct" || small_st))
            throw std::runtime_error("a2/rho2 need method=direct without small_st");
    }
};
