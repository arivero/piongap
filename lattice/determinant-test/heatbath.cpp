#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>

namespace {
struct Quaternion { double w, x, y, z; };
static_assert(sizeof(Quaternion) == 4 * sizeof(double));

Quaternion product(Quaternion a, Quaternion b) {
    return {a.w*b.w-a.x*b.x-a.y*b.y-a.z*b.z,
            a.w*b.x+a.x*b.w+a.y*b.z-a.z*b.y,
            a.w*b.y-a.x*b.z+a.y*b.w+a.z*b.x,
            a.w*b.z+a.x*b.y-a.y*b.x+a.z*b.w};
}
Quaternion adjoint(Quaternion a) { return {a.w,-a.x,-a.y,-a.z}; }
Quaternion scaled(Quaternion a, double s) { return {s*a.w,s*a.x,s*a.y,s*a.z}; }
void add(Quaternion& a, Quaternion b) { a.w+=b.w; a.x+=b.x; a.y+=b.y; a.z+=b.z; }
}

// U = q0 I - i (qx sigma1 + qy sigma2 + qz sigma3).
void sample(Quaternion* u, const int* forward, const int* backward, int sites,
            double beta, double spatial_winding, int sweeps, std::uint64_t seed) {
    std::mt19937_64 generator(seed);
    std::uniform_real_distribution<double> uniform(0.,1.);
    for (int pass=0; pass<sweeps; ++pass) for (int x=0; x<sites; ++x) {
        for (int mu=0; mu<4; ++mu) {
            Quaternion staple{};
            const int xm=forward[4*x+mu];
            for (int nu=0; nu<4; ++nu) if (nu!=mu) {
                const int xp=forward[4*x+nu], xb=backward[4*x+nu];
                add(staple,product(product(u[4*x+nu],u[4*xp+mu]),adjoint(u[4*xm+nu])));
                add(staple,product(product(adjoint(u[4*xb+nu]),u[4*xb+mu]),
                                   u[4*forward[4*xb+mu]+nu]));
            }
            if (spatial_winding!=0.) {
                staple=scaled(staple,beta);
                if (mu>0) {
                    // A three-link spatial cycle contributes once per geometric line.
                    const int xmm=forward[4*xm+mu];
                    add(staple,scaled(adjoint(product(u[4*xm+mu],u[4*xmm+mu])),spatial_winding));
                }
            }
            const double n=std::sqrt(staple.w*staple.w+staple.x*staple.x+
                                     staple.y*staple.y+staple.z*staple.z);
            const double lambda=spatial_winding==0. ? beta*n : n;
            double w, transverse;
            do {
                const double r=uniform(generator);
                w = lambda<1.e-12 ? 2.*r-1. : 1.+std::log1p(r*std::expm1(-2.*lambda))/lambda;
                transverse=std::sqrt(std::max(0.,1.-w*w));
            } while (uniform(generator)>transverse);
            const double z=2.*uniform(generator)-1., phi=6.2831853071795864769*uniform(generator);
            const double radius=transverse*std::sqrt(std::max(0.,1.-z*z));
            Quaternion noise{w,radius*std::cos(phi),radius*std::sin(phi),transverse*z};
            u[4*x+mu]=n>0. ? product(noise,scaled(staple,1./n)) : noise;
        }
    }
}

extern "C" void heatbath(Quaternion* u, const int* forward, const int* backward,
                         int sites, double beta, int sweeps, std::uint64_t seed) {
    sample(u,forward,backward,sites,beta,0.,sweeps,seed);
}

extern "C" void heatbath_hopping(Quaternion* u, const int* forward, const int* backward,
                                 int sites, double beta, double spatial_winding,
                                 int sweeps, std::uint64_t seed) {
    sample(u,forward,backward,sites,beta,spatial_winding,sweeps,seed);
}
