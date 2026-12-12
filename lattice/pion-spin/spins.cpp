// O(4) nearest-neighbour spins. No fermions or link fields.
// Compile with g++ -O3 -march=native -std=c++17 spins.cpp -o spins
// Write one record of six native doubles after a fixed number of Wolff flips.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using Spin = std::array<double, 4>;
double dot(const Spin &a, const Spin &b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]+a[3]*b[3];
}

struct Random {
    std::mt19937_64 gen;
    std::normal_distribution<double> normal;
    explicit Random(uint64_t seed):gen(seed) {}
    double uniform() { return (gen() >> 11) * 0x1.0p-53; }
    Spin direction() {
        Spin v;
        for (auto &x:v) x = normal(gen);
        double n = 1/std::sqrt(dot(v,v));
        for (auto &x:v) x *= n;
        return v;
    }
};

template<int D>
class Box {
    int length, size;
    double beta;
    std::vector<Spin> spin;
    std::vector<std::array<int, 2*D>> nbr;
    std::vector<double> cs, sn;
    std::vector<int> members;
    std::vector<unsigned> mark;
    unsigned stamp = 0;
    Random rng;
public:
    Box(int l, double b, uint64_t seed, int cold):length(l), size(1), beta(b), rng(seed) {
        for(int d=0; d<D; ++d) size *= l;
        nbr.resize(size);
        spin.resize(size);
        mark.assign(size, 0);
        members.reserve(size);
        for(int i=0; i<size; ++i) {
            spin[i]=cold ? Spin{1.,0.,0.,0.} : rng.direction();
            int h = 1;
            for (int d=0; d<D; ++d) {
                int p = (i/h) % l;
                nbr[i][2*d] = i+h*(p+1==l ? 1-l : 1);
                nbr[i][2*d+1] = i+h*(p==0 ? l-1 : -1);
                h *= l;
            }
        }
        for(int i=0; i<l; ++i) {
            cs.push_back(std::cos(2*std::acos(-1.)*i/l));
            sn.push_back(std::sin(2*std::acos(-1.)*i/l));
        }
    }

    int cluster() {
        if(++stamp==0) { std::fill(mark.begin(),mark.end(),0); ++stamp; }
        Spin v=rng.direction();
        int start=int(size*rng.uniform());
        mark[start]=stamp;
        members.clear();
        members.push_back(start);
        for(size_t k=0; k<members.size(); ++k) {
            int i=members[k];
            double t = 2*dot(v,spin[i]);
            for (int j:nbr[i]) {
                if(mark[j]==stamp) continue;
                double coeff = beta*t*dot(v,spin[j]);
                if(coeff>0 && rng.uniform() > std::exp(-coeff)) {
                    mark[j]=stamp;
                    members.push_back(j);
                }
            }
            for(int a=0;a<4;++a) spin[i][a]-=t*v[a];
        }
        return int(members.size());
    }

    // Local heat bath for startup, including hot starts where Wolff
    // clusters can initially be small. The field is reweighted later.
    void heatbath() {
        for(int i=0; i<size; ++i) {
            Spin h{};
            for(int j:nbr[i]) for(int a=0; a<4; ++a) h[a]+=spin[j][a];
            double norm=std::sqrt(dot(h,h)), a=beta*norm;
            if(a<1.) {
                do {
                    spin[i]=rng.direction();
                } while(rng.uniform()>std::exp(beta*dot(h,spin[i])-a));
            } else {
                // t=1-cos(theta) has density proportional to
                // exp(-a*t) sqrt(t) sqrt(1-t/2), 0<t<2.
                double r2, t;
                do {
                    r2=0.;
                    for(int j=1; j<4; ++j) {
                        double g=rng.normal(rng.gen);
                        spin[i][j]=g;
                        r2+=g*g;
                    }
                    t=r2/(2*a);
                } while(t>=2 || r2==0 || rng.uniform()>std::sqrt(1-.5*t));
                spin[i][0]=1.-t;
                for(int j=1;j<4;++j) spin[i][j]*=std::sqrt((2-t)/(2*a));
                for(double &u:h) u/=norm;
                // A stable Householder map from +/- e0 to h.
                double sign = h[0]>=0 ? -1. : 1.;
                h[0]-=sign;
                spin[i][0]*=sign;
                double coeff = 2*dot(h,spin[i])/dot(h,h);
                for(int j=0;j<4;++j) spin[i][j]-=coeff*h[j];
            }
        }
    }

    // A fixed-order product of single-site microcanonical reflections.
    void overrelax() {
        for(int i=0; i<size; ++i) {
            Spin h{};
            for(int j:nbr[i]) for(int a=0; a<4; ++a) h[a]+=spin[j][a];
            double norm=dot(h,h);
            if(norm>1.e-25) {
                double fac=2*dot(h,spin[i])/norm;
                for(int a=0; a<4; ++a) spin[i][a]=fac*h[a]-spin[i][a];
            }
        }
    }

    std::array<double,6> measure(double updates) {
        Spin total{};
        std::array<Spin,D> co{}, si{};
        double energy=0, check=0;
        for(int i=0;i<size;++i) {
            const Spin &u=spin[i];
            for(int a=0;a<4;++a) total[a]+=u[a];
            int pos=i;
            for(int d=0;d<D;++d) {
                int k=pos%length;
                pos/=length;
                for(int a=0;a<4;++a) {
                    co[d][a]+=cs[k]*u[a];
                    si[d][a]+=sn[k]*u[a];
                }
                energy += dot(u,spin[nbr[i][2*d]]);
            }
            check=std::max(check,std::abs(dot(u,u)-1.));
        }
        double raw=0, ax=0, mag2=dot(total,total);
        for(int d=0;d<D;++d) {
            raw+=dot(co[d],co[d])+dot(si[d],si[d]);
            double a=dot(co[d],total), b=dot(si[d],total);
            ax+=(a*a+b*b)/mag2;
        }
        if(!(check < 1e-8 && mag2>0)) throw std::runtime_error("invalid spin norm");
        return {energy,std::sqrt(mag2),raw/D,ax/D,updates/size,check};
    }
};

template<int D>
void run(int l, double b, uint64_t seed, int cold, int hits, int relax,
         int burn, int samples, const char* file) {
    Box<D> box(l,b,seed,cold);
    std::ofstream out(file,std::ios::binary);
    if(!out) throw std::runtime_error("cannot open measurement path");
    for (int j=0;j<40;++j) {
        box.heatbath();
        box.overrelax();
    }
    for(int n=-burn; n<samples; ++n) {
        double steps=0;
        for(int j=0;j<hits;++j) steps+=box.cluster();
        for(int j=0;j<relax;++j) box.overrelax();
        if(n>=0) {
            auto values=box.measure(steps);
            out.write(reinterpret_cast<const char*>(values.data()),sizeof(values));
            if(!out) throw std::runtime_error("cannot write measurement");
            if((n&127)==127) out.flush();
        }
    }
}

int main(int argc,char** argv) {
    if(argc!=11) {
        std::cerr<<"usage: spins D L beta seed cold hits relax burn samples path\n";
        return 2;
    }
    int d=std::stoi(argv[1]), l=std::stoi(argv[2]);
    double b=std::stod(argv[3]);
    auto seed=std::stoull(argv[4]);
    int cold=std::stoi(argv[5]), hits=std::stoi(argv[6]), relax=std::stoi(argv[7]);
    int burn=std::stoi(argv[8]), samples=std::stoi(argv[9]);
    if(d<1 || d>4 || l<3 || std::pow(l,d)>2.e7 || !std::isfinite(b) || b<0 || hits<1 ||
       relax<0 || samples<1 || burn<0) return 2;
    #define DISPATCH(D) case D:run<D>(l,b,seed,cold,hits,relax,burn,samples,argv[10]);break
    switch(d) { DISPATCH(1); DISPATCH(2); DISPATCH(3); DISPATCH(4); }
    return 0;
}
