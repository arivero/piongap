// Independent positive-field simulation. No cluster construction.
// One sweep of exact heat-bath steps, then a state-independent random
// number of red/black microcanonical sweeps. Even periodic lattices.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>

using Vector = std::array<double,4>;
inline double product(const Vector& a, const Vector& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]+a[3]*b[3];
}

template<int D>
class Lattice {
    int length;
    int volume;
    double beta;
    double field;
    std::mt19937_64 random;
    std::normal_distribution<double> gaussian;
    std::vector<Vector> state;
    std::vector<std::array<int,2*D>> neighbours;
    std::vector<std::array<int,D>> positions;
    std::vector<Vector> layers;
    std::vector<double> cosine, sine;
    double uniform() {
        return (random() >> 11)*0x1.0p-53;
    }
    Vector haar() {
        Vector x;
        for (auto& v:x) v=gaussian(random);
        double length_inv=1/std::sqrt(product(x,x));
        for(auto& v:x) v*=length_inv;
        return x;
    }
    // Local density exp(H.n) on the three-sphere. For large |H| use
    // t=1-cos(theta), a Gamma(3/2, rate |H|) proposal, and the extra
    // factor sqrt(1-t/2) for 0<t<2. The direction reuses the 3 normals.
    Vector draw(Vector h) {
        double a=std::sqrt(product(h,h));
        Vector u;
        if(a<1.1) {
            do {
                u=haar();
            } while(uniform()>std::exp(product(h,u)-a));
        } else {
            double t;
            do {
                double r2=0.;
                for(int j=1;j<=3;++j) {
                    double v=gaussian(random);
                    u[j]=v;
                    r2+=v*v;
                }
                t=r2/(2*a);
            } while(t==0. || t>=2. || uniform()>std::sqrt(1-.5*t));
            double f=std::sqrt((2-t)/(2*a));
            for(int j=1;j<=3;++j) u[j]*=f;
            for(double& v:h) v/=a;
            double sign=h[0]>0 ? -1. : 1.;
            u[0]=sign*(1.-t);
            h[0]-=sign;
            double c=2.*product(h,u)/product(h,h);
            for(int j=0;j<4;++j) u[j]-=c*h[j];
        }
        return u;
    }

public:
    Lattice(int l,double b,double h,uint64_t seed,bool cold)
       :length(l),volume(1),beta(b),field(h),random(seed) {
        for(int i=0;i<D;++i) volume*=l;
        state.resize(volume);
        neighbours.resize(volume);
        positions.resize(volume);
        layers.resize(l*D);
        for(int k=0;k<l;++k) {
            cosine.push_back(std::cos(2*std::acos(-1.)*k/l));
            sine.push_back(std::sin(2*std::acos(-1.)*k/l));
        }
        // The two parity sublattices are stored in consecutive halves.
        for(int i=0;i<volume;++i) {
            int parity=0;
            for(int a=0, q=i;a<D;++a,q/=l) parity^=(q%l)&1;
            int k=i/2+parity*(volume/2);
            state[k]=cold? Vector{1.,0.,0.,0.}:haar();
            for(int a=0,stride=1;a<D;++a,stride*=l) {
                int x=(i/stride)%l, shift=(1-parity)*(volume/2);
                positions[k][a]=x;
                neighbours[k][2*a]=(i+stride*(x+1==l?1-l:1))/2+shift;
                neighbours[k][2*a+1]=(i+stride*(x? -1:l-1))/2+shift;
            }
        }
        for(int k=0;k<volume;++k)
            for(int a=0;a<2*D;++a)
                if(neighbours[neighbours[k][a]][a^1]!=k)
                    throw std::logic_error("periodic edge mismatch");
    }
    template<bool heat>
    void sweep() {
        for(int i=0;i<volume;++i) {
            Vector h{};
            for(int j:neighbours[i])
                for(int s=0;s<4;++s) h[s]+=state[j][s];
            for(double& v:h) v*=beta;
            h[0]+=field;
            if constexpr(heat) {
                state[i]=draw(h);
            } else {
                double z=product(h,h);
                if(z==0.) continue;
                double c=2*product(h,state[i])/z;
                for(int a=0;a<4;++a) state[i][a]=c*h[a]-state[i][a];
            }
        }
    }
    void interval(int max_relax) {
        sweep<true>();
        int count=1+int(uniform()*max_relax);
        for(int i=0;i<count;++i) sweep<false>();
    }
    std::array<double,10> readout() {
        double energy=0., error=0.;
        std::fill(layers.begin(),layers.end(),Vector{});
        for(int i=0;i<volume;++i) {
            const Vector& n=state[i];
            error=std::max(error,std::abs(product(n,n)-1.));
            for(int a=0;a<D;++a) {
                Vector& layer=layers[a*length+positions[i][a]];
                for(int j=0;j<4;++j) layer[j]+=n[j];
                energy+=product(n,state[neighbours[i][2*a]]);
            }
        }
        Vector total{};
        for(int k=0;k<length;++k)
            for(int j=0;j<4;++j) total[j]+=layers[k][j];
        double s2=product(total,total);
        if(!(error<1e-8 && s2>0.)) throw std::runtime_error("invalid norm");
        std::array<double,10> record{energy,std::sqrt(s2)};
        for(int n=1;n<=3;++n) {
            for(int a=0;a<D;++a) {
                Vector c{},s{};
                for(int k=0;k<length;++k) {
                    int angle=(n*k)%length;
                    for(int j=0;j<4;++j) {
                        c[j]+=layers[a*length+k][j]*cosine[angle];
                        s[j]+=layers[a*length+k][j]*sine[angle];
                    }
                }
                record[2*n]+=(product(c,c)+product(s,s))/D;
                double x=product(c,total),y=product(s,total);
                record[2*n+1]+=(x*x+y*y)/(s2*D);
            }
        }
        record[8]=total[0];
        record[9]=error;
        return record;
    }
};

template<int D>
void sample(int l,double b,double h,uint64_t seed,bool cold,int relax,
            int burn,int records,const char* path) {
    Lattice<D> box(l,b,h,seed,cold);
    std::ofstream out(path,std::ios::binary);
    if(!out) throw std::runtime_error("cannot open path");
    for(int i=-burn;i<records;++i) {
        box.interval(relax);
        if(i<0) continue;
        auto raw=box.readout();
        out.write(reinterpret_cast<const char*>(raw.data()),sizeof(raw));
        if((i+1)%256==0) out.flush();
        if(!out) throw std::runtime_error("write error");
    }
}

int main(int argc,char** argv) {
    if(argc!=11) {
        std::cerr<<"source D L beta h seed cold max_relax burn records output\n";
        return 2;
    }
    int d=std::stoi(argv[1]), l=std::stoi(argv[2]);
    double b=std::stod(argv[3]),h=std::stod(argv[4]);
    auto seed=std::stoull(argv[5]);
    int cold=std::stoi(argv[6]), relax=std::stoi(argv[7]), burn=std::stoi(argv[8]);
    int records=std::stoi(argv[9]);
    if(d<1 || d>4 || l<8 || l%2 || std::pow(l,d)>2.e7 ||
       !std::isfinite(b+h) || b<0 || h<0 || relax<1 || records<1 || burn<0)
        return 2;
    #define DISPATCH(D) case D:sample<D>(l,b,h,seed,cold,relax,burn,records,argv[10]);break
    switch(d) { DISPATCH(1); DISPATCH(2); DISPATCH(3); DISPATCH(4); }
}
