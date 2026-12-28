// Extension of the published C++17 sampler (PionGap dade073e).
// Standalone build. See plan.md and RUN.md. No dependency on baseline executables.
#include <algorithm>
#include <array>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <csignal>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <fcntl.h>
#include <sched.h>
#include <sys/file.h>
#include <sys/prctl.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <unistd.h>

extern "C" {
    struct fftw_plan_s;
    typedef fftw_plan_s* fftw_plan;
    typedef double fftw_complex[2];
    fftw_plan fftw_plan_dft_r2c(int, const int*, double*, fftw_complex*, unsigned);
    void fftw_execute(const fftw_plan);
    void fftw_destroy_plan(fftw_plan);
}
namespace fs=std::filesystem;
using namespace std;
using Clock=chrono::steady_clock;
double elapsed(Clock::time_point start){return chrono::duration<double>(Clock::now()-start).count();}
void require(bool ok,const string&what){if(!ok)throw runtime_error(what);}
constexpr double PI=3.1415926535897932384626433832795;
constexpr time_t hardStop=1798469100; // 28 Dec 2026 14:45 UTC
volatile sig_atomic_t stopped=0;
void interrupt(int sig){stopped=sig;}
struct Geo {
    int z,xi;
    double beta,h;
    int burn,records;
    int size()const{return z*xi;}
    string tag()const{return "z"+to_string(z)+"x"+to_string(xi);}
    uint64_t seed(int j,int pilot)const{return 281200000u+10000*z+100*xi+j+(pilot?(79+pilot)*1000000u:0u);}
    double sites()const{return pow(size(),4);}
};
constexpr Geo geometries[]={
    {4,10,.60747,.000395,2048,4096},
    {4,12,.60761,.0002285,2560,4096},
    {6,6,.606666735,.00182474858,2048,4096}
};
using Spin=array<double,4>;
inline double dot(const Spin&a,const Spin&b){
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]+a[3]*b[3];
}
inline void scale(Spin&x,double c){for(double& t:x)t*=c;}
constexpr int classes=17; // eight physical, eight lattice and one moving interval
constexpr int nbins=classes*2;
string binName(int i){
    int b=i%classes;
    return string(i>=classes?"off_":"ax_")+(b<8?"p"+to_string(b):b<16?"l"+to_string(b-8):"moving");
}
struct Metadata{int count=0;double weight=0;};
struct Mode{
    double lapOver8=0;
    int8_t multiplicity=0,physical=-1,lattice=-1,moving=-1,axis=-1,orbit=-1;
};
struct LowRow{
    double E=0,s=0,local=0,near=0,sigma=0,error=0;
    double U[3]{},P[3]{};
    Spin direction{};
};
struct HighRow{
    array<double,nbins> U{},P{};
    double orbitU[3]{},orbitP[3]{};
    double totU=0,totP=0,gradU=0,gradP=0,control=0;
};
double roundEdge(double x, double y){return abs(x-y)<=1e-12?y:x;}

class Experiment {
    const Geo g;
    const int L,V,F;
    mt19937_64 random;
    normal_distribution<double> normal;
    vector<Spin> spins;
    vector<array<int,8>> neighbor;
    vector<int> layout;
    vector<array<uint8_t,4>> coords;
    vector<Spin> layers;
    vector<double> projection, sine, cosine;
    vector<double> input;
    array<vector<double>,4> out;
    array<fftw_plan,4> plans{};
    vector<Mode> modes;
    array<Metadata,nbins> meta{};
    array<int,3> orbitCount{};

    double uniform(){return (random()>>11)*0x1p-53;}
    Spin haar(){
        Spin u;
        do{for(auto&t:u)t=normal(random);}while(dot(u,u)==0.);
        scale(u,1./sqrt(dot(u,u)));
        return u;
    }
    Spin draw(Spin field){
        // exp(a cos(theta)) on S^3. A Gaussian three-vector supplies a uniform
        // direction in S^2 and an independent chi-square for 1-cos(theta).
        double a=sqrt(dot(field,field));
        Spin u;
        if(a<1.1){
            do{u=haar();}while(uniform()>exp(dot(field,u)-a));
            return u;
        }
        double t;
        do{
            double sum=0;
            for(int i=1;i<4;i++){u[i]=normal(random);sum+=u[i]*u[i];}
            t=sum/(2*a);
        }while(!(t>0 && t<2) || uniform()>sqrt(1-.5*t));
        u[0]=0;
        scale(u,sqrt((2-t)/(2*a)));
        scale(field,1/a);
        double sign=field[0]>=0?-1:1;
        u[0]=sign*(1-t);
        field[0]-=sign;
        double q=2*dot(field,u)/dot(field,field);
        for(int i=0;i<4;++i)u[i]-=q*field[i];
        return u;
    }
    void initializeGeometry(){
        for(int j=0;j<L;++j){
            sine[j]=sin(2*PI*j/L);
            cosine[j]=cos(2*PI*j/L);
        }
        for(int i=0;i<V;++i){
            int parity=0;
            for(int q=i;q;q/=L)parity^=q&1;
            const int pos=i/2+parity*(V/2);
            layout[i]=pos;
            for(int j=0,st=1;j<4;++j,st*=L){
                int c=coords[pos][j]=(i/st)%L;
                int off=(1-parity)*(V/2);
                neighbor[pos][2*j]=off+(i+st*(c==L-1?1-L:1))/2;
                neighbor[pos][2*j+1]=off+(i+st*(c==0?L-1:-1))/2;
            }
        }
        for(int i=0;i<V;++i)for(int j=0;j<8;++j)
            require(neighbor[neighbor[i][j]][j^1]==i,"neighbor wrap");
        // FFTW last index corresponds to coordinate 0 (the fastest stride).
        int dims[4]={L,L,L,L};
        for(int d=0;d<4;++d){
            out[d].resize(2*F);
            plans[d]=fftw_plan_dft_r2c(4,dims,input.data(),reinterpret_cast<fftw_complex*>(out[d].data()),64u);
            require(plans[d]!=nullptr,"cannot create FFTW plan");
        }
        vector<double> lap(L);
        for(int j=0;j<L;++j){double a=2*sin(PI*min(j,L-j)/L);lap[j]=a*a;}
        for(int i=1;i<F;++i){
            int fast=i%(L/2+1),q=i/(L/2+1),active=0,ax=0;
            double m2=0.,m4=0.;
            array<int,4> folded{};
            for(int j=0;j<4;++j){
                int k=j==0?fast:q%L;
                if(j)q/=L;
                if(k){++active;ax=min(k,L-k);}
                folded[j]=min(k,L-k);
                m2+=lap[k];m4+=lap[k]*lap[k];
            }
            Mode &m=modes[i];
            m.lapOver8=m2/8;
            m.multiplicity=(fast==0||fast==L/2)?1:2;
            sort(folded.begin(),folded.end());
            if(folded[0]+folded[3]==L/2 && folded[1]+folded[2]==L/2){
                if(abs(m2-8)>1.e-12)throw runtime_error("complementary labels");
                double anisotropy=roundEdge(m4/64.,.375);
                m.orbit=anisotropy<.375?0:anisotropy>.375?2:1;
                orbitCount[m.orbit]+=m.multiplicity;
            }
            m.axis=active==1&&ax<=3?ax-1:-1;
            int base=active==1?0:classes;
            double raw=sqrt(m2),y=raw*g.xi;
            int pb=0,lb=0;
            for(int edge=1;edge<=64;edge*=2)if(roundEdge(y,edge)>=edge)++pb;
            for(int j=1;j<8;++j)if(roundEdge(raw,.5*j)>=.5*j)++lb;
            m.physical=base+pb;
            m.lattice=base+8+lb;
            if(roundEdge(y,sqrt(g.xi))>=sqrt(g.xi) && roundEdge(y,2*sqrt(g.xi))<2*sqrt(g.xi))
                m.moving=base+16;
            for(int id:{m.physical,m.lattice,m.moving})if(id>=0){
                meta[id].count+=m.multiplicity;
                meta[id].weight+=m.multiplicity/((1+y*y)*(1+y*y));
            }
        }
        int a=0,b=0;
        for(int i=0;i<nbins;++i){
            if(i%classes<8)a+=meta[i].count;
            else if(i%classes<16)b+=meta[i].count;
        }
        require(a==V-1&&b==V-1,"bin multiplicities");
        require(orbitCount[0]>0 && orbitCount[1]>0 && orbitCount[2]>0,"empty orbit");
        // Independent orbit enumeration by ordered positive magnitudes, without FFT packing.
        array<int,3> reference{};
        for(int i=0;i<=L/4;++i)for(int j=i;j<=L/4;++j){
            array<int,4> q{i,j,L/2-j,L/2-i};
            int multiplicity=24,runLength=0;
            double c=0;
            for(int k=0;k<4;++k){
                if(k==0||q[k]!=q[k-1])runLength=0;
                multiplicity/=++runLength;
                if(q[k]>0&&q[k]<L/2)multiplicity*=2;
                c+=pow(cos(2*PI*q[k]/L),2);
            }
            // A4 = 1/4 + sum_i cos^2(k_i)/16 on this shell.
            double a=roundEdge(.25+c/16.,.375);
            reference[a<.375?0:a>.375?2:1]+=multiplicity;
        }
        require(orbitCount==reference,"complementary orbit multiplicity");
    }
public:
    Experiment(Geo config,uint64_t seed):g(config),L(g.size()),V(L*L*L*L),F((L/2+1)*L*L*L),
        random(seed),spins(V),neighbor(V),layout(V),coords(V),layers(4*L),projection(V),
        sine(L),cosine(L),input(V),modes(F){initializeGeometry();}
    ~Experiment(){for(auto plan:plans)if(plan)fftw_destroy_plan(plan);}
    Experiment(const Experiment&)=delete;
    Experiment&operator=(const Experiment&)=delete;
    void start(bool cold){for(auto &u:spins)u=cold?Spin{1.,0.,0.,0.}:haar();}
    void metadata(ostream& o)const {
        o<<"band\tcount\tweight\n";
        for(int i=0;i<nbins;++i)o<<binName(i)<<'\t'<<meta[i].count<<'\t'<<meta[i].weight<<'\n';
    }
    void orbitMetadata(ostream&o)const{
        o<<"group\tcount\nlow\t"<<orbitCount[0]<<"\ntie\t"<<orbitCount[1]<<"\nhigh\t"<<orbitCount[2]<<'\n';
    }
    template<bool heat> void sweep(){
        for(int j=0;j<V;++j){
            Spin a{};
            for(int k:neighbor[j])for(int i=0;i<4;++i)a[i]+=spins[k][i];
            scale(a,g.beta);a[0]+=g.h;
            if constexpr(heat) spins[j]=draw(a);
            else{
                double d=dot(a,a);
                if(d>0){
                    double s=2*dot(spins[j],a)/d;
                    for(int i=0;i<4;++i)spins[j][i]=s*a[i]-spins[j][i];
                }
            }
        }
    }
    int interval(){
        sweep<true>();
        const int steps=uniform_int_distribution<int>(1,max(3,g.xi))(random);
        for(int i=0;i<steps;++i)sweep<false>();
        return steps;
    }
    LowRow measure(){
        LowRow row;
        fill(layers.begin(),layers.end(),Spin{});
        for(int i=0;i<V;++i){
            const auto &n=spins[i];
            row.error=max(row.error,abs(dot(n,n)-1));
            for(int j=0;j<4;++j){
                Spin&layer=layers[L*j+coords[i][j]];
                for(int d=0;d<4;++d)layer[d]+=n[d];
                row.E+=dot(n,spins[neighbor[i][2*j]]);
            }
        }
        for(int x=0;x<L;++x)for(int d=0;d<4;++d)row.direction[d]+=layers[x][d];
        row.s=sqrt(dot(row.direction,row.direction));
        row.sigma=row.direction[0];
        require(row.s>0&&isfinite(row.E)&&row.error<1e-8,"invalid lattice state");
        scale(row.direction,1/row.s);
        for(int i=0;i<V;++i){
            double v=projection[i]=dot(spins[i],row.direction);
            row.local+=v*v;
        }
        for(int i=0;i<V;++i)for(int j=0;j<4;++j)
            row.near+=projection[i]*projection[neighbor[i][2*j]];
        row.local/=V;
        row.near/=4.0*V;
        for(int k=1;k<=3;++k)for(int j=0;j<4;++j){
            Spin a{},b{};
            for(int x=0;x<L;++x)for(int d=0;d<4;++d){
                a[d]+=cosine[(x*k)%L]*layers[j*L+x][d];
                b[d]+=sine[(x*k)%L]*layers[j*L+x][d];
            }
            double r=dot(a,row.direction),i=dot(b,row.direction);
            row.U[k-1]+=(dot(a,a)+dot(b,b))*.25;
            row.P[k-1]+=(r*r+i*i)*.25;
        }
        return row;
    }
    HighRow fft(const LowRow&r){
        HighRow h;
        for(int d=0;d<4;++d){
            for(int i=0;i<V;++i)input[i]=spins[layout[i]][d];
            fftw_execute(plans[d]);
        }
        double au[3]{},ap[3]{};
        auto compare=[&](double observed,double expected){
            double err=abs(observed-expected)/max(1.,abs(expected));
            if(!(err<1.e-8))throw runtime_error("FFT normalization failed: "+to_string(observed)+" vs "+to_string(expected));
            h.control=max(h.control,err);
        };
        for(int i=0;i<F;++i){
            Spin a{},b{};
            for(int d=0;d<4;++d){a[d]=out[d][2*i];b[d]=out[d][2*i+1];}
            double x=dot(a,r.direction),y=dot(b,r.direction);
            const Mode &m=modes[i];
            const int copies=i?m.multiplicity:1;
            const double U=copies*(dot(a,a)+dot(b,b)),P=copies*(x*x+y*y);
            h.totU+=U;h.totP+=P;
            if(!i){compare(U,r.s*r.s);compare(P,r.s*r.s);continue;}
            h.gradU+=U*m.lapOver8;h.gradP+=P*m.lapOver8;
            for(int id:{m.physical,m.lattice,m.moving})if(id>=0){h.U[id]+=U;h.P[id]+=P;}
            if(m.axis>=0){au[m.axis]+=U;ap[m.axis]+=P;}
            if(m.orbit>=0){h.orbitU[m.orbit]+=U;h.orbitP[m.orbit]+=P;}
        }
        double vv=double(V)*V;
        compare(h.totU,vv);compare(h.totP,r.local*vv);
        compare(h.gradU,(1-r.E/(4.*V))*vv);compare(h.gradP,(r.local-r.near)*vv);
        for(int k=0;k<3;++k){compare(au[k]/8,r.U[k]);compare(ap[k]/8,r.P[k]);}
        for(int offset:{0,8}){
            double u=r.s*r.s,p=u;
            for(int i=0;i<8;i++)for(int j:{0,classes}){
                u+=h.U[offset+i+j];p+=h.P[offset+i+j];
            }
            compare(u,vv);compare(p,r.local*vv);
        }
        return h;
    }
    void save(ostream& f)const{
        f<<random<<'\n'<<normal<<'\n';
        f.write(reinterpret_cast<const char*>(spins.data()),V*sizeof(Spin));
    }
    void restore(istream& f){
        f>>random>>normal;
        require(f.get()=='\n',"checkpoint missing RNG");
        f.read(reinterpret_cast<char*>(spins.data()),V*sizeof(Spin));
        require(f.good()&&f.peek()==EOF,"checkpoint length");
        for(auto &u:spins)if(!(abs(dot(u,u)-1)<1e-8))throw runtime_error("checkpoint spin norm");
    }
};

string stage(int pilot){return pilot?"pilot"+to_string(pilot):"production";}
string descriptor(Geo g,int j,int pilot){
    ostringstream s;
    s<<setprecision(17)<<"bands-v1 "<<g.tag()<<' '<<g.beta<<' '<<g.h<<' '
      <<g.burn<<' '<<g.records<<' '<<g.seed(j,pilot)<<' '<<j<<' '<<stage(pilot);
    return s.str();
}
void syncFile(const fs::path&p){
    int fd=open(p.c_str(),O_RDONLY);
    require(fd>=0,"cannot open "+p.string());
    int ok=fsync(fd);close(fd);
    require(ok==0,"cannot sync "+p.string());
}
void header(ostream&low,ostream&high){
    low<<"i\tenergy\tradius\tU1\tP1\tU2\tP2\tU3\tP3\tproj0\tproj1\tS0\tmaxerr\tsteps\n";
    high<<"i";
    for(int j=0;j<nbins;++j)high<<"\tU_"<<binName(j)<<"\tP_"<<binName(j);
    high<<"\tall_U\tall_P\tgrad_U\tgrad_P\tcontrol\n";
}
void storeLow(ostream&o,int i,int steps,const LowRow&r){
    o<<i<<'\t'<<r.E<<'\t'<<r.s;
    for(int j=0;j<3;++j)o<<'\t'<<r.U[j]<<'\t'<<r.P[j];
    o<<'\t'<<r.local<<'\t'<<r.near<<'\t'<<r.sigma<<'\t'<<r.error<<'\t'<<steps<<'\n';
}
void storeHigh(ostream&o,int i,const HighRow&r){
    o<<i;
    for(int j=0;j<nbins;++j)o<<'\t'<<r.U[j]<<'\t'<<r.P[j];
    o<<'\t'<<r.totU<<'\t'<<r.totP<<'\t'<<r.gradU<<'\t'<<r.gradP<<'\t'<<r.control<<'\n';
}
void reopen(const fs::path&p,uintmax_t size){
    require(fs::is_regular_file(p)&&fs::file_size(p)>=size,"truncated records "+p.string());
    if(fs::file_size(p)>size)fs::resize_file(p,size); // last unfinished batch only
}

#include "pilot.hpp"

void atomicText(const fs::path&file,const string&data){
    fs::path tmp=file.string()+".tmp";
    ofstream out(tmp,ios::trunc);
    out.exceptions(ios::badbit|ios::failbit);
    out<<data;out.close();syncFile(tmp);
    fs::rename(tmp,file);syncFile(file.parent_path());
}
struct Times{
    double burn=0,save=0;
    void add(bool production,double dt){(production?save:burn)+=dt;}
};
void recordComplete(const fs::path&dir,const string&tag,int total,int saves,Times sec){
    ostringstream result;
    result<<setprecision(17)<<tag<<'\n'<<total<<' '<<saves<<' '<<sec.burn<<' '<<sec.save<<'\n';
    atomicText(dir/"complete.txt",result.str());
}
int run(Geo g,int j,const fs::path&root,time_t deadline,int pilot){
    const fs::path dir=root/stage(pilot)/g.tag()/("c"+to_string(j));
    fs::create_directories(dir);
    const auto ck=dir/"restart.bin", data=dir/"rows.tsv", bands=dir/"bands.tsv",orbit=dir/"orbit.tsv";
    const auto tag=descriptor(g,j,pilot);
    int completed=0;
    const int burn=g.burn,end=g.burn+g.records;
    Times seconds;
    bool resuming=fs::exists(ck);
    Experiment sim(g,g.seed(j,pilot));
    if(resuming){
        ifstream f(ck,ios::binary);
        string info;getline(f,info);
        require(info==tag,"mismatched checkpoint parameters");
        uintmax_t l=0,h=0,o=0;
        f>>completed>>l>>h>>o>>seconds.burn>>seconds.save;
        require(f.good()&&completed>=0&&completed<=end&&l>0&&h>0&&o>0,"bad checkpoint header");
        sim.restore(f);
        reopen(data,l);reopen(bands,h);reopen(orbit,o);
    }else{
        // A crash before the initial checkpoint can only have left headers.
        ostringstream low,high;
        header(low,high);
        auto onlyHeader=[&](const fs::path&p,const string&text){
            if(!fs::exists(p))return;
            ifstream f(p,ios::binary);string content((istreambuf_iterator<char>(f)),{});
            require(text.compare(0,content.size(),content)==0,"data present without checkpoint");
        };
        onlyHeader(data,low.str());onlyHeader(bands,high.str());
        onlyHeader(orbit,"i\tU_low\tP_low\tU_tie\tP_tie\tU_high\tP_high\n");
        sim.start(j%2);
    }
    auto mode=resuming?ios::app:ios::trunc;
    ofstream low(data,mode),high(bands,mode),extra(orbit,mode);
    for(auto*o:{&low,&high,&extra}){
        o->exceptions(ios::badbit|ios::failbit);*o<<setprecision(17);
    }
    if(!resuming){
        ostringstream bins,counts;
        bins<<setprecision(17);sim.metadata(bins);sim.orbitMetadata(counts);
        atomicText(dir/"parameters.txt",tag+"\n");
        atomicText(dir/"bins.tsv",bins.str());atomicText(dir/"orbit-counts.tsv",counts.str());
        header(low,high);
        extra<<"i\tU_low\tP_low\tU_tie\tP_tie\tU_high\tP_high\n";
    }
    auto save=[&](){
        low.flush();high.flush();extra.flush();
        syncFile(data);syncFile(bands);syncFile(orbit);
        auto tmp=dir/"restart.partial";
        ofstream f(tmp,ios::binary|ios::trunc);
        f.exceptions(ios::badbit|ios::failbit);
        f<<setprecision(17)<<tag<<'\n'<<completed<<' '<<fs::file_size(data)<<' '<<fs::file_size(bands)<<' '
         <<fs::file_size(orbit)<<' '<<seconds.burn<<' '<<seconds.save<<'\n';
        sim.save(f);f.close();syncFile(tmp);fs::rename(tmp,ck);syncFile(dir);
    };
    if(!resuming)save();
    int first=completed,relax=0,fftCount=0;
    double fftSeconds=0,err=0,norm=0;
    auto progress=[&](){
        ostringstream status;
        status<<setprecision(10)<<time(nullptr)<<' '<<tag<<" done="<<completed<<'/'<<end
              <<" saved="<<max(0,completed-burn)<<" sessionIntervals="<<completed-first
              <<" burnSec="<<seconds.burn<<" saveSec="<<seconds.save
              <<" nOR="<<relax<<" fftRows="<<fftCount<<" fftSec="<<fftSeconds
              <<" normErr="<<norm<<" fftErr="<<err<<'\n';
        ofstream file(dir/"progress.log",ios::app);
        file<<status.str();file.close();require(file.good(),"progress write failure");
        cerr<<status.str();
    };
    while(completed<end && !stopped && time(nullptr)<deadline-60){
        auto tick=Clock::now();
        int steps=sim.interval();relax+=steps;
        ++completed;
        int idx=completed-burn;
        if(idx>0){
            LowRow r=sim.measure();
            storeLow(low,idx,steps,r);
            norm=max(norm,r.error);
            if(idx%4==0){
                auto t=Clock::now();
                HighRow h=sim.fft(r);fftSeconds+=elapsed(t);
                ++fftCount;err=max(err,h.control);
                storeHigh(high,idx,h);
                extra<<idx;
                for(int k=0;k<3;++k)extra<<'\t'<<h.orbitU[k]<<'\t'<<h.orbitP[k];
                extra<<'\n';
            }
        }
        seconds.add(idx>0,elapsed(tick));
        if(completed%128==0 || completed==end){
            tick=Clock::now();save();progress();seconds.add(idx>0,elapsed(tick));
        }
    }
    if(completed<end){
        save();progress();
        cerr<<tag<<" paused, completed="<<completed<<'\n';
        return 2;
    }
    if(first==end)progress();
    recordComplete(dir,tag,end,g.records,seconds);
    return 0;
}
vector<int> physicalCores(){
    cpu_set_t allowed;CPU_ZERO(&allowed);
    vector<int> cpus;
    set<pair<int,int>> seen;
    require(sched_getaffinity(0,sizeof(allowed),&allowed)==0,"read CPU affinity");
    for(int c=0;c<CPU_SETSIZE;++c)if(CPU_ISSET(c,&allowed)){
        string p="/sys/devices/system/cpu/cpu"+to_string(c)+"/topology/";
        int pkg=0,core=c;
        ifstream(p+"physical_package_id")>>pkg;
        ifstream(p+"core_id")>>core;
        if(seen.emplace(pkg,core).second)cpus.push_back(c);
    }
    return cpus;
}
int supervise(const fs::path&root,Geo g,int pilot,time_t deadline,const vector<int>&cpus){
    const int chains=4;
    pid_t parent=getpid();
    set<pid_t> children;
    bool failure=false,terminating=false;
    time_t killAt=deadline-5;
    for(int j=0;j<chains && !stopped;++j){
        pid_t id=fork();
        if(id==0){
            if(prctl(PR_SET_PDEATHSIG,SIGTERM)!=0||getppid()!=parent)_exit(3);
            int ret=1;
            try{
                cpu_set_t set;CPU_ZERO(&set);CPU_SET(cpus[j],&set);
                require(sched_setaffinity(0,sizeof(set),&set)==0,"pin worker");
                ret=run(g,j,root,deadline,pilot);
            }catch(const exception&e){
                cerr<<g.tag()<<" chain "<<j<<" failed: "<<e.what()<<'\n';
            }
            _exit(ret);
        }
        if(id<0){failure=true;break;}
        children.insert(id);
    }
    while(!children.empty()){
        time_t now=time(nullptr);
        if(access((root/"STOP").c_str(),F_OK)==0)stopped=SIGTERM;
        if(!terminating && (failure||stopped||now>=deadline-60)){
            for(auto id:children)kill(id,SIGTERM);
            terminating=true;killAt=min(killAt,now+30);
        }
        if(now>=killAt)for(auto id:children)kill(id,SIGKILL);
        int status=0;
        pid_t p=waitpid(-1,&status,WNOHANG);
        if(p>0){
            children.erase(p);
            if(!WIFEXITED(status)||WEXITSTATUS(status)!=0){
                if(!WIFEXITED(status)||WEXITSTATUS(status)!=2)failure=true;
                else stopped=SIGTERM;
            }
        }else if(p==0)usleep(150000);
        else if(errno!=EINTR){failure=true;if(errno==ECHILD)break;}
    }
    return failure?1:stopped?2:0;
}

// Baseline and extension are physically separate. Open the already existing
// baseline lock read-only and require the four completed baseline batches.
string field(const string&line,const string&key){
    auto start=line.find(" "+key+"=");
    if(start==string::npos)return "";
    start+=key.size()+2;
    return line.substr(start,line.find(' ',start)-start);
}
Times baselineRates(const fs::path&base){
    int fd=open((base/"run.lock").c_str(),O_RDONLY);
    require(fd>=0&&flock(fd,LOCK_SH|LOCK_NB)==0,"baseline not finished or still running");
    ifstream log(base/"production.log");
    set<string> expected{"z4x4","z4x8","z6x4","z4x6"};
    string line;
    while(getline(log,line)){
        if(line.rfind("geometry=",0)==0&&field(line,"exit")=="0")
            expected.erase(line.substr(9,line.find(' ')-9));
    }
    require(expected.empty(),"missing successful baseline geometry in production.log");
    Times result{};
    for(int j=0;j<4;++j){
        ifstream file(base/"production"/"z4x6"/("c"+to_string(j))/"progress.log");
        double lastTime=0;
        int completed=0,sessionStart=-1;
        Times total{};
        while(getline(file,line)){
            if(field(line,"done").empty())continue;
            int n=stoi(field(line,"done")),start=n-stoi(field(line,"sessionIntervals"));
            double t=stod(field(line,"elapsed"));
            // A graceful baseline pause between 128-interval messages advances
            // the checkpoint but logs its count only in the supervisor stream.
            require(n>=completed && start>=0 && start<=completed+128 && start<n,
                    "inconsistent baseline progress");
            if(start!=sessionStart){lastTime=0;sessionStart=start;}
            if(n>completed){
                // If a paused segment was saved without a progress line, charge
                // the observed portion at the first resumed interval rate.
                int observed=n-max(start,completed);
                require(observed>0&&t>lastTime,"baseline elapsed time");
                double dt=(t-lastTime)/observed;
                int nb=max(0,min(n,1536)-completed);
                total.burn+=dt*nb;total.save+=dt*(n-completed-nb);
            }
            completed=n;lastTime=t;
        }
        require(completed==1536+8192,"baseline z4x6 not complete");
        result.burn=max(result.burn,total.burn/(1536.*pow(24,4)));
        result.save=max(result.save,total.save/(8192.*pow(24,4)));
    }
    return result;
}
Times forecast(Times measured){
    return {max(.32e-6,1.25*measured.burn),max(.32e-6,1.25*measured.save)};
}
double projected(const Geo&g,Times rate,int pilotCount,int production){
    return g.sites()*(rate.burn*(g.burn+512*pilotCount)+rate.save*(production+512*pilotCount));
}
struct ClockGate{
    int samples=0,next=0;
    double available=0,withMargin=0;
};
ClockGate chooseLength(const Geo&g,Times thisRate,int pilots,bool protectNext,Times nextRate,time_t deadline){
    ClockGate choice;
    choice.available=difftime(deadline-60,time(nullptr));
    // Reserve room for all planned xi12 rows whenever possible, before
    // allocating more than the minimum to xi10. Preserve the same burn.
    for(int later:{4096,3072,2048}){
        double reserve=protectNext?projected(geometries[1],nextRate,1,later):0.;
        for(int target:{4096,3072,2048}){
            double duration=1.25*(projected(g,thisRate,pilots,target)+reserve);
            if(duration<=choice.available){
                choice.samples=target;
                choice.next=protectNext?later:0;
                choice.withMargin=duration;
                return choice;
            }
        }
        if(!protectNext)break;
    }
    choice.withMargin=1.25*(projected(g,thisRate,pilots,2048)+(protectNext?projected(geometries[1],nextRate,1,2048):0.));
    return choice;
}
string gateText(const Geo&g,Times rate,Times nextRate,int pilots,const ClockGate&c){
    ostringstream s;
    s<<setprecision(17)<<"# gate_utc="<<time(nullptr)<<" tag="<<g.tag()<<" forecast_pilots="<<pilots
     <<" burn_us="<<1e6*rate.burn<<" save_us="<<1e6*rate.save
     <<" future_burn_us="<<1e6*nextRate.burn<<" future_save_us="<<1e6*nextRate.save
     <<" available_s="<<c.available<<" projected_with_25pct_s="<<c.withMargin
     <<" feasible_saves="<<c.samples<<" reserved_z4x12="<<c.next<<'\n';
    return s.str();
}
bool finished(const fs::path&dir){
    for(int j=0;j<4;j++)if(!fs::exists(dir/("c"+to_string(j))/"complete.txt"))return false;
    return true;
}
Times measured(const fs::path&dir,const Geo&g,int phase){
    Times rate;
    for(int j=0;j<4;j++){
        string tag;
        int total=0,saves=0;
        Times t;
        ifstream f(dir/("c"+to_string(j))/"complete.txt");
        getline(f,tag);f>>total>>saves>>t.burn>>t.save;
        require(f && tag==descriptor(g,j,phase)&&total==g.burn+g.records&&saves==g.records
               &&t.burn>0&&t.save>0,"invalid stage completion");
        rate.burn=max(rate.burn,t.burn/g.burn/g.sites());
        rate.save=max(rate.save,t.save/g.records/g.sites());
    }
    return rate;
}
void enforceSpace(const fs::path&root,const Geo&g){
    // Reserve temporary checkpoints as well as a fresh four-chain checkpoint.
    uintmax_t bytes=uintmax_t(8*g.sites()*sizeof(Spin))+256ull*1024*1024;
    require(fs::space(root).available>bytes,"insufficient free checkpoint space");
}
bool pauseRequested(const fs::path&root,time_t deadline){
    return stopped || fs::exists(root/"STOP") || time(nullptr)>=deadline-60;
}
int batch(const fs::path&root,const Geo&g,int phase,const vector<int>&cpus,time_t deadline){
    if(finished(root/stage(phase)/g.tag()))return 0;
    if(pauseRequested(root,deadline))return 2;
    enforceSpace(root,g);
    cerr<<"begin="<<stage(phase)<<" tag="<<g.tag()<<" beta="<<setprecision(17)<<g.beta
        <<" h="<<g.h<<" burn="<<g.burn<<" saves="<<g.records<<" start="<<time(nullptr)<<'\n';
    auto now=Clock::now();
    int rc=supervise(root,g,phase,deadline,cpus);
    if(phase)cerr<<"pilot="<<phase<<" tag="<<g.tag();
    else cerr<<"geometry="<<g.tag();
    cerr<<" wall="<<elapsed(now)<<" exit="<<rc<<'\n';
    return rc;
}
string readFile(const fs::path&path){
    ifstream f(path);require(bool(f),"cannot read "+path.string());
    return string(istreambuf_iterator<char>(f),{});
}
void decide(const fs::path&file,const Geo&g,int phase,const string&reason,const string&gate){
    ostringstream s;
    s<<setprecision(17)<<g.tag()<<' '<<reason<<' '<<phase<<' '<<g.beta<<' '<<g.h<<' '
     <<g.burn<<' '<<g.records<<' '<<time(nullptr)<<'\n'<<gate;
    require(!fs::exists(file),"refusing to alter a frozen decision");
    atomicText(file,s.str());
    cerr<<"selection "<<s.str()<<flush;
}
int campaign(const fs::path&root,Times last,const vector<int>&cpus,time_t deadline){
    fs::create_directories(root/"selection");
    for(int index=0;index<3;++index){
        const Geo original=geometries[index];
        const auto decision=root/"selection"/(original.tag()+".txt");
        if(pauseRequested(root,deadline))return 2;
        if(!fs::exists(decision)){
            Geo pilot=original;
            pilot.records=pilot.burn=512;
            for(int phase=1;phase<=2;++phase){
                auto dir=root/stage(phase)/original.tag();
                auto gate=dir/"gate.txt";
                if(pauseRequested(root,deadline))return 2;
                if(!fs::exists(gate)){
                    Times cost=phase==1?forecast(last):last;
                    // The volume check is smaller, but use at least its registered estimate.
                    if(index==2 && phase==1)cost={max(.32e-6,last.burn),max(.32e-6,last.save)};
                    auto allowance=chooseLength(original,cost,1,index==0,forecast(last),deadline);
                    auto text=gateText(original,cost,forecast(last),1,allowance);
                    cerr<<text;
                    if(!allowance.samples){
                        if(!index&&phase==1){
                            cerr<<"Insufficient time to reserve both higher-priority rows before first pilot.\n";
                            return 2;
                        }
                        decide(decision,original,phase,"no_pilot_time",text);
                        break;
                    }
                    fs::create_directories(dir);
                    atomicText(gate,text);
                }
                int rc=batch(root,pilot,phase,cpus,deadline);
                if(rc)return rc;
                last=measured(dir,pilot,phase);
                auto rec=pilotfit::assess(dir,pilot,phase);
                const auto report=dir/"match.tsv";
                if(fs::exists(report))require(readFile(report)==rec.details,"pilot fit changed on resume");
                else atomicText(report,rec.details);
                cerr<<rec.details<<flush;
                if(pauseRequested(root,deadline))return 2;
                if(rec.action=="retry"){pilot=rec.next;continue;}
                if(rec.action!="accept"){
                    decide(decision,original,phase,"no_stable_match","");
                    break;
                }
                auto choice=chooseLength(original,last,0,index==0,forecast(last),deadline);
                auto text=gateText(original,last,forecast(last),0,choice);
                if(index==0 && !choice.samples){
                    // Both minima would not fit. Protect xi=12 if still feasible.
                    auto later=chooseLength(geometries[1],forecast(last),1,false,forecast(last),deadline);
                    text+=gateText(geometries[1],forecast(last),forecast(last),1,later);
                    if(!later.samples){
                        // No increase at xi=10 can cost a viable xi=12 in this case.
                        choice=chooseLength(original,last,0,false,forecast(last),deadline);
                        text+=gateText(original,last,forecast(last),0,choice);
                    }
                }
                if(!choice.samples){
                    decide(decision,original,phase,"no_production_time",text);
                    break;
                }
                Geo selected=original;
                selected.records=choice.samples;selected.beta=rec.next.beta;selected.h=rec.next.h;
                decide(decision,selected,phase,"accepted",text);
                break;
            }
        }
        // Always launch from the exact published-to-disk 17-digit pair. Never revise
        // the production number after the selection or pool it with pilot data.
        Geo g=original;
        string name,reason;
        int phase;
        time_t when;
        ifstream d(decision);
        d>>name>>reason>>phase>>g.beta>>g.h>>g.burn>>g.records>>when;
        require(d && name==original.tag() && phase>=1 && phase<=2 && g.burn==original.burn
             && (g.records==2048||g.records==3072||g.records==4096)
             && g.beta>0 && g.h>0 && when>0,"invalid frozen decision");
        if(reason!="accepted"){
            require(reason=="no_pilot_time"||reason=="no_production_time"||reason=="no_stable_match","invalid decision");
            // Restore the last completed pilot's rates after a restart.
            for(int p=1;p<=phase;++p){
                auto path=root/stage(p)/name;
                if(!finished(path))continue;
                Geo previous=original;
                previous.burn=previous.records=512;
                string magic,tag;ifstream prior(path/"c0/parameters.txt");
                prior>>magic>>tag>>previous.beta>>previous.h;
                require(prior&&tag==name&&magic=="bands-v1","cannot verify pilot metadata");
                last=measured(path,previous,p);
            }
            cerr<<"unresolved "<<name<<' '<<reason<<'\n';
            continue;
        }
        require(fs::is_regular_file(root/stage(phase)/name/"match.tsv"),"missing match summary");
        int rc=batch(root,g,0,cpus,deadline);
        if(rc)return rc;
        last=measured(root/"production"/name,g,0);
        cerr<<"completed "<<name<<" burn_us="<<1e6*last.burn<<" save_us="<<1e6*last.save<<'\n';
    }
    return 0;
}
int main(int argc,char**argv){
    try{
        require(argc==4,"usage: extension launch|schedule ROOT BASELINE_ROOT");
        bool schedule=string(argv[1])=="schedule";
        require(schedule||string(argv[1])=="launch","use launch or schedule");
        const auto root=fs::weakly_canonical(argv[2]),base=fs::weakly_canonical(argv[3]);
        require(root.parent_path()=="/tmp"&&root.filename()=="closures-cont-band-extension-run"
               &&base.filename()=="closures-cont-band-run"&&base.parent_path()=="/tmp","unexpected working paths");
        for(int s:{SIGTERM,SIGHUP,SIGINT,SIGPIPE})signal(s,interrupt);
        require(setpriority(PRIO_PROCESS,0,max(12,getpriority(PRIO_PROCESS,0)))==0,"cannot lower priority");
        auto cpus=physicalCores();
        require(cpus.size()>=4,"need four distinct physical cores");
        if(schedule){
            // Pure arithmetic and CPU discovery only. No sampler allocation, no baseline lock.
            auto first=geometries[0];
            auto rate=forecast({0,0});
            cout<<"planning floor only, launch recomputes from completed baseline\n"
                <<gateText(first,rate,rate,1,chooseLength(first,rate,1,true,rate,hardStop));
            for(auto&g:geometries){
                cout<<"# "<<g.tag()<<" production_seed0="<<g.seed(0,0)<<" pilot1_seed0="<<g.seed(0,1)
                    <<" pilot2_seed0="<<g.seed(0,2)<<" projected_s="<<projected(g,rate,1,4096)<<'\n';
            }
            return 0;
        }
        require(!pauseRequested(root,hardStop),"stopped or deadline reached");
        auto rates=baselineRates(base);
        fs::create_directories(root);
        int lock=open((root/"run.lock").c_str(),O_RDWR|O_CREAT,0600);
        require(lock>=0&&flock(lock,LOCK_EX|LOCK_NB)==0,"another extension supervisor holds run.lock");
        cerr<<"supervisor="<<getpid()<<" deadline="<<hardStop<<" nice="<<getpriority(PRIO_PROCESS,0)
            <<" cpus="<<cpus[0]<<','<<cpus[1]<<','<<cpus[2]<<','<<cpus[3]
            <<" last_baseline_burn_us="<<1e6*rates.burn<<" last_baseline_save_us="<<1e6*rates.save<<'\n';
        int rc=campaign(root,rates,cpus,hardStop);
        if(!rc)cerr<<"All registered extension decisions processed. Check selection files for skipped rows.\n";
        return rc;
    }catch(const exception&e){cerr<<e.what()<<'\n';return 1;}
}
