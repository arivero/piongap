// Fixed matched-torus shell experiment. C++17, GNU/Linux, FFTW3 (serial).
// See plan.md and RUN.md. The supervisor never detaches a worker.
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
    uint64_t seed(int j,bool timing)const{return 281200000u+10000*z+100*xi+j+(timing?90000000u:0u);}
};
constexpr Geo geometries[]={
    {4,4,.605744218,.00617823478,1024,12288},
    {4,8,.607267180,.00076974514,2048,6144},
    {6,4,.605651505,.00617208942,1536,6144},
    {4,6,.606707735,.00182374828,1536,8192}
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
    int multiplicity=0;
    int8_t physical=-1,lattice=-1,moving=-1,axis=-1;
};
struct LowRow{
    double E=0,s=0,local=0,near=0,sigma=0,error=0;
    double U[3]{},P[3]{};
    Spin direction{};
};
struct HighRow{
    array<double,nbins> U{},P{};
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
            double m2=0.;
            for(int j=0;j<4;++j){
                int k=j==0?fast:q%L;
                if(j)q/=L;
                if(k){++active;ax=min(k,L-k);}
                m2+=lap[k];
            }
            Mode &m=modes[i];
            m.lapOver8=m2/8;
            m.multiplicity=(fast==0||fast==L/2)?1:2;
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

string descriptor(Geo g,int j,bool timing){
    ostringstream s;
    s<<setprecision(17)<<"bands-v1 "<<g.tag()<<' '<<g.beta<<' '<<g.h<<' '
      <<g.burn<<' '<<g.records<<' '<<g.seed(j,timing)<<' '<<j<<' '<<(timing?"excluded":"production");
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
int run(Geo g,int j,const fs::path&root,time_t deadline,bool timing){
    const fs::path dir=root/(timing?"timing":"production")/g.tag()/("c"+to_string(j));
    fs::create_directories(dir);
    const auto ck=dir/"restart.bin", data=dir/"rows.tsv", bands=dir/"bands.tsv";
    auto tag=descriptor(g,j,timing);
    Experiment sim(g,g.seed(j,timing));
    const int burn=timing?0:g.burn, end=burn+(timing?64:g.records);
    int completed=0;
    bool resuming=fs::exists(ck);
    if(resuming){
        ifstream f(ck,ios::binary);
        string info;getline(f,info);
        require(info==tag,"mismatched checkpoint parameters");
        uintmax_t l=0,h=0;
        f>>completed>>l>>h;
        require(f.good()&&completed>=0&&completed<=end,"bad checkpoint header");
        sim.restore(f);
        reopen(data,l);reopen(bands,h);
    }else{
        require(!fs::exists(data)&&!fs::exists(bands),"found prior rows without a checkpoint");
        sim.start(j%2);
    }
    ofstream low(data,ios::app),high(bands,ios::app);
    low.exceptions(ios::badbit|ios::failbit);high.exceptions(ios::badbit|ios::failbit);
    low<<setprecision(17);high<<setprecision(17);
    if(!resuming){
        ofstream info(dir/"parameters.txt"),bins(dir/"bins.tsv");
        info<<tag<<'\n';
        bins<<setprecision(17);sim.metadata(bins);
        info.close();bins.close();
        require(info.good()&&bins.good(),"metadata write failure");
        header(low,high);
    }
    auto save=[&](){
        low.flush();high.flush();syncFile(data);syncFile(bands);
        auto tmp=dir/"restart.partial";
        ofstream f(tmp,ios::binary|ios::trunc);
        f.exceptions(ios::badbit|ios::failbit);
        f<<tag<<'\n'<<completed<<' '<<fs::file_size(data)<<' '<<fs::file_size(bands)<<'\n';
        sim.save(f);f.close();syncFile(tmp);
        fs::rename(tmp,ck);syncFile(dir);
    };
    if(!resuming)save();
    if(completed==end)return 0;
    auto start=Clock::now();
    int first=completed,relax=0,fftCount=0;
    double fftSeconds=0,err=0,norm=0;
    while(completed<end && !stopped && time(nullptr)<deadline-60){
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
            }
        }
        if(completed%128==0 || completed==end || (timing&&completed==32)){
            save();
            if(timing&&completed==32){
                // Exercise exact restart including the cached Gaussian deviate.
                ifstream f(ck,ios::binary);
                string ignore;getline(f,ignore);getline(f,ignore);
                ostringstream before;before<<"";sim.save(before);
                sim.restore(f);
                ostringstream after;sim.save(after);
                require(before.str()==after.str(),"restart round trip");
            }
            double seconds=elapsed(start);
            ostringstream status;
            status<<setprecision(7)<<time(nullptr)<<' '<<tag<<" done="<<completed<<'/'<<end
                <<" saved="<<max(0,idx)<<" sessionIntervals="<<completed-first
                <<" elapsed="<<seconds<<" usPerSite="<<seconds*1.e6/((completed-first)*pow(g.size(),4))
                <<" nOR="<<relax<<" fftRows="<<fftCount<<" fftSec="<<fftSeconds
                <<" normErr="<<norm<<" fftErr="<<err<<'\n';
            ofstream progress(dir/"progress.log",ios::app);
            progress<<status.str();progress.close();require(progress.good(),"progress write failure");
            cerr<<status.str();
        }
    }
    if(completed<end){
        save();
        cerr<<tag<<" paused, completed="<<completed<<" saved="<<max(0,completed-burn)<<'\n';
        return 2;
    }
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
int supervise(const fs::path&root,Geo g,bool timing,time_t deadline,const vector<int>&cpus){
    const int chains=timing?1:4;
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
                ret=run(g,j,root,deadline,timing);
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
int main(int argc,char**argv){
    try{
        require(argc==3||argc==4,"usage: bands timing|production root [earlier-stop-unix-seconds]");
        bool timing=string(argv[1])=="timing";
        require(timing||string(argv[1])=="production","missing explicit mode");
        time_t deadline=argc==4?min(hardStop,time_t(stoll(argv[3]))):hardStop;
        require(time(nullptr)<deadline-60,"deadline reached");
        fs::path root=argv[2];fs::create_directories(root);
        int lock=open((root/"run.lock").c_str(),O_RDWR|O_CREAT,0600);
        require(lock>=0&&flock(lock,LOCK_EX|LOCK_NB)==0,"another supervisor holds run.lock");
        for(int s:{SIGTERM,SIGHUP,SIGINT,SIGPIPE})signal(s,interrupt);
        require(setpriority(PRIO_PROCESS,0,max(12,getpriority(PRIO_PROCESS,0)))==0,"cannot lower priority");
        auto cpus=physicalCores();
        require(cpus.size()>=(timing?1u:4u),"need four distinct cores for production");
        cerr<<"supervisor="<<getpid()<<" mode="<<argv[1]<<" deadline="<<deadline
            <<" nice="<<getpriority(PRIO_PROCESS,0)<<" cpus=";
        for(int i=0;i<(timing?1:4);++i)cerr<<cpus[i]<<',';
        cerr<<'\n';
        for(auto g:geometries){
            if(stopped||time(nullptr)>=deadline-60||fs::exists(root/"STOP"))return 2;
            auto batch=Clock::now();
            int rc=supervise(root,g,timing,deadline,cpus);
            cerr<<"geometry="<<g.tag()<<" wall="<<elapsed(batch)<<" exit="<<rc<<'\n';
            if(rc)return rc;
        }
        return 0;
    }catch(const exception&e){cerr<<e.what()<<'\n';return 1;}
}
