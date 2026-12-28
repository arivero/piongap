// Extension of ../analyze.cpp. Standalone C++17, with no simulation code.
// Read completed matched ensembles only. See ANALYSIS.md for archiving and use.
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
namespace fs=std::filesystem;
using namespace std;

constexpr int G=17,N=2*G;
constexpr double pi=3.14159265358979323846, shift=.1;
using Power=array<double,N>;
using Results=map<string,double>;
using List=vector<double>;
void check(bool ok,const string& msg){if(!ok)throw runtime_error(msg);}
double quot(double x,double y){return y!=0?x/y:nan("");}
double sq(double x){return x*x;}
bool close(double x,double y){return abs(x-y)<=1e-8*max(1.,abs(y));}
string label(int i){
    int b=i%G;
    return string(i<G?"ax_":"off_")+(b<8?"p"+to_string(b):b<16?"l"+to_string(b-8):"moving");
}
ofstream table(const fs::path&p){
    ofstream s(p);
    s.exceptions(ios::badbit|ios::failbit);
    s<<setprecision(16);
    return s;
}
ifstream input(const fs::path&p){
    ifstream f(p);check(bool(f),"cannot open "+p.string());return f;
}
struct Angular{double logW,y;};
Angular angular(double x){
    // W=I1(x)/x, y=x I2(x)/I1(x). Same positive-field estimator as compare_fields.cpp.
    check(isfinite(x)&&x>0,"invalid Bessel argument");
    if(x<30){
        double b=cyl_bessel_i(1.,x);
        return {log(b/x),x*cyl_bessel_i(2.,x)/b};
    }
    auto scaled=[x](int n){
        double term=1,sum=1;
        for(int j=1;j<=14;++j){term*=((2*j-1)*(2*j-1)-4*n*n)/(8.*j*x);sum+=term;}
        return sum;
    };
    double b=scaled(1);
    return {x+log(b)-.5*log(2*pi)-1.5*log(x),x*scaled(2)/b};
}
struct Row{double e,s,u,p,q0,qe,base;};
using Three=array<double,3>;
const array<string,3> orbitNames={"low","tie","high"};
const map<string,pair<int,int>> tags={{"z4x4",{4,4}},{"z4x6",{4,6}},{"z4x8",{4,8}},
    {"z6x4",{6,4}},{"z4x10",{4,10}},{"z4x12",{4,12}},{"z6x6",{6,6}}};
bool extension(const string&t){return t=="z4x10"||t=="z4x12"||t=="z6x6";}
struct Bands{Power r{};double grad=0;Three orbit{};};
struct Chain{vector<Row> rows;vector<Bands> fft;long long seed=0;};
struct Bin{vector<int> members;double w=0;int count=0;};
struct SplitMode{double m,y2;bool isP,isU,isM;};
// Validate all four production completion markers before loading any observations.
void preflight(const fs::path&path){
    const string tag=path.filename().string();
    check(tags.count(tag),"supply a registered geometry directory");
    const auto [z,xi]=tags.at(tag);
    int burn=0,n=0;
    double beta=0,h=0;
    if(extension(tag)){
        for(int j=0;j<4;++j)
            check(fs::is_regular_file(path/("c"+to_string(j))/"complete.txt"),"incomplete extension "+tag);
        auto sel=input(path.parent_path().parent_path()/"selection"/(tag+".txt"));
        string id,ok;int pilot;long long chosen;
        sel>>id>>ok>>pilot>>beta>>h>>burn>>n>>chosen;
        check(sel && id==tag && ok=="accepted" && (pilot==1||pilot==2) && beta>0 && h>0
              && burn==(xi==12?2560:2048) && (n==2048||n==3072||n==4096)
              && chosen>0,"invalid frozen production choice");
    }else{
        n=tag=="z4x4"?12288:tag=="z4x6"?8192:6144;
        burn=tag=="z4x4"?1024:tag=="z4x8"?2048:1536;
    }
    for(int j=0;j<4;++j){
        auto dir=path/("c"+to_string(j));
        auto params=input(dir/"parameters.txt");string line;
        getline(params,line);
        istringstream row(line);
        string magic,id,stage;double b0,h0;int b,m,ch;long long seed;
        row>>magic>>id>>b0>>h0>>b>>m>>seed>>ch>>stage;
        check(row&&magic=="bands-v1"&&id==tag&&stage=="production"&&ch==j&&b==burn&&m==n
            &&seed==281200000+10000*z+100*xi+j,"unregistered or non-production chain");
        if(extension(tag)){
            auto done=input(dir/"complete.txt");
            string prior;getline(done,prior);int count,saves;double db,ds;
            done>>count>>saves>>db>>ds;
            check(done&&line==prior&&count==burn+n&&saves==n&&db>0&&ds>0&&beta==b0&&h0==h,
                  "completion marker disagrees with selection");
        }
        auto f=input(dir/"progress.log");string last;
        while(getline(f,line))if(!line.empty())last=line;
        check(last.find(" done="+to_string(burn+n)+"/"+to_string(burn+n)+" saved="+to_string(n)+" ")!=string::npos,
              "incomplete chain "+tag);
    }
}
struct Sample{
    string name;
    int z=0,xi=0,L=0,records=0,burn=0;
    double beta=0,h=0,V=0,Y=0,target=0,escale=0,S=1,Se=0,maxerr=0,normerr=0;
    array<Chain,4> chains;
    array<int,N> counts{};
    Power masses{};
    vector<SplitMode> modes;
    map<string,Bin> bins;
    array<int,3> orbitCount{};
    map<string,Bin> overlap;
    explicit Sample(const string&tag):name(tag){
        z=tags.at(tag).first;xi=tags.at(tag).second;L=z*xi;V=pow(double(L),4);grid();
    }
    void grid(){
        // Enumerate the unsigned half of each axis independently, restoring all signs.
        // Generate the same masks independently of the sampler's r2c packing.
        int n=L/2+1;
        List ell(n);
        for(int k=0;k<n;++k)ell[k]=sq(2*sin(pi*k/L));
        auto ge=[](double x,double edge){return x>=edge || abs(x-edge)<=1.e-12;};
        for(int idx=1;idx<n*n*n*n;++idx){
            int copies=1,axes=0,q=idx;
            double m2=0,m4=0;
            array<int,4> folded{};
            for(int j=0;j<4;++j){
                int k=q%n;q/=n;m2+=ell[k];m4+=sq(ell[k]);folded[j]=k;
                if(k){++axes;if(k!=n-1)copies*=2;}
            }
            double l=sqrt(m2),y=xi*l,w=copies/sq(1+y*y);
            S+=w;Se+=w*m2/8;
            int base=axes==1?0:G,p=0,b=0;
            for(int edge=1;edge<=64;edge*=2)if(ge(y,edge))++p;
            for(int j=1;j<8;++j)if(ge(l,.5*j))++b;
            bool moving=ge(y,sqrt(xi))&&!ge(y,2*sqrt(xi));
            for(int id:{base+p,base+8+b,moving?base+16:-1})if(id>=0){counts[id]+=copies;masses[id]+=w;}
            bool upper=b==4||b==5;
            if(upper||p==2||moving){
                check(!(upper&&p==2),"primary bands overlap");
                modes.push_back({double(copies),y*y,p==2,upper,moving});
            }
            auto addModes=[&](const string&key){auto&v=overlap[key];v.count+=copies;v.w+=w;};
            if(p==2&&moving)addModes("P_intersect_M");
            if(p==2&&!moving)addModes("P_without_M");
            if(p!=2&&moving)addModes("M_without_P");
            if(upper&&moving)addModes("U_intersect_M");
            if(upper&&p==2)addModes("U_intersect_P");
            // Folded labels, all 4-tuples enumerated, signs included once.
            sort(folded.begin(),folded.end());
            if(folded[0]+folded[3]==L/2&&folded[1]+folded[2]==L/2){
                check(abs(m2-8)<1e-12&&upper&&axes>=2,"kinematic shell");
                double a=m4/64.-.375;
                orbitCount[abs(a)<=1.e-12?1:a<0?0:2]+=copies;
            }
        }
        auto add=[&](string key,vector<int> ids){
            Bin &band=bins[key];band.members=ids;
            for(auto i:ids){band.w+=masses[i];band.count+=counts[i];}
        };
        for(int i=0;i<N;++i)add(label(i),{i});
        for(int j=0;j<G;++j)add(label(j).substr(3),{j,G+j});
        add("P",{2,G+2});add("U",{12,13,G+12,G+13});
        vector<int> all;
        for(int j=0;j<8;++j){all.push_back(j);all.push_back(j+G);}
        add("nz",all);
        check(bins.at("nz").count==int(V)-1 && close(bins.at("nz").w,S-1),"grid normalization");
        for(string k:{"P_intersect_M","P_without_M","M_without_P","U_intersect_M","U_intersect_P"})
            overlap.try_emplace(k);
        check(overlap.at("P_intersect_M").count+overlap.at("P_without_M").count==bins.at("P").count
           &&overlap.at("P_intersect_M").count+overlap.at("M_without_P").count==bins.at("moving").count,
           "inconsistent overlap counts");
        check(orbitCount[0]>0 && orbitCount[1]>0 && orbitCount[2]>0, "missing orbit group");
    }
    void load(const fs::path&path,int ch){
        auto &chain=chains[ch];
        string version,tag,mode,line;
        int idx,b0,n0;double beta0,h0;
        auto params=input(path/"parameters.txt");
        params>>version>>tag>>beta0>>h0>>b0>>n0>>chain.seed>>idx>>mode;
        check(params && version=="bands-v1"&&mode=="production"&&idx==ch,"invalid production header");
        if(ch==0){
            name=tag;check(tag.size()>3 && tag[0]=='z'&&tag.find('x')!=string::npos,"geometry name");
            z=stoi(tag.substr(1,tag.find('x')-1));xi=stoi(tag.substr(tag.find('x')+1));
            L=z*xi;V=pow(double(L),4);Y=pow(double(z),4)/4;
            target=1/(1+sq(2*xi*sin(pi/L)));
            records=n0;burn=b0;beta=beta0;h=h0;
            check(L>=8&&L%2==0&&records>0&&records%4==0,"geometry or production length");
            grid();
        }
        check(tag==name && b0==burn && n0==records && beta0==beta&&h0==h,"incompatible chains");
        auto progress=input(path/"progress.log");
        string last;
        while(getline(progress,line))if(!line.empty())last=line;
        check(last.find(" done="+to_string(burn+records)+"/"+to_string(burn+records)+" saved="+to_string(records)+" ")!=string::npos,
              "not a completed chain: "+path.string());
        auto metadata=input(path/"bins.tsv");getline(metadata,line);
        for(int i=0;i<N;++i){
            string key;int count;double w;
            metadata>>key>>count>>w;
            check(metadata&&key==label(i)&&count==counts[i]&&close(w,masses[i]),"shell count or weight mismatch");
        }
        auto cheap=input(path/"rows.tsv"),high=input(path/"bands.tsv");
        getline(cheap,line);check(line=="i\tenergy\tradius\tU1\tP1\tU2\tP2\tU3\tP3\tproj0\tproj1\tS0\tmaxerr\tsteps","rows header");
        getline(high,line);
        string expected="i";
        for(int i=0;i<N;++i)expected+="\tU_"+label(i)+"\tP_"+label(i);
        check(line==expected+"\tall_U\tall_P\tgrad_U\tgrad_P\tcontrol","bands header");
        ifstream orbit;
        if(extension(name)){
            auto countsFile=input(path/"orbit-counts.tsv");getline(countsFile,line);
            for(int j=0;j<3;j++){
                int n;string group;countsFile>>group>>n;
                check(countsFile&&group==orbitNames[j]&&n==orbitCount[j],"orbit counts mismatch");
            }
            countsFile>>ws;check(countsFile.eof(),"extra orbit counts");
            orbit=input(path/"orbit.tsv");getline(orbit,line);
            check(line=="i\tU_low\tP_low\tU_tie\tP_tie\tU_high\tP_high","orbit header");
        }
        chain.rows.reserve(records);chain.fft.reserve(records/4);
        for(int i=1;i<=records;++i){
            Row r{};int ix,steps;double u2,p2,u3,p3,s0,err;
            cheap>>ix>>r.e>>r.s>>r.u>>r.p>>u2>>p2>>u3>>p3>>r.q0>>r.qe>>s0>>err>>steps;
            check(cheap&&ix==i&&r.s>0&&abs(s0)<=r.s*(1+1e-12)&&steps>=1&&steps<=max(3,xi)
                &&err>=0&&err<1e-8&&r.u>=r.p&&u2>=p2&&u3>=p3,"invalid cheap record");
            r.base=angular(h*r.s).logW;normerr=max(normerr,err);
            chain.rows.push_back(r);
            if(i%4)continue;
            high>>ix;check(ix==i,"FFT row alignment");
            Bands band;double U[2]{},P[2]{},containerU=0,containerP=0;
            for(int j=0;j<N;++j){
                double a,b;high>>a>>b;
                check(high&&b>=0&&a>=b*(1-1.e-12)&&(counts[j]>0||a==0),"invalid Fourier power");
                band.r[j]=(a-4*b)/(3*V);
                if(j==G+13){containerU=a;containerP=b;} // all orbit points lie in off_l5
                if(j%G!=16){int k=(j%G)/8;U[k]+=a;P[k]+=b;}
            }
            double tu,tp,gu,gp,ctrl;
            high>>tu>>tp>>gu>>gp>>ctrl;
            check(high&&ctrl>=0&&ctrl<1.e-8&&close(tu,V*V)&&close(tp,V*V*r.q0)
                  &&close(gu,V*V*(1-r.e/(4*V)))&&close(gp,V*V*(r.q0-r.qe)),"FFT control");
            for(int k=0;k<2;++k)check(close(U[k]+r.s*r.s,tu)&&close(P[k]+r.s*r.s,tp),"partition");
            band.grad=(gu-4*gp)/(3*V);maxerr=max(maxerr,ctrl);
            if(extension(name)){
                double rawU=0,rawP=0;
                orbit>>ix;check(orbit&&ix==i,"orbit index");
                for(int j=0;j<3;++j){
                    double a,b;orbit>>a>>b;
                    check(orbit&&isfinite(a)&&isfinite(b)&&b>=0&&a>=b*(1-1.e-12),"invalid orbit power");
                    band.orbit[j]=(a-4*b)/(3*V);
                    rawU+=a;rawP+=b;
                }
                check(rawU<=containerU*(1+1.e-10)&&rawP<=containerP*(1+1.e-10),"orbit power outside parent band");
            }
            chain.fft.push_back(band);
        }
        cheap>>ws;high>>ws;check(cheap.eof()&&high.eof(),"unexpected extra records");
        if(extension(name)){orbit>>ws;check(orbit.eof(),"unexpected extra orbit rows");}
    }
    explicit Sample(const fs::path&path){
        preflight(path);
        set<long long> seeds;double e=0;
        for(int ch=0;ch<4;++ch){
            load(path/("c"+to_string(ch)),ch);
            check(seeds.insert(chains[ch].seed).second,"repeated seed");
            for(auto &r:chains[ch].rows)e+=r.e;
        }
        e/=4*records;
        for(auto &c:chains)for(auto&r:c.rows){r.e-=e;escale+=r.e*r.e;}
        escale=sqrt(escale/(4*records));check(escale>0,"constant energy");
        for(auto &c:chains)for(auto&r:c.rows)r.e/=escale;
        // Need the uncentred event energy only for the nearest-neighbour term.
        Emean=e;
    }
    double Emean=0;
    Three split(double D)const{
        double lo=0,hi=0,moving=0;
        for(auto &v:modes){
            double w=v.m*D/((1+v.y2)*(1+(1-D)*v.y2));
            if(v.isP)lo+=w;
            if(v.isU)hi+=w;
            if(v.isM)moving+=w;
        }
        return {lo/bins.at("P").w,hi/bins.at("U").w,moving/bins.at("moving").w};
    }
};
struct Select {
    int b=4,drop=-1,parity=-1,half=-1,chain=-1;
    bool use(const Sample&s,int j,int i)const{
        if(i>=s.records/b*b || (parity>=0&&j%2!=parity)||(half>=0&&int(i>=s.records/2)!=half)
           ||(chain>=0&&j!=chain))return false;
        return j*(s.records/b)+i/b!=drop;
    }
};
struct Fit{double db=0,logh=0;};
struct Match {double y=0,f=0,by=0,uy=0,bf=0,uf=0;};
Match transfer(const Sample&s,Select sel,Fit v){
    double h=s.h*exp(v.logh),W=0,E=0;
    Match m;
    for(int j=0;j<4;++j)for(int i=0;i<s.records;++i){
        if(!sel.use(s,j,i))continue;
        const auto&r=s.chains[j].rows[i];
        double xx=sq(h*r.s);
        auto a=angular(h*r.s);
        double y=a.y,dy=xx-2*y-y*y,alpha=y/xx,da=(dy-2*y)/xx;
        double f=h*h*((r.u-r.p)-alpha*(r.u-4*r.p))/3,df=2*f-h*h*da*(r.u-4*r.p)/3;
        double w=exp(v.db*r.e+a.logW-r.base-s.Y*v.logh);
        W+=w;E+=w*r.e;
        m.y+=w*y;m.by+=w*r.e*y;m.uy+=w*(dy+y*y);
        m.f+=w*f;m.bf+=w*r.e*f;m.uf+=w*(df+y*f);
    }
    m.y/=W;m.f/=W;
    m.by=(m.by-m.y*E)/W;m.bf=(m.bf-m.f*E)/W;
    m.uy=m.uy/W-sq(m.y);m.uf=m.uf/W-m.y*m.f;
    return m;
}
Fit fit(const Sample&s,Select sel,Fit v){
    for(int i=0;i<16;++i){
        auto m=transfer(s,sel,v);
        double a=s.Y-m.y,b=s.Y*s.target-m.f;
        if(max(abs(a),abs(b))<1e-9)return v;
        double det=m.by*m.uf-m.uy*m.bf;
        check(isfinite(det)&&abs(det)>1e-10,"singular matching");
        double db=(a*m.uf-b*m.uy)/det,du=(m.by*b-m.bf*a)/det;
        double scale=max({1.,abs(db),10*abs(du)});
        v.db+=db/scale;v.logh+=du/scale;
    }
    throw runtime_error("matching failed: "+s.name);
}
struct Sums{
    double W=0,WW=0,y=0,x2=0,q0=0,qe=0,wfft=0,wwfft=0,Yfft=0,Xfft=0,Q0=0,Qe=0,grad=0,peak=0,fpeak=0;
    int rows=0,nfft=0;
    Power modes{},deriv{};
    Three orbit{};
};
struct Field{double h,b,center;};
struct Event{double w,y,x2,c;};
Field field(const Sample&s,Fit v,double factor){
    double t=v.logh+.5*log(factor);return {s.h*exp(t),v.db,s.Y*t};
}
Event event(const Row&r,Field v){
    double x=v.h*r.s;
    auto a=angular(x);
    return {exp(v.b*r.e+a.logW-r.base-v.center),a.y,x*x,1-4*a.y/(x*x)};
}
Sums collect(const Sample&s,Select sel,Field v){
    Sums m;
    for(int j=0;j<4;++j)for(int i=0;i<s.records;++i){
        if(!sel.use(s,j,i))continue;
        const auto&r=s.chains[j].rows[i];
        auto a=event(r,v);
        double w=a.w;
        m.W+=w;m.WW+=w*w;m.peak=max(m.peak,w);
        m.y+=w*a.y;m.x2+=w*a.x2;
        double q0=w*a.c*(4*r.q0-1)/3,qe=w*a.c*(4*r.qe-(r.e*s.escale+s.Emean)/(4*s.V))/3;
        m.q0+=q0;m.qe+=qe;++m.rows;
        if(i%4!=3)continue;
        const auto&band=s.chains[j].fft[i/4];
        m.wfft+=w;m.wwfft+=w*w;m.fpeak=max(m.fpeak,w);++m.nfft;
        m.Yfft+=w*a.y;m.Xfft+=w*a.x2;m.Q0+=q0;m.Qe+=qe;
        m.grad+=w*a.c*band.grad;
        double dc=-4*(a.x2-4*a.y-a.y*a.y)/a.x2;
        for(int k=0;k<N;++k){
            m.modes[k]+=w*a.c*band.r[k];
            m.deriv[k]+=w*(dc+a.c*(a.y-s.Y))*band.r[k];
        }
        for(int k=0;k<3;++k)m.orbit[k]+=w*a.c*band.orbit[k];
    }
    check(m.rows>0&&m.nfft>0&&m.W>0&&m.wfft>0&&isfinite(m.WW),"empty or nonfinite weights");
    m.y/=m.W;m.x2/=m.W;m.q0/=m.W;m.qe/=m.W;
    m.Yfft/=m.wfft;m.Xfft/=m.wfft;m.Q0/=m.wfft;m.Qe/=m.wfft;m.grad/=m.wfft;
    for(auto&v0:m.modes)v0/=m.wfft;
    for(auto&v0:m.deriv)v0/=m.wfft;
    for(auto&v0:m.orbit)v0/=m.wfft;
    return m;
}
double sumBand(const Power&u,const Bin&b){
    double r=0;
    for(int j:b.members)r+=u[j];
    return r;
}
Results calculate(const Sample&s,Select sel,Fit v){
    Results out;
    auto mid=field(s,v,1),minus=field(s,v,1-shift),plus=field(s,v,1+shift);
    auto m=collect(s,sel,mid),l=collect(s,sel,minus),r=collect(s,sel,plus);
    const double h=mid.h,D=4+m.y-m.x2/m.y,chi=m.y/(sq(h)*s.V),M=m.y/(h*s.V);
    out["beta"]=s.beta+v.db/s.escale;out["h"]=h;out["M"]=M;out["Y"]=m.y;
    out["chi"]=chi;out["D"]=D;out["betaZ"]=out["beta"]*chi/(s.xi*s.xi);
    auto solved=transfer(s,sel,v);
    out["Y_residual"]=solved.y-s.Y;out["axial_residual"]=solved.f-s.Y*s.target;
    out["g4"]=12*D;out["J"]=s.V*(M*M-m.q0)/(chi*D*s.S);
    out["Je"]=s.V*(m.qe-m.q0)/(chi*D*s.Se);
    out["Mminus"]=l.y/(minus.h*s.V);out["Mplus"]=r.y/(plus.h*s.V);
    double rm=l.y/((1-shift)*m.y),rp=r.y/((1+shift)*m.y);
    double t1=(rm-rp)/(2*shift),t2=(rm+rp-2)/(2*shift*shift),t0=1+shift*shift*t2;
    out["Dlo"]=2*(t1-sq(shift)*(t2-sq(t1-t2)/(t0-t1)));
    out["Dhi"]=2*(t1-sq(shift)*sq(t2)/t1);
    auto diag=[&](const Sums&v,const string&n){
        out["KishRows"+n]=sq(v.W)/(v.rows*v.WW);
        out["KishFFT"+n]=sq(v.wfft)/(v.nfft*v.wwfft);
        out["MaxWeightRows"+n]=v.peak/v.W;out["MaxWeightFFT"+n]=v.fpeak/v.wfft;
    };
    diag(m,"0");diag(l,"minus");diag(r,"plus");
    double nz=sumBand(m.modes,s.bins.at("nz"));
    double fchi=m.Yfft/(sq(h)*s.V),fm=m.Yfft/(h*s.V),fd=4+m.Yfft-m.Xfft/m.Yfft;
    double contact=s.V*(sq(fm)-m.Q0)-fchi*fd,edge=s.V*(m.Qe-m.Q0);
    check(close(contact,nz)&&close(edge,m.grad),"FFT subset disagrees with local identities");
    out["FFT_contact_error"]=nz-contact;out["FFT_edge_error"]=m.grad-edge;
    out["Jfft"]=(nz+fchi*fd)/(fchi*fd*s.S);out["Jefft"]=m.grad/(fchi*fd*s.Se);
    out["Jfft-J"]=out["Jfft"]-out["J"];out["Jefft-Je"]=out["Jefft"]-out["Je"];
    for(const auto &[id,b]:s.bins){
        if(!b.count)continue;
        double R=sumBand(m.modes,b),Rm=sumBand(l.modes,b),Rp=sumBand(r.modes,b);
        double slope=(Rm/(1-shift)-Rp/(1+shift))/(2*shift);
        string k=id+".";
        out[k+"R"]=R;out[k+"Rminus"]=Rm;out[k+"Rplus"]=Rp;
        out[k+"slope"]=slope;out[k+"T"]=quot(slope,R);
        out[k+"mean"]=R/b.w;out[k+"J"]=R/(chi*D*b.w);
        out[k+"fraction"]=quot(R,nz);
    }
    auto [p0,u0,m0]=s.split(D);
    out["C"]=quot(out.at("U.mean"),out.at("P.mean"));
    out["Csplit"]=quot(u0,p0);out["C-Csplit"]=out["C"]-out["Csplit"];
    out["split_linear"]=out["U.mean"]-out["Csplit"]*out["P.mean"];
    out["TU-TP"]=out["U.T"]-out["P.T"];
    out["field_linear"]=out["U.slope"]*out["P.R"]-out["P.slope"]*out["U.R"];
    out["G"]=quot(sumBand(m.deriv,s.bins.at("U")),out.at("U.R"))-
             quot(sumBand(m.deriv,s.bins.at("P")),out.at("P.R"));
    double r2=sq(1-sq(shift));
    out["Glo"]=2*(r2*out["P.T"]-out["U.T"]);out["Ghi"]=2*(out["P.T"]-r2*out["U.T"]);
    out["G-lo"]=out["G"]-out["Glo"];out["hi-G"]=out["Ghi"]-out["G"];
    out["JD"]=out["J"]*D;
    out["Pnorm"]=D*out["P.J"];out["Unorm"]=D*out["U.J"];out["Mnorm"]=D*out["moving.J"];
    out["M_over_P"]=quot(out.at("moving.mean"),out.at("P.mean"));
    out["Msplit_over_Psplit"]=quot(m0,p0);
    out["M_split_linear"]=out.at("moving.mean")-out.at("P.mean")*out.at("Msplit_over_Psplit");
    if(extension(s.name)){
        double y2=8.*s.xi*s.xi;
        out["orbit.split"]=chi*D/((1+y2)*(1+(1-D)*y2));
        for(int j=0;j<3;++j){
            string key="orbit."+orbitNames[j];
            out[key+".R"]=m.orbit[j];
            out[key]=m.orbit[j]/s.orbitCount[j];
            out[key+".minus"]=l.orbit[j]/s.orbitCount[j];
            out[key+".plus"]=r.orbit[j]/s.orbitCount[j];
            out[key+".residual"]=out[key]-out["orbit.split"];
            out[key+".J"]=quot(out[key]*sq(1+y2),chi*D);
        }
        out["orbit.high-low"]=out["orbit.high"]-out["orbit.low"];
        out["orbit.high-low_norm"]=quot(out["orbit.high-low"]*sq(1+y2),chi*D);
    }
    return out;
}
const vector<string> focus={"beta","h","M","Y","D","J","Je","C","Csplit","C-Csplit",
 "split_linear","P.R","U.R","P.mean","U.mean","P.J","U.J","P.T","U.T","TU-TP","field_linear",
 "P.fraction","U.fraction","moving.fraction","moving.J","moving.T","KishRows0","KishFFTminus","KishFFT0","KishFFTplus"};
struct Jack{Results avg,se,bias;vector<Results> reps;};
Jack jackknife(const Sample&s,Fit v,int b,Select sel,ostream*save){
    sel.b=b;
    const auto base=calculate(s,sel,fit(s,sel,v));
    Jack res;
    for(int j=0;j<4;++j)for(int k=0;k<s.records/b;++k){
        sel.drop=-1;
        if(!sel.use(s,j,k*b))continue;
        sel.drop=j*(s.records/b)+k;
        auto rep=calculate(s,sel,fit(s,sel,v));
        if(save){
            *save<<b<<'\t'<<j<<'\t'<<k;
            for(const auto &[id,val]:rep)*save<<'\t'<<val;
            *save<<'\n';
        }
        for(const auto&[id,val]:rep)res.avg[id]+=val;
        res.reps.push_back(move(rep));
    }
    const double n=res.reps.size();
    check(n>=4,"too few blocks");
    for(auto&[id,avg]:res.avg){
        avg/=n;
        res.bias[id]=(avg-base.at(id))*(n-1);
        double var=0;for(auto&r:res.reps)var+=sq(r.at(id)-avg);
        res.se[id]=sqrt((n-1)*var/n);
    }
    return res;
}
double covariance(const Jack&j,const string&a,const string&b){
    double val=0;
    for(const auto&r:j.reps)val+=(r.at(a)-j.avg.at(a))*(r.at(b)-j.avg.at(b));
    return val*(j.reps.size()-1)/j.reps.size();
}
void autocorrelation(const Sample&s,Fit v,const Results&all,const fs::path&path){
    auto out=table(path/"autocorrelation.tsv");
    out<<"chain\tquantity\tstride\tn\tmean\tlag1\twindow\ttau_saved\ttau_intervals\tESS_serial\n";
    auto mf=field(s,v,1),lf=field(s,v,1-shift),rf=field(s,v,1+shift);
    auto cm=collect(s,{},mf),cl=collect(s,{},lf),cr=collect(s,{},rf);
    for(int j=0;j<4;++j){
        map<string,List> series;
        const auto &chain=s.chains[j];auto mid=field(s,v,1);
        for(int i=0;i<s.records;++i){
            const auto&r=chain.rows[i];
            series["energy"].push_back(r.e*s.escale+s.Emean);
            series["radius"].push_back(r.s);
            auto x=event(r,mid);
            // Unnormalized linearized fixed-action influences (only for autocorrelation).
            series["D-fixed"].push_back(x.w*((1+(4+all.at("Y")-all.at("D"))/all.at("Y"))*
                (x.y-all.at("Y"))-(x.x2-all.at("Y")*(4+all.at("Y")-all.at("D")))/all.at("Y")));
            if(i%4!=3)continue;
            double pp=sumBand(chain.fft[i/4].r,s.bins.at("P")),uu=sumBand(chain.fft[i/4].r,s.bins.at("U"));
            series["P-fixed"].push_back(x.w*(x.c*pp-all.at("P.R")));
            series["U-fixed"].push_back(x.w*(x.c*uu-all.at("U.R")));
            series["C-fixed"].push_back(x.w*x.c*(uu/s.bins.at("U").w-all.at("C")*pp/s.bins.at("P").w));
            auto l=event(r,lf),rr=event(r,rf);
            auto influence=[&](const string&band,double power){
                double slope=(l.w*(l.c*power-all.at(band+".Rminus"))/((1-shift)*cl.wfft)
                         -rr.w*(rr.c*power-all.at(band+".Rplus"))/((1+shift)*cr.wfft))/(2*shift);
                double center=x.w*(x.c*power-all.at(band+".R"))/cm.wfft;
                return cm.nfft*(slope-all.at(band+".T")*center)/all.at(band+".R");
            };
            series["TU-TP-fixed"].push_back(influence("U",uu)-influence("P",pp));
            const auto &fft=chain.fft[i/4];
            double mm=sumBand(fft.r,s.bins.at("moving"));
            if(s.xi!=4&&all.at("moving.R")!=0&&all.at("P.R")!=0)
                series["B-fixed"].push_back(x.w*x.c*(mm/all.at("moving.R")-pp/all.at("P.R")));
            double dc=-4*(x.x2-4*x.y-x.y*x.y)/x.x2;
            auto dlog=[&](const string&band,double power){
                double R=all.at(band+".R");
                double mean=quot(sumBand(cm.deriv,s.bins.at(band)),R);
                return quot(x.w*power*(dc+x.c*(x.y-s.Y-mean)),R);
            };
            if(all.at("U.R")!=0&&all.at("P.R")!=0)
                series["G-fixed"].push_back(dlog("U",uu)-dlog("P",pp));
            if(extension(s.name))
                series["orbit-high-low-fixed"].push_back(x.w*(x.c*(fft.orbit[2]/s.orbitCount[2]-
                    fft.orbit[0]/s.orbitCount[0])-all.at("orbit.high-low")));
        }
        for(auto& [label,x]:series){
            int n=int(x.size()),stride=s.records/n;
            double mean=accumulate(x.begin(),x.end(),0.)/n;
            for(auto&z:x)z-=mean;
            auto cov=[&](int lag){return inner_product(x.begin()+lag,x.end(),x.begin(),0.)/n;};
            double c0=cov(0),lag1=cov(1)/c0,tau=-.5;int end=-1;
            for(int k=0;k+1<n/4;k+=2){
                double pair=(cov(k)+cov(k+1))/c0;
                if(!(pair>0))break;
                tau+=pair;end=k+1;
            }
            out<<j<<'\t'<<label<<'\t'<<stride<<'\t'<<n<<'\t'<<mean<<'\t'<<lag1<<'\t'
               <<end<<'\t'<<tau<<'\t'<<tau*stride<<'\t'<<(tau>0?n/(2*tau):nan(""))<<'\n';
        }
    }
}
using JackSet=map<int,Jack>;
struct Group{
    Results center;
    JackSet j;
    bool logB=false,logC=false,ok0=false,okShift=false;
};
vector<string> important(const Sample&s){
    auto v=focus;
    for(string k:{"moving.R","moving.mean","M_over_P","Msplit_over_Psplit","M_split_linear","JD",
            "Pnorm","Unorm","Mnorm","G","Glo","Ghi","G-lo","hi-G","B","Bsplit","B-Bsplit",
            "logC","logCsplit","logC-logCsplit","FFT_contact_error","FFT_edge_error"})v.push_back(k);
    if(extension(s.name)){
        for(string k:{"orbit.low","orbit.tie","orbit.high","orbit.high-low","orbit.high-low_norm","orbit.split",
             "orbit.low.residual","orbit.tie.residual","orbit.high.residual"})v.push_back(k);
    }
    return v;
}
bool adequate(const Results&r,bool offsets){
    for(string family:{"KishRows","KishFFT"}){
        if(!(r.at(family+"0")>=.50))return false;
        if(offsets&&(!(r.at(family+"minus")>=.30)||!(r.at(family+"plus")>=.30)))return false;
    }
    return true;
}
bool canLog(const Group&g,const string&first){
    for(const string &key:{first,string("P")}){
        string var=key+".mean";
        if(!(g.center.at(var)>3*g.j.at(256).se.at(var)))return false;
        for(auto&entry:g.j)for(auto&r:entry.second.reps)if(!(r.at(var)>0))return false;
    }
    return true;
}
void logs(Results&r,bool logB,bool logC){
    auto logarithm=[&](bool ok,string v){return ok&&r.at(v)>0?log(r.at(v)):nan("");};
    r["B"]=logarithm(logB,"M_over_P");
    r["Bsplit"]=logarithm(logB,"Msplit_over_Psplit");
    r["B-Bsplit"]=r["B"]-r["Bsplit"];
    r["logC"]=logarithm(logC,"C");r["logCsplit"]=logarithm(logC,"Csplit");
    r["logC-logCsplit"]=r["logC"]-r["logCsplit"];
}
Group evaluate(const Sample&s,Fit v,Select sel,bool main){
    Group g;
    v=fit(s,sel,v);
    g.center=calculate(s,sel,v);
    for(int b:{256,128,512}){
        if(!main&&b!=256)continue;
        check(s.records%b==0,"partial blocks disallowed");
        g.j[b]=jackknife(s,v,b,sel,nullptr);
        if(main)cerr<<s.name<<" block "<<b<<" replicates="<<g.j[b].reps.size()<<'\n';
    }
    g.ok0=adequate(g.center,false);g.okShift=adequate(g.center,true);
    g.logB=canLog(g,"moving");g.logC=canLog(g,"U");
    logs(g.center,g.logB,g.logC);
    for(auto&it:g.j){
        auto &j=it.second;
        for(auto&r:j.reps)logs(r,g.logB,g.logC);
        for(string id:{"B","Bsplit","B-Bsplit","logC","logCsplit","logC-logCsplit"}){
            double n=j.reps.size(),mean=0,var=0;
            for(auto&r:j.reps)mean+=r.at(id)/n;
            for(auto&r:j.reps)var+=sq(r.at(id)-mean);
            j.avg[id]=mean;j.se[id]=sqrt((n-1)*var/n);j.bias[id]=(mean-g.center.at(id))*(n-1);
        }
    }
    return g;
}
void writeGrid(const Sample&s,ostream&f){
    auto emit=[&](const string&name,int n,double w){
        f<<s.name<<'\t'<<name<<'\t'<<n<<'\t'<<w<<'\t'<<w/(s.S-1)<<'\n';
    };
    for(auto&b:s.bins)emit(b.first,b.second.count,b.second.w);
    for(auto&b:s.overlap)emit(b.first,b.second.count,b.second.w);
    for(int j=0;j<3;++j)emit("orbit."+orbitNames[j],s.orbitCount[j],s.orbitCount[j]/sq(1+8.*s.xi*s.xi));
}
void summarize(const Sample&s,const fs::path&path,const Group&g){
    const auto &all=g.center;
    const auto &jk=g.j;
    const auto &main=jk.at(256);
    auto gridfile=table(path/"grid.tsv");
    gridfile<<"geometry\tband\tmodes\tweight\tnz_fraction\n";writeGrid(s,gridfile);
    auto focusKeys=important(s);
    if(extension(s.name)){
        auto orbits=table(path/"orbits.tsv");
        orbits<<"stratum\tmodes\tSband\tRsum\tRpermode\tse256\tpermode_minus\tpermode_plus\tsplit_permode\tresidual\tresidual_se\tJ\tJ_se\n";
        for(int i=0;i<3;i++){
            string key="orbit."+orbitNames[i];
            orbits<<orbitNames[i]<<'\t'<<s.orbitCount[i]<<'\t'<<s.orbitCount[i]/sq(1+8.*s.xi*s.xi)
                 <<'\t'<<all.at(key+".R")<<'\t'<<all.at(key)<<'\t'<<main.se.at(key)
                 <<'\t'<<all.at(key+".minus")<<'\t'<<all.at(key+".plus")<<'\t'<<all.at("orbit.split")
                 <<'\t'<<all.at(key+".residual")<<'\t'<<main.se.at(key+".residual")
                 <<'\t'<<all.at(key+".J")<<'\t'<<main.se.at(key+".J")<<'\n';
        }
    }
    auto summary=table(path/"summary.tsv");
    summary<<"quantity\tvalue\tse256\tse128\tse512\tbias256\n";
    for(const auto&[key,val]:all)
        summary<<key<<'\t'<<val<<'\t'<<main.se.at(key)<<'\t'<<jk.at(128).se.at(key)
               <<'\t'<<jk.at(512).se.at(key)<<'\t'<<(key.find("MaxWeight")==0?nan(""):main.bias.at(key))<<'\n';
    auto cov=table(path/"covariance.tsv");
    cov<<"quantity1\tquantity2\tcovariance256\tcorrelation256\n";
    for(auto&a:focusKeys)for(auto&b:focusKeys){
        double c=covariance(main,a,b);
        cov<<a<<'\t'<<b<<'\t'<<c<<'\t'<<quot(c,main.se.at(a)*main.se.at(b))<<'\n';
    }
    auto reps=table(path/"replicas.tsv");
    reps<<"block\tdropped_chain\tdropped_block";
    for(auto &k:all)reps<<'\t'<<k.first;
    reps<<'\n';
    double yerr=abs(all.at("Y_residual")),aerr=abs(all.at("axial_residual")),
           ferr=abs(all.at("FFT_contact_error")),gerr=abs(all.at("FFT_edge_error"));
    auto gate=table(path/"acceptance.tsv");
    gate<<"geometry\tblock\treplicas\tcentral_overlap_ok\tall_fields_overlap_ok\tweak_center_deletions\tweak_shifted_deletions\tlogB\tlogC\n";
    for(auto&[b,j]:jk){
        int bad0=0,badShift=0;
        for(size_t i=0;i<j.reps.size();++i){
            const auto&r=j.reps[i];
            reps<<b<<'\t'<<i/(s.records/b)<<'\t'<<i%(s.records/b);
            for(auto&k:all)reps<<'\t'<<r.at(k.first);
            reps<<'\n';
            if(!adequate(r,false))++bad0;
            if(!adequate(r,true))++badShift;
            yerr=max(yerr,abs(r.at("Y_residual")));aerr=max(aerr,abs(r.at("axial_residual")));
            ferr=max(ferr,abs(r.at("FFT_contact_error")));gerr=max(gerr,abs(r.at("FFT_edge_error")));
        }
        gate<<s.name<<'\t'<<b<<'\t'<<j.reps.size()<<'\t'<<g.ok0<<'\t'<<g.okShift<<'\t'<<bad0<<'\t'<<badShift<<'\t'<<g.logB<<'\t'<<g.logC<<'\n';
    }
    auto raw=table(path/"info.tsv");
    raw<<"geometry\tz\txi\tL\tbeta0\th0\trows\tfftrows\tS\tSe\tmax_fft_error\tmax_norm_error\tmax_Y_residual\tmax_axial_residual\tmax_contact_abs\tmax_edge_abs\n"
       <<s.name<<'\t'<<s.z<<'\t'<<s.xi<<'\t'<<s.L<<'\t'<<s.beta<<'\t'<<s.h<<'\t'
       <<4*s.records<<'\t'<<s.records<<'\t'<<s.S<<'\t'<<s.Se<<'\t'<<s.maxerr<<'\t'<<s.normerr
       <<'\t'<<yerr<<'\t'<<aerr<<'\t'<<ferr<<'\t'<<gerr<<'\n';
    auto shell=table(path/"shells.tsv");
    const vector<string> values{"Rminus","R","Rplus","J","T","fraction","mean"};
    shell<<"band\tcount\tSband\tbubble_fraction";
    for(auto&name:values)shell<<'\t'<<name<<'\t'<<name<<"_se";
    shell<<"\tR_flag\n";
    for(auto&[id,b]:s.bins){
        shell<<id<<'\t'<<b.count<<'\t'<<b.w<<'\t'<<b.w/(s.S-1);
        for(auto&name:values){
            string key=id+"."+name;
            if(b.count)shell<<'\t'<<all.at(key)<<'\t'<<main.se.at(key);
            else shell<<"\tNA\tNA";
        }
        shell<<'\t'<<(!b.count?"empty":all.at(id+".R")>3*main.se.at(id+".R")?"positive_3se":"weak_or_negative")<<'\n';
    }
}
void analyze(const fs::path&path,const fs::path&out){
    check(!fs::exists(out),"select a fresh analysis output directory");
    Sample s(path);
    auto v=fit(s,{},{});
    auto main=evaluate(s,v,{},true);
    fs::create_directories(out);
    summarize(s,out,main);
    auto spl=table(out/"splits.tsv");
    spl<<"split\tquantity\tfirst\tsecond\tfirst_se\tsecond_se\tdifference\tdifference_se\tfirst_ok0\tsecond_ok0\tfirst_ok_both\tsecond_ok_both\n";
    for(int k=0;k<2;k++){
        Select a{},b{};
        if(k){a.half=0;b.half=1;}else{a.parity=0;b.parity=1;}
        check(s.records%512==0,"split analysis requires chain lengths divisible by 512");
        auto g1=evaluate(s,v,a,false),g2=evaluate(s,v,b,false);
        for(auto&id:important(s)){
            double x=g1.center.at(id),y=g2.center.at(id),dx=g1.j.at(256).se.at(id),dy=g2.j.at(256).se.at(id);
            spl<<(k?"early_late":"haar_aligned")<<'\t'<<id<<'\t'<<x<<'\t'<<y<<'\t'<<dx<<'\t'<<dy
               <<'\t'<<x-y<<'\t'<<hypot(dx,dy)<<'\t'<<g1.ok0<<'\t'<<g2.ok0<<'\t'<<g1.okShift<<'\t'<<g2.okShift<<'\n';
        }
    }
    spl.close();
    auto subs=table(out/"subsets.tsv");
    subs<<"subset\tquantity\tvalue\n";
    for(int j=-1;j<4;++j){
        Select a{};a.chain=j;
        auto vals=calculate(s,a,j<0?Fit{}:fit(s,a,v));
        for(auto&id:important(s))if(vals.count(id))
            subs<<(j<0?"sampling_action":"c"+to_string(j))<<'\t'<<id<<'\t'<<vals.at(id)<<'\n';
    }
    subs.close();
    autocorrelation(s,v,main.center,out);
    auto ok=table(out/"analyzed.txt");
    ok<<s.name<<' '<<s.records<<' '<<main.ok0<<' '<<main.okShift<<' '<<main.logB<<' '<<main.logC<<'\n';
    ok.close();
    cerr<<setprecision(10)<<s.name<<" D="<<main.center.at("D")<<" B="<<main.center.at("B")
        <<" +/- "<<main.j.at(256).se.at("B")<<" G="<<main.center.at("G")
        <<" +/- "<<main.j.at(256).se.at("G")
        <<" central_overlap_ok="<<main.ok0<<" all_fields_overlap_ok="<<main.okShift<<'\n';
}
struct Entry{
    double value=nan("");
    Three se{};
};
const array<int,3> blocks={256,128,512};
struct Reading{
    string tag;
    bool center=false,shifted=false,logB=false,logC=false;
    map<string,Entry> data;
    Three pmCov{};
    explicit Reading(const fs::path&folder){
        auto f=input(folder/"analyzed.txt");int number;
        f>>tag>>number>>center>>shifted>>logB>>logC;
        check(f&&tag==folder.filename().string()&&tags.count(tag),"wrong analysis folder");
        auto summary=input(folder/"summary.tsv");string line;
        getline(summary,line);
        while(getline(summary,line)){
            istringstream row(line);string k,val;
            row>>k>>val;
            Entry e;e.value=stod(val);
            for(double &n:e.se){row>>val;n=stod(val);}
            check(bool(row),"summary record");
            data[k]=e;
        }
        // Obtain paired covariance of H_P and H_M for every block length.
        auto reps=input(folder/"replicas.tsv");getline(reps,line);
        istringstream head(line);string col;
        int ip=-1,im=-1,ncol=0;
        while(head>>col){
            if(col=="P.mean")ip=ncol;
            if(col=="moving.mean")im=ncol;
            ++ncol;
        }
        check(ip>=0&&im>=0,"unknown replica format");
        map<int,vector<pair<double,double>>> raw;
        while(getline(reps,line)){
            istringstream row(line);
            int b;row>>b;
            double p=0,m=0;
            for(int i=1;i<=max(ip,im);i++){
                row>>col;if(i==ip)p=stod(col);if(i==im)m=stod(col);
            }
            check(bool(row),"short replica record");
            raw[b].emplace_back(p,m);
        }
        for(int i=0;i<3;i++){
            const auto &v=raw.at(blocks[i]);int n=int(v.size());
            check(n*blocks[i]==4*number,"wrong replica count");
            double p=0,m=0;
            for(auto&z:v){p+=z.first/n;m+=z.second/n;}
            for(auto&z:v)pmCov[i]+=(z.first-p)*(z.second-m)*(n-1.)/n;
        }
    }
    double v(const string&k)const{return data.at(k).value;}
    double e(const string&k,int i)const{return data.at(k).se[i];}
};
void combine(const fs::path&folder,ostream&out){
    map<string,Reading> d;
    for(auto&[tag,pair]:tags)if(fs::exists(folder/tag/"analyzed.txt"))d.try_emplace(tag,folder/tag);
    out<<setprecision(16)<<"contrast\tvalue\tse256\tse128\tse512\tstatus\n";
    auto linear=[&](string name,string quantity,vector<pair<string,double>> terms,bool shiftNeeded=false,double offset=0.){
        double val=offset;Three vars{};
        bool ok=true,found=true,defined=true;
        for(auto&[tag,w]:terms){
            if(!d.count(tag)){found=false;continue;}
            const Reading &r=d.at(tag);
            ok=ok&&(shiftNeeded?r.shifted:r.center);
            if((quantity=="C"||quantity=="G"||quantity=="TU-TP"||quantity=="G-lo"||quantity=="hi-G")
                &&(!r.logC))defined=false;
            val+=w*r.v(quantity);
            for(int i=0;i<3;i++)vars[i]+=sq(w*r.e(quantity,i));
        }
        out<<name<<'\t';
        if(!found){out<<"NA\tNA\tNA\tNA\tmissing_geometry\n";return;}
        if(!defined||!isfinite(val)||!isfinite(vars[0])){
            out<<"NA\tNA\tNA\tNA\tweak_or_undefined\n";return;
        }
        out<<val;
        for(auto v:vars)out<<'\t'<<sqrt(v);
        out<<'\t'<<(ok?"ok":"insufficient_overlap")<<'\n';
    };
    double span=log(12./8),t=log(10./8)/span;
    linear("B12-B8","B",{{"z4x12",1},{"z4x8",-1}});
    linear("b8_12","B",{{"z4x12",2/span},{"z4x8",-2/span}});
    for(string k:{"B","logC"}){
        linear(k+"_10_prediction",k,{{"z4x8",1-t},{"z4x12",t}});
        linear(k+"_10_residual",k,{{"z4x10",1},{"z4x8",t-1},{"z4x12",-t}});
    }
    for(string k:{"B","C"}){
        linear(k+"_z6-z4_xi6",k,{{"z6x6",1},{"z4x6",-1}});
        linear(k+"_z6-z4_xi4",k,{{"z6x4",1},{"z4x4",-1}});
    }
    for(auto&[tag,row]:d){
        for(string k:{"B","Bsplit","B-Bsplit","M_split_linear","C","logC","Csplit","C-Csplit",
              "split_linear","field_linear","TU-TP","G","G-lo","hi-G","orbit.high-low","orbit.high-low_norm"}){
            if(!row.data.count(k))continue;
            linear(tag+"_"+k,k,{{tag,1}},k=="TU-TP"||k=="field_linear"||k=="G-lo"||k=="hi-G");
        }
    }
    out<<"M_P_cross_12_8\t";
    if(!d.count("z4x12")||!d.count("z4x8")){
        out<<"NA\tNA\tNA\tNA\tmissing_geometry\n";return;
    }
    const auto &a=d.at("z4x12"),&b=d.at("z4x8");
    auto var=[](const Reading&a,const Reading&b,int i){
        double p=b.v("P.mean"),m=b.v("moving.mean");
        return sq(p*a.e("moving.mean",i))+sq(m*a.e("P.mean",i))-2*p*m*a.pmCov[i];
    };
    out<<a.v("moving.mean")*b.v("P.mean")-b.v("moving.mean")*a.v("P.mean");
    for(int i=0;i<3;i++)out<<'\t'<<sqrt(max(0.,var(a,b,i)+var(b,a,i)));
    out<<'\t'<<(a.center&&b.center?"ok":"insufficient_overlap")<<'\n';
}
int main(int argc,char**argv){
    try{
        string cmd=argc>1?argv[1]:"";
        if(cmd=="grid"&&argc==2){
            cout<<setprecision(16)<<"geometry\tband\tmodes\tweight\tnz_fraction\n";
            for(auto&[name,val]:tags)writeGrid(Sample(name),cout);
        }else if(cmd=="validate"&&argc==3)preflight(fs::path(argv[2]));
        else if(cmd=="fit"&&argc==4)analyze(fs::path(argv[2]),fs::path(argv[3]));
        else if(cmd=="combine"&&argc==3)combine(fs::path(argv[2]),cout);
        else throw runtime_error("usage: analyze-extra grid | validate TAGDIR | fit TAGDIR NEW_OUTPUT | combine OUTPUT_ROOT");
    }catch(const exception&e){cerr<<e.what()<<'\n';return 1;}
}
