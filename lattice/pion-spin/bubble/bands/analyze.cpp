// Standalone matched-shell analysis. See ANALYSIS.md. No sampler linkage.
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
struct Bands{Power r{};double grad=0;};
struct Chain{vector<Row> rows;vector<Bands> fft;long long seed=0;};
struct Bin{vector<int> members;double w=0;int count=0;};
struct SplitMode{double m,y2;bool upper;};
struct Sample{
    string name;
    int z=0,xi=0,L=0,records=0,burn=0;
    double beta=0,h=0,V=0,Y=0,target=0,escale=0,S=1,Se=0,maxerr=0,normerr=0;
    array<Chain,4> chains;
    array<int,N> counts{};
    Power masses{};
    vector<SplitMode> modes;
    map<string,Bin> bins;
    void grid(){
        // Enumerate the unsigned half of each axis independently, restoring all signs.
        // Generate the same masks independently of the sampler's r2c packing.
        int n=L/2+1;
        List ell(n);
        for(int k=0;k<n;++k)ell[k]=sq(2*sin(pi*k/L));
        auto ge=[](double x,double edge){return x>=edge || abs(x-edge)<=1.e-12;};
        for(int idx=1;idx<n*n*n*n;++idx){
            int copies=1,axes=0,q=idx;
            double m2=0;
            for(int j=0;j<4;++j){
                int k=q%n;q/=n;m2+=ell[k];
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
            if(upper||p==2){
                check(!(upper&&p==2),"primary bands overlap");
                modes.push_back({double(copies),y*y,upper});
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
            Bands band;double U[2]{},P[2]{};
            for(int j=0;j<N;++j){
                double a,b;high>>a>>b;
                check(high&&b>=0&&a>=b*(1-1.e-12)&&(counts[j]>0||a==0),"invalid Fourier power");
                band.r[j]=(a-4*b)/(3*V);
                if(j%G!=16){int k=(j%G)/8;U[k]+=a;P[k]+=b;}
            }
            double tu,tp,gu,gp,ctrl;
            high>>tu>>tp>>gu>>gp>>ctrl;
            check(high&&ctrl>=0&&ctrl<1.e-8&&close(tu,V*V)&&close(tp,V*V*r.q0)
                  &&close(gu,V*V*(1-r.e/(4*V)))&&close(gp,V*V*(r.q0-r.qe)),"FFT control");
            for(int k=0;k<2;++k)check(close(U[k]+r.s*r.s,tu)&&close(P[k]+r.s*r.s,tp),"partition");
            band.grad=(gu-4*gp)/(3*V);maxerr=max(maxerr,ctrl);
            chain.fft.push_back(band);
        }
        cheap>>ws;high>>ws;check(cheap.eof()&&high.eof(),"unexpected extra records");
    }
    explicit Sample(const fs::path&path){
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
    pair<double,double> split(double D)const{
        double lo=0,hi=0;
        for(auto &v:modes){
            double w=v.m*D/((1+v.y2)*(1+(1-D)*v.y2));
            if(v.upper)hi+=w;else lo+=w;
        }
        return {lo/bins.at("P").w,hi/bins.at("U").w};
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
    Power modes{};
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
        for(int k=0;k<N;++k)m.modes[k]+=w*a.c*band.r[k];
    }
    check(m.rows>0&&m.nfft>0&&m.W>0&&m.wfft>0&&isfinite(m.WW),"empty or nonfinite weights");
    m.y/=m.W;m.x2/=m.W;m.q0/=m.W;m.qe/=m.W;
    m.Yfft/=m.wfft;m.Xfft/=m.wfft;m.Q0/=m.wfft;m.Qe/=m.wfft;m.grad/=m.wfft;
    for(auto&v0:m.modes)v0/=m.wfft;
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
    auto [p0,u0]=s.split(D);
    out["C"]=quot(out.at("U.mean"),out.at("P.mean"));
    out["Csplit"]=quot(u0,p0);out["C-Csplit"]=out["C"]-out["Csplit"];
    out["split_linear"]=out["U.mean"]-out["Csplit"]*out["P.mean"];
    out["TU-TP"]=out["U.T"]-out["P.T"];
    out["field_linear"]=out["U.slope"]*out["P.R"]-out["P.slope"]*out["U.R"];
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
void analyze(const fs::path&in,const fs::path&path){
    Sample s(in);
    fs::create_directories(path);
    auto v=fit(s,{},{});auto all=calculate(s,{},v);
    cerr<<"matched "<<s.name<<" beta="<<setprecision(11)<<all.at("beta")<<" h="<<all.at("h")
        <<" C="<<all.at("C")<<" D="<<all.at("D")<<" TU-TP="<<all.at("TU-TP")<<'\n';
    auto raw=table(path/"info.tsv");
    raw<<"geometry\tz\txi\tL\tbeta0\th0\trows\tfftrows\tS\tSe\tmax_fft_error\tmax_norm_error\n"
       <<s.name<<'\t'<<s.z<<'\t'<<s.xi<<'\t'<<s.L<<'\t'<<s.beta<<'\t'<<s.h<<'\t'
       <<4*s.records<<'\t'<<s.records<<'\t'<<s.S<<'\t'<<s.Se<<'\t'<<s.maxerr<<'\t'<<s.normerr<<'\n';
    auto reps=table(path/"replicas.tsv");
    reps<<"block\tdropped_chain\tdropped_block";
    for(const auto&[key,val]:all)reps<<'\t'<<key;
    reps<<'\n';
    map<int,Jack> jk;
    for(int block:{256,128,512}){
        jk.emplace(block,jackknife(s,v,block,{},&reps));
        cerr<<s.name<<" block "<<block<<" replicates="<<jk.at(block).reps.size()
            <<" C_se="<<jk.at(block).se.at("C")<<'\n';
    }
    auto&main=jk.at(256);
    auto summary=table(path/"summary.tsv");
    summary<<"quantity\tvalue\tse256\tse128\tse512\tbias256\n";
    for(const auto&[key,val]:all)
        summary<<key<<'\t'<<val<<'\t'<<main.se.at(key)<<'\t'<<jk.at(128).se.at(key)
               <<'\t'<<jk.at(512).se.at(key)<<'\t'<<(key.find("MaxWeight")==0?nan(""):main.bias.at(key))<<'\n';
    auto mat=table(path/"covariance.tsv");
    mat<<"quantity1\tquantity2\tcovariance256\tcorrelation256\n";
    for(auto&a:focus)for(auto&b:focus){
        double cov=covariance(main,a,b);
        mat<<a<<'\t'<<b<<'\t'<<cov<<'\t'<<quot(cov,main.se.at(a)*main.se.at(b))<<'\n';
    }
    auto shells=table(path/"shells.tsv");
    const vector<string> values{"Rminus","R","Rplus","J","T","fraction"};
    shells<<"band\tcount\tSband\tbubble_fraction";
    for(auto&name:values)shells<<'\t'<<name<<'\t'<<name<<"_se";
    shells<<"\tR_flag\n";
    for(auto&[id,b]:s.bins){
        shells<<id<<'\t'<<b.count<<'\t'<<b.w<<'\t'<<b.w/(s.S-1);
        for(auto&name:values){
            string key=id+"."+name;
            if(b.count)shells<<'\t'<<all.at(key)<<'\t'<<main.se.at(key);
            else shells<<"\tNA\tNA";
        }
        shells<<'\t'<<(!b.count?"empty":all.at(id+".R")>3*main.se.at(id+".R")?"positive_3se":"weak_or_negative")<<'\n';
    }
    auto split=table(path/"splits.tsv");
    split<<"split\tquantity\tfirst\tsecond\tfirst_se\tsecond_se\tdifference\tdifference_se\n";
    for(int k=0;k<2;k++){
        Select a{},b{};
        if(k){a.half=0;b.half=1;}else{a.parity=0;b.parity=1;}
        check(s.records%512==0,"split analysis requires chain lengths divisible by 512");
        auto av=fit(s,a,v),bv=fit(s,b,v);
        auto aa=calculate(s,a,av),bb=calculate(s,b,bv);
        auto ja=jackknife(s,av,256,a,nullptr),jb=jackknife(s,bv,256,b,nullptr);
        for(const auto&id:focus)split<<(k?"early_late":"haar_aligned")<<'\t'<<id<<'\t'<<aa.at(id)<<'\t'<<bb.at(id)
            <<'\t'<<ja.se.at(id)<<'\t'<<jb.se.at(id)<<'\t'<<aa.at(id)-bb.at(id)<<'\t'
            <<hypot(ja.se.at(id),jb.se.at(id))<<'\n';
    }
    auto samples=table(path/"subsets.tsv");
    samples<<"subset\tquantity\tvalue\n";
    for(int j=-1;j<4;++j){
        Select a{};a.chain=j;
        auto vals=calculate(s,a,j<0?Fit{}:fit(s,a,v));
        for(auto&id:focus)samples<<(j<0?"sampling_action":"c"+to_string(j))<<'\t'<<id<<'\t'<<vals.at(id)<<'\n';
    }
    autocorrelation(s,v,all,path);
}
struct View{
    Results val,se,cov;
    explicit View(fs::path p){
        auto f=input(p/"summary.tsv"),g=input(p/"covariance.tsv");string line;
        getline(f,line);
        while(getline(f,line)){
            istringstream row(line);string k;
            row>>k;
            if(find(focus.begin(),focus.end(),k)==focus.end())continue;
            row>>val[k]>>se[k];check(bool(row),"nonfinite primary estimate "+k);
        }
        getline(g,line);
        while(getline(g,line)){istringstream row(line);string a,b;double c;row>>a>>b>>c;if(row)cov[a+" "+b]=c;}
    }
};
void compare(const fs::path&first,const fs::path&second,ostream&out){
    View a(first),b(second);
    out<<setprecision(16)<<"quantity\tfirst\tsecond\tdiff\tindependent_se256\n";
    for(auto&k:focus)
        out<<k<<'\t'<<a.val.at(k)<<'\t'<<b.val.at(k)<<'\t'<<a.val.at(k)-b.val.at(k)
           <<'\t'<<hypot(a.se.at(k),b.se.at(k))<<'\n';
    // Difference without dividing by the P readings, including U-P covariance.
    auto var=[](const View&a,const View&b){
        double pb=b.val.at("P.mean"),ub=b.val.at("U.mean");
        return sq(pb*a.se.at("U.mean"))+sq(ub*a.se.at("P.mean"))-2*pb*ub*a.cov.at("U.mean P.mean");
    };
    double left=a.val.at("U.mean")*b.val.at("P.mean"),right=b.val.at("U.mean")*a.val.at("P.mean");
    out<<"C_cross_product\t"<<left<<'\t'<<right<<'\t'<<left-right<<'\t'<<sqrt(var(a,b)+var(b,a))<<'\n';
}
int main(int argc,char**argv){
    try{
        check(argc==4,"usage: analyze fit INPUT_GEOMETRY OUTDIR  |  analyze compare FIRST_OUTDIR SECOND_OUTDIR");
        if(string(argv[1])=="fit")analyze(argv[2],argv[3]);
        else if(string(argv[1])=="compare")compare(argv[2],argv[3],cout);
        else throw runtime_error("unknown command");
    }catch(const exception&e){cerr<<e.what()<<'\n';return 1;}
}
