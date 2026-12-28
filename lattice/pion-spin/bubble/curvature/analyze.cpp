// Independent orbit analysis. Reads complete production trees only.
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

#include "geometry.hpp"
constexpr double pi=3.14159265358979323846;
using Power=array<double,nbins>;
using Results=map<string,double>;
using List=vector<double>;
void check(bool ok,const string& msg){if(!ok)throw runtime_error(msg);}
double quot(double x,double y){return y!=0?x/y:nan("");}
double sq(double x){return x*x;}
bool close(double x,double y){return abs(x-y)<=1e-8*max(1.,abs(y));}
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
struct Row{
    double e=0,s=0,u=0,p=0,base=0;
    Power U{},P{};
};
struct Chain{vector<Row> rows;};
struct Sample{
    string name;
    int z,xi,L,V,records;
    double beta=0,h=0,target,Y,Emean=0,escale=0,maxerr=0,normerr=0;
    Power mom{};
    array<Chain,4> chains;
    explicit Sample(const fs::path&path){
        name=path.filename();
        Geo g{};
        for(auto a:geometries)if(name==a.tag())g=a;
        check(g.z>0,"unknown geometry");
        z=g.z;xi=g.xi;L=g.size();V=int(g.sites());Y=pow(z,4)/4;
        for(int i=0;i<nbins;++i)mom[i]=momentum2(orbit(i,L),g);
        target=1/(1+mom[0]);
        for(int j=0;j<4;j++){
            const auto directory=path/("c"+to_string(j));
            string magic,tag,kind;
            double b0,h0; int burn,saved,chain;uint64_t seed;
            auto pars=input(directory/"parameters.txt");
            auto complete=input(directory/"complete.txt");
            string header,done;
            getline(pars,header);getline(complete,done);
            istringstream reader(header);reader>>magic>>tag>>b0>>h0>>burn>>saved>>seed>>chain>>kind;
            check(reader&&header==done&&magic=="curvature-v1"&&tag==name&&seed==g.seed(j,0)
               &&chain==j&&kind=="production"&&burn==g.burn&&b0>0&&h0>0
               &&(saved==g.records||saved==g.records/2),"production metadata");
            int total,count;double burnsec,savesec;
            complete>>total>>count>>burnsec>>savesec;
            check(complete&&total==burn+saved&&count==saved&&burnsec>0&&savesec>0,"completion record");
            if(j==0){beta=b0;h=h0;records=saved;}
            check(b0==beta&&h0==h&&records==saved,"chains disagree");
            if(z==4)check(beta==g.beta&&h==g.h,"unexpected production action");
            auto bins=input(directory/"bins.tsv");
            getline(bins,header);
            for(int i=0;i<nbins;++i){
                string id;double m;int n;Index q;
                bins>>id>>n>>m;
                for(int&k:q)bins>>k;
                check(bins&&id==labels[i]&&q==orbit(i,L)&&n==countOrbit(q,L)&&close(m,mom[i]),"orbit metadata");
            }
            auto low=input(directory/"rows.tsv"),high=input(directory/"modes.tsv");
            getline(low,header);check(header.find("i\tenergy\tradius\tU1\tP1")==0,"low header");
            getline(high,header);
            ostringstream modes;modes<<"i";
            for(auto id:labels)modes<<"\tU_"<<id<<"\tP_"<<id;
            modes<<"\tall_U\tall_P\tgrad_U\tgrad_P\tcontrol";
            check(header==modes.str(),"orbit columns");
            chains[j].rows.resize(records);
            for(int i=0;i<records;i++){
                Row&r=chains[j].rows[i];
                int idx,steps,fft;
                double u[3],p[3],q0,qe,sigma,nerr;
                low>>idx>>r.e>>r.s;
                for(int l=0;l<3;l++)low>>u[l]>>p[l];
                low>>q0>>qe>>sigma>>nerr>>steps;
                check(low&&idx==i+1&&r.s>0&&r.s<=V*(1+1e-8)&&abs(sigma)<=r.s*(1+1e-8)
                      &&abs(r.e)<=4*V*(1+1e-8)&&nerr>=0&&nerr<1e-8&&steps>=1&&steps<=xi,"event metadata");
                r.u=u[0];r.p=p[0];r.base=angular(h*r.s).logW;
                normerr=max(normerr,nerr);Emean+=r.e;
                high>>fft;
                for(int l=0;l<nbins;l++){
                    high>>r.U[l]>>r.P[l];
                    check(high&&r.P[l]>=0&&r.U[l]*(1+1e-10)>=r.P[l],"projection range");
                    if(l<3)check(close(r.U[l],u[l])&&close(r.P[l],p[l]),"axial control");
                }
                double allU,allP,gradU,gradP,err,vv=double(V)*V;
                high>>allU>>allP>>gradU>>gradP>>err;
                check(high&&fft==idx&&err>=0&&err<1e-8&&close(allU,vv)&&close(allP,q0*vv)
                      &&close(gradU,(1-r.e/(4.*V))*vv)&&close(gradP,(q0-qe)*vv),"Parseval control");
                maxerr=max(maxerr,err);
            }
            for(auto *f:{&low,&high,&bins}){*f>>ws;check(f->eof(),"trailing rows");}
        }
        Emean/=4*records;
        for(auto&c:chains)for(auto&r:c.rows){r.e-=Emean;escale+=r.e*r.e;}
        escale=sqrt(escale/(4*records));check(escale>0,"no energy variance");
        for(auto&c:chains)for(auto&r:c.rows)r.e/=escale;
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
    for(int i=0;i<=16;++i){
        auto m=transfer(s,sel,v);
        double a=s.Y-m.y,b=s.Y*s.target-m.f;
        if(max(abs(a),abs(b))<1e-9)return v;
        if(i==16)break;
        double det=m.by*m.uf-m.uy*m.bf;
        check(isfinite(det)&&abs(det)>1e-10,"singular matching");
        double db=(a*m.uf-b*m.uy)/det,du=(m.by*b-m.bf*a)/det;
        double scale=max({1.,abs(db),10*abs(du)});
        v.db+=db/scale;v.logh+=du/scale;
    }
    throw runtime_error("matching failed: "+s.name);
}
struct Reading{
    double w,y,x2;
    Power T{},L{};
};
Reading event(const Sample&s,const Row&r,Fit v){
    double h=s.h*exp(v.logh),x=h*r.s;
    auto a=angular(x);double alpha=a.y/(x*x);
    Reading m{exp(v.db*r.e+a.logW-r.base-s.Y*v.logh),a.y,x*x};
    for(int k=0;k<nbins;k++){
        m.L[k]=r.P[k]+alpha*(r.U[k]-4*r.P[k]);
        m.T[k]=(r.U[k]-m.L[k])/3;
    }
    return m;
}
Results calculate(const Sample&s,Select sel,Fit v){
    Results out;
    double h=s.h*exp(v.logh),beta=s.beta+v.db/s.escale;
    check(h>0&&beta>0,"fit outside physical domain");
    double W=0,WW=0,peak=0,y=0,x2=0;
    int n=0;
    Power A{},B{},F{},G{},a{};
    for(int j=0;j<4;j++)for(int i=0;i<s.records;i++){
        if(!sel.use(s,j,i))continue;
        auto m=event(s,s.chains[j].rows[i],v);
        W+=m.w;WW+=sq(m.w);peak=max(peak,m.w);++n;
        y+=m.y*m.w;x2+=m.x2*m.w;
        for(int k=0;k<nbins;k++){
            A[k]+=m.w*m.T[k];B[k]+=m.w*m.L[k];
        }
    }
    y/=W;x2/=W;
    const auto&x=s.mom;
    for(int k=0;k<nbins;k++){
        A[k]*=sq(h)/(y*W);B[k]*=sq(h)/(y*W);
        check(A[k]>0&&B[k]>0,"nonpositive orbit");
        F[k]=1/A[k];G[k]=1/B[k];a[k]=(F[k]-1)/x[k];
        string id=labels[k];
        out["A."+id]=A[k];out["B."+id]=B[k];out["a."+id]=a[k];
        out["G-F."+id]=G[k]-F[k];
    }
    double D=4+y-x2/y,K=D/(1-D);
    out["D"]=D;out["K"]=K;out["R"]=1-D;out["g4"]=12*D;
    out["beta"]=beta;out["h"]=h;out["Y"]=y;out["M"]=y/(h*s.V);out["chi"]=y/(sq(h)*s.V);
    out["Kish"]=sq(W)/(n*WW);out["MaxWeight"]=peak/W;
    out["residual"]=max(abs(y-s.Y),abs(y*A[0]-s.Y*s.target));
    int j=s.z/2-1,r=5+s.z/4;
    check(x[j-1]<x[j]&&x[j]<x[r]&&x[r]<x[j+1],"unstable radial bracket");
    out["Cpi"]=1-a[j];out["epi"]=A[j]-1/(1+x[j]);out["Dpi"]=1-a[r];
    out["C2"]=1-a[1];out["D1"]=1-a[6];
    out["anisotropy"]=a[r]-a[j];
    double upper=a[j]+(x[r]-x[j])*(a[j+1]-a[j])/(x[j+1]-x[j]);
    double lower=a[j]+(x[r]-x[j])*(a[j]-a[j-1])/(x[j]-x[j-1]);
    out["above"]=a[r]-upper;out["below"]=lower-a[r];
    double p=pow(1-x[0]/x[5],4);
    out["HA"]=K*p-F[6]+1+(F[5]-1)*(1-p);
    out["HB"]=K*p-F[6]+1+(G[5]-1)*(1-p);
    double t0=1+A[10],t1=A[8]+A[11],t2=A[9]+A[12];
    out["pair_chord"]=(1/t1-1/t0)/x[1]-(1/t2-1/t0)/x[3];
    for(int l=0;l<2;l++)out["splitB"+to_string(l+1)]=B[l+8]+B[l+11]-B[2*l+1]-B[l+13];
    for(const auto &[id,val]:out)check(isfinite(val),"nonfinite "+id);
    return out;
}
const vector<string> focus={"beta","h","M","chi","Y","D","R","K","g4","Cpi","epi","Dpi","C2","D1",
   "anisotropy","above","below","HA","HB","pair_chord","splitB1","splitB2","Kish","MaxWeight","residual"};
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
    for(int j=0;j<4;++j){
        map<string,List> series;
        const auto&chain=s.chains[j];
        int axis=s.z/2-1,diag=5+s.z/4;
        for(auto&r:chain.rows){
            auto m=event(s,r,v);
            series["energy"].push_back(r.e*s.escale+s.Emean);
            series["radius"].push_back(r.s);
            auto influence=[&](int k){
                double a=all.at("A."+string(labels[k]));
                return m.w*(m.T[k]*sq(all.at("h"))-m.y*a)/(all.at("Y")*sq(a)*s.mom[k]);
            };
            series["Cpi-fixed"].push_back(influence(axis));
            series["anisotropy-fixed"].push_back(influence(axis)-influence(diag));
            series["D-fixed"].push_back(m.w*((1+(4+all.at("Y")-all.at("D"))/all.at("Y"))*
                (m.y-all.at("Y"))-(m.x2-all.at("Y")*(4+all.at("Y")-all.at("D")))/all.at("Y")));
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
        <<" Cpi="<<all.at("Cpi")<<" D="<<all.at("D")<<" above="<<all.at("above")<<'\n';
    auto raw=table(path/"info.tsv");
    raw<<"geometry\tz\txi\tL\tbeta0\th0\trows\tmax_fft_error\tmax_norm_error\n"
       <<s.name<<'\t'<<s.z<<'\t'<<s.xi<<'\t'<<s.L<<'\t'<<s.beta<<'\t'<<s.h<<'\t'
       <<4*s.records<<'\t'<<s.maxerr<<'\t'<<s.normerr<<'\n';
    auto reps=table(path/"replicas.tsv");
    reps<<"block\tdropped_chain\tdropped_block";
    for(const auto&[key,val]:all)reps<<'\t'<<key;
    reps<<'\n';
    map<int,Jack> jk;
    for(int block:{256,128,512}){
        jk.emplace(block,jackknife(s,v,block,{},&reps));
        cerr<<s.name<<" block "<<block<<" replicates="<<jk.at(block).reps.size()
            <<" C_se="<<jk.at(block).se.at("Cpi")<<'\n';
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
    auto gates=table(path/"gates.tsv");
    gates<<"gate\tvalue\tthreshold\tpass\n";
    for(string id:{"Kish","MaxWeight"}){
        double threshold=id=="Kish"?.50:.02;
        gates<<id<<'\t'<<all.at(id)<<'\t'<<threshold<<'\t'<<(id=="Kish"?all.at(id)>=threshold:all.at(id)<=threshold)<<'\n';
    }
    for(auto&[id,val]:all)if(id=="R"||id.find("A.")==0||id.find("B.")==0){
        double threshold=3*main.se.at(id);
        gates<<id<<'\t'<<val<<'\t'<<threshold<<'\t'<<(val>threshold)<<'\n';
    }
    for(auto&[block,rep]:jk){
        double err=0;
        for(auto&t:rep.reps)err=max(err,t.at("residual"));
        gates<<"residual"<<block<<'\t'<<err<<"\t1e-9\t"<<(err<1e-9)<<'\n';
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
}
int main(int argc,char**argv){
    try{
        check(argc==4,"usage: analyze fit INPUT_GEOMETRY OUTDIR  |  analyze compare FIRST_OUTDIR SECOND_OUTDIR");
        if(string(argv[1])=="fit")analyze(argv[2],argv[3]);
        else if(string(argv[1])=="compare")compare(argv[2],argv[3],cout);
        else throw runtime_error("unknown command");
    }catch(const exception&e){cerr<<e.what()<<'\n';return 1;}
}
