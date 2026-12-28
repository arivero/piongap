// Excluded pilot calibration. Included only by extension.cpp after sampler declarations.
// Read only the first matching statistics. No shell values or susceptibilities
// other than the two target moments can affect a decision.
namespace pilotfit {
struct Ang { double logW,y; };
Ang angle(double x){
    if(!(x>0&&isfinite(x)))throw domain_error("Bessel argument");
    if(x<30){
        double i1=cyl_bessel_i(1.,x);
        return {log(i1/x),x*cyl_bessel_i(2.,x)/i1};
    }
    auto scaled=[x](int n){
        double term=1,sum=1;
        for(int j=1;j<=14;++j){term*=((2*j-1)*(2*j-1)-4*n*n)/(8.*j*x);sum+=term;}
        return sum;
    };
    double i1=scaled(1);
    return {x+log(i1)-.5*log(2*PI)-1.5*log(x),x*scaled(2)/i1};
}
struct Row{double e,s,u,p,base;int chain,index;};
using Rows=vector<Row>;
Rows readPilot(const fs::path&path,const Geo&g){
    Rows rows;
    for(int j=0;j<4;++j){
        ifstream file(path/("c"+to_string(j))/"rows.tsv");
        string line;getline(file,line);
        require(line.find("i\tenergy\tradius\tU1\tP1\t")==0,"pilot row header");
        for(int i=1;i<=g.records;++i){
            getline(file,line);
            istringstream in(line);
            int k;Row r{};
            in>>k>>r.e>>r.s>>r.u>>r.p;
            require(in && i==k && isfinite(r.e) && r.s>0 && r.u>=r.p && r.p>=0,"pilot record");
            r.chain=j;r.index=i-1;r.base=angle(g.h*r.s).logW;rows.push_back(r);
        }
        file>>ws;require(file.eof(),"unexpected extra pilot records");
    }
    return rows;
}
struct Reading {
    double y=0,f=0,by=0,uy=0,bf=0,uf=0,kish=0,maxweight=0;
};
struct Point{
    double b=0,u=0;
    Reading r{};
    double residual=numeric_limits<double>::infinity();
};
struct Fit {
    Point last{};
    double beta=0,h=0,sd=0;
    int steps=0;
    bool valid=false,converged=false;
    bool accept()const{
        return converged && beta>0 && h>0 && last.r.kish>=.60 && last.r.maxweight<.02;
    }
};
class Model{
    Rows data;
    const Geo g;
    double sd=0;
    const double Y,F;
public:
    Model(const Rows&all,Geo config,int chain=-1,int drop=-1):g(config),Y(pow(g.z,4)/4),F(Y/(1+pow(2*g.xi*sin(PI/g.size()),2))){
        double em=0.;
        for(auto&r:all){
            if((chain>=0&&r.chain!=chain) || (r.chain*4+r.index/128)==drop)continue;
            data.push_back(r);em+=r.e;
        }
        require(!data.empty(),"empty matching sample");
        em/=data.size();
        for(auto&r:data){r.e-=em;sd+=r.e*r.e;}
        sd=sqrt(sd/data.size());
        if(sd>0)for(auto&r:data)r.e/=sd;
    }
    bool evaluate(Point&pt)const{
        const double h=g.h*exp(pt.u);
        if(!isfinite(h)||h<=0||!isfinite(pt.b)||!(sd>0))return false;
        struct Work{double logw,energy,y,dy,f,df;};
        vector<Work> evals;
        evals.reserve(data.size());
        double maxw=-numeric_limits<double>::infinity();
        for(auto&r:data){
            const double x=h*r.s,x2=x*x;
            auto a=angle(x);
            const double y=a.y,dy=x2-2*y-y*y,alpha=y/x2,da=(dy-2*y)/x2;
            const double f=h*h*((r.u-r.p)-alpha*(r.u-4*r.p))/3,df=2*f-h*h*da*(r.u-4*r.p)/3;
            const double logw=pt.b*r.e+a.logW-r.base;
            maxw=max(maxw,logw);evals.push_back({logw,r.e,y,dy,f,df});
        }
        Reading m;
        double W=0,WW=0,E=0;
        for(auto&r:evals){
            double w=exp(r.logw-maxw);
            W+=w;WW+=w*w;E+=w*r.energy;
            m.y+=w*r.y;m.by+=w*r.energy*r.y;m.uy+=w*(r.dy+r.y*r.y);
            m.f+=w*r.f;m.bf+=w*r.energy*r.f;m.uf+=w*(r.df+r.y*r.f);
        }
        m.kish=W*W/(data.size()*WW);m.maxweight=1/W;
        m.y/=W;m.f/=W;m.by=(m.by-m.y*E)/W;m.bf=(m.bf-m.f*E)/W;
        m.uy=m.uy/W-m.y*m.y;m.uf=m.uf/W-m.y*m.f;
        for(double q:{m.y,m.f,m.by,m.uy,m.bf,m.uf,m.kish,m.maxweight})if(!isfinite(q))return false;
        pt.r=m;
        pt.residual=max(abs(Y-m.y),abs(F-m.f));
        return true;
    }
    Fit fit()const{
        Fit fit;
        Point p;
        for(int i=0;i<=16;++i){
            if(!evaluate(p))break;
            fit={p,g.beta+p.b/sd,g.h*exp(p.u),sd,i,true,p.residual<1.e-9};
            if(fit.converged||i==16)break;
            auto m=p.r;
            double a=Y-m.y,b=F-m.f,det=m.by*m.uf-m.uy*m.bf;
            if(!isfinite(det)||det==0)break;
            double db=(a*m.uf-b*m.uy)/det,du=(m.by*b-m.bf*a)/det;
            if(!isfinite(db)||!isfinite(du))break;
            double damp=max({1.,abs(db),10*abs(du)});
            p.b+=db/damp;p.u+=du/damp;
        }
        return fit;
    }
    bool retry(const Fit&fit,Geo&next,ostream&log)const{
        if(!fit.valid||!(sd>0))return false;
        for(int k=0;k<=12;++k){
            Point p{ldexp(fit.last.b,-k),ldexp(fit.last.u,-k)};
            if(!evaluate(p))continue;
            double beta=g.beta+p.b/sd,h=g.h*exp(p.u);
            log<<"# retry_halvings="<<k<<" beta="<<beta<<" h="<<h<<" kish="<<p.r.kish<<'\n';
            if(p.r.kish>=.60&&beta>0&&h>0&&(g.beta!=beta||g.h!=h)){
                next.beta=beta;next.h=h;
                return true;
            }
        }
        return false;
    }
};
struct Recommendation {
    string action="unresolved";
    Geo next;
    string details;
};
Recommendation assess(const fs::path&path,const Geo&g,int stageNo){
    auto rows=readPilot(path,g);
    Model full(rows,g);
    Fit center=full.fit();
    ostringstream log;
    log<<setprecision(17)<<"# "<<g.tag()<<" excluded pilot "<<stageNo
       <<" beta0="<<g.beta<<" h0="<<g.h<<" rows="<<rows.size()<<'\n'
       <<"subset\tconverged\titerations\tbeta\th\tY\tF\tmax_residual\tKish_fraction\tpeak_weight\tenergy_sd\n";
    auto report=[&](const string&name,const Fit&f){
        log<<name<<'\t'<<f.converged<<'\t'<<f.steps<<'\t'<<f.beta<<'\t'<<f.h
           <<'\t'<<f.last.r.y<<'\t'<<f.last.r.f<<'\t'<<f.last.residual<<'\t'<<f.last.r.kish
           <<'\t'<<f.last.r.maxweight<<'\t'<<f.sd<<'\n';
    };
    report("all",center);
    for(int j=0;j<4;++j)report("c"+to_string(j),Model(rows,g,j).fit());
    vector<pair<double,double>> fits;
    double b=0,h=0;
    for(int j=0;j<16;++j){
        auto f=Model(rows,g,-1,j).fit();
        report("delete"+to_string(j),f);
        if(f.converged){
            fits.emplace_back(f.beta,f.h);
            b+=f.beta/16;h+=f.h/16;
        }
    }
    if(fits.size()==16){
        double bb=0,hh=0,bh=0;
        for(auto q:fits){
            bb+=(q.first-b)*(q.first-b);hh+=(q.second-h)*(q.second-h);
            bh+=(q.first-b)*(q.second-h);
        }
        log<<"# se128_beta="<<sqrt(15*bb/16)<<" se128_h="<<sqrt(15*hh/16)<<" cov128="<<15*bh/16<<'\n';
    }else log<<"# unavailable jackknife, converged deletions="<<fits.size()<<"/16\n";
    Recommendation choice{"unresolved",g,{}};
    if(center.accept()){
        choice.action="accept";choice.next.beta=center.beta;choice.next.h=center.h;
    }else if(stageNo==1 && full.retry(center,choice.next,log))choice.action="retry";
    log<<"# decision="<<choice.action<<" beta="<<choice.next.beta<<" h="<<choice.next.h<<'\n';
    choice.details=log.str();
    return choice;
}
} // namespace pilotfit
