// Fixed-action two-field check. Run from piongap/lattice/pion-spin.
// g++ -O3 -std=c++17 bubble/compare_fields.cpp -o /tmp/compare_fields
// /tmp/compare_fields > /tmp/compare_fields.tsv
#include <array>
#include <vector>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <cstdio>
#include <string>
using namespace std;

struct Geometry { int xi,n; bool fine; double beta0,h0; };
constexpr Geometry jobs[]={
 {2,8192,false,0.6094927472970196,0.049492295525987495},
 {3,4096,false,0.6055859803987353,0.014630580095772007},
 {4,2048,false,0.6057442176517295,0.006178234781846201},
 {4,12288,true,0.6057442176517295,0.006178234781846201},
 {6,8192,true,0.6067077349434046,0.001823748281785676},
 {8,6144,true,0.6072671801555211,0.0007697451426758358}
};
// beta0,h0 are volume-results.json measurements.D4Z4X{xi}.central[:2] used by both samplers.
constexpr double shift=0.1;
constexpr double pi=3.14159265358979323846;
struct Moment { double logw, y; };
bool exact=false;
Moment angular(double x){
 if (!(x>0 && x<700)) throw runtime_error("radius outside archive range");
 if(exact || x<30){
   double I1=cyl_bessel_i(1.,x);
   return {log(I1/x),x*cyl_bessel_i(2.,x)/I1};
 }
 // Fixed order expansion of exp(-x) sqrt(2 pi x) I_n(x) for repeated evaluations.
 auto scaled=[x](int n){
   double term=1, sum=1;
   for(int j=1;j<=14;++j){term *= ((2*j-1)*(2*j-1)-4*n*n)/(8.*j*x);sum+=term;}
   return sum;
 };
 double b=scaled(1);
 return {x+log(b)-0.5*log(2*pi)-1.5*log(x),x*scaled(2)/b};
}
struct Row{double e,s,f,p,base; int chain,index;};
struct Sample{
 Geometry g;
 vector<Row> data;
 double esd;
 Sample(Geometry g):g(g){
   string path=g.fine?"bubble/refinement/refinement.npz":"bubble/contact.npz";
   FILE* f=popen(("unzip -p "+path+" x"+to_string(g.xi)+".npy").c_str(),"r");
   unsigned char start[10];
   if(!f || fread(start,1,10,f)!=10 || memcmp(start,"\x93NUMPY\1\0",8)) throw runtime_error("NPY v1.0 required");
   string h(start[8]+256*start[9],0);
   if(fread(h.data(),1,h.size(),f)!=h.size() || h.find("'<f8'")==string::npos) throw runtime_error("little-endian float64 required");
   const int count=4*g.n-(g.xi==8?256:0), width=g.fine?10:6;
   const string shape=g.fine?"("+to_string(count)+", 10)":"(4, "+to_string(g.n)+", 6)";
   bool fortran=h.find("'fortran_order': True")!=string::npos;
   if(h.find(shape)==string::npos || (!g.fine && fortran)) throw runtime_error("unexpected NPY shape");
   vector<double> buf(count*width);
   if(fread(buf.data(),sizeof(double),buf.size(),f)!=buf.size() || fgetc(f)!=EOF || pclose(f)) throw runtime_error("NPY read error");
   double em=0,ev=0;
   for(int i=0;i<count;++i){
     auto col=[&](int j){return buf[fortran?j*count+i:i*width+j];};
     data.push_back({col(0),col(1),col(2),col(3),angular(g.h0*col(1)).logw,i/g.n,i%g.n});
     em+=col(0);
   }
   em/=count;
   for(auto &r:data){r.e-=em;ev+=r.e*r.e;}
   esd=sqrt(ev/count);
   for(auto &r:data) r.e/=esd;
 }
 int length(int i)const{return g.n-((i==3&&g.xi==8)?256:0);}
};
struct Choose{
 int block=1, dropped=-1, start=-1;
 bool keep(const Sample &s,const Row&r)const{
   if(start>=0 && r.chain%2!=start)return false;
   if(r.index>=s.length(r.chain)/block*block)return false;
   return (r.chain*s.g.n+r.index)/block!=dropped;
 }
};
struct Fit{double b=0,u=0;};
struct Mean{double Y,Y2,F,ess,by,uy,bf,uf;int N;};
Mean eval(const Sample&s,Choose keep,Fit fit){
 const double h=s.g.h0*exp(fit.u),hh=h*h;
 double W=0,WW=0,Y=0,Y2=0,F=0,E=0,EY=0,EF=0,UY=0,UF=0;int N=0;
 for(auto&r:s.data){
   if(!keep.keep(s,r))continue;
   ++N;
   double x=h*r.s,x2=x*x;
   auto ang=angular(x);
   double w=exp(fit.b*r.e+ang.logw-r.base), y=ang.y;
   double dy=x2-2*y-y*y, a=y/x2, da=(dy-2*y)/x2;
   double f=hh/3*((r.f-r.p)-a*(r.f-4*r.p)), df=2*f-hh/3*da*(r.f-4*r.p);
   W+=w;WW+=w*w;Y+=w*y;Y2+=w*x2;F+=w*f;E+=w*r.e;
   EY+=w*r.e*y;EF+=w*r.e*f;UY+=w*(dy+y*y);UF+=w*(df+y*f);
 }
 Y/=W;Y2/=W;F/=W; E/=W;
 return {Y,Y2,F,W*W/WW,EY/W-E*Y,UY/W-Y*Y,EF/W-E*F,UF/W-Y*F,N};
}
Fit match(const Sample&s,Choose keep,Fit v){
 const double p=2*s.g.xi*sin(pi/(4*s.g.xi)), target=64/(1+p*p);
 for(int j=0;j<12;++j){
   Mean m=eval(s,keep,v);
   double a=64-m.Y,b=target-m.F;
   if(max(abs(a),abs(b))<2.e-10) return v;
   double det=m.by*m.uf-m.uy*m.bf;
   v.b+=(a*m.uf-b*m.uy)/det;
   v.u+=(b*m.by-a*m.bf)/det;
 }
 throw runtime_error("no convergence");
}
const vector<string> names={"beta","h","Y","Mminus","M","Mplus","KishMinus","Kish0","KishPlus",
 "rminus","rplus","T","T2","D","lower","upper","D-low","up-D","naiveLow","naiveUp","oneLow","oneUp","thirdFit","thirdLow","thirdHigh"};
using Result=vector<double>;
Result estimate(const Sample&s,Choose k,Fit v){
 const double a=shift,h=s.g.h0*exp(v.u),V=pow(4.*s.g.xi,4);
 auto m=eval(s,k,v),l=eval(s,k,{v.b,v.u+log1p(-a)/2}),r=eval(s,k,{v.b,v.u+log1p(a)/2});
 double rm=l.Y/((1-a)*m.Y), rp=r.Y/((1+a)*m.Y);
 double T=(rm-rp)/(2*a), T2=(rm+rp-2)/(2*a*a),T0=1+a*a*T2;
 double D=4+m.Y-m.Y2/m.Y;
 double tl=T2*T2/T, tu=T2-(T-T2)*(T-T2)/(T0-T);
 double lo=2*(T-a*a*tu),up=2*(T-a*a*tl);
 return {s.g.beta0+v.b/s.esd,h,m.Y,l.Y/(sqrt(1-a)*h*V),m.Y/(h*V),r.Y/(sqrt(1+a)*h*V),l.ess,m.ess,r.ess,
 rm,rp,T,T2,D,lo,up,D-lo,up-D,2*(1-a*a)*T,2*T,2*(1-rp)/(a*rp),2*(1+a)*(1-rp)/a,
 (T-D/2)/(a*a),tl,tu};
}
void output(const Sample&s,const string& name,const Result&v){
 if(v.size()!=names.size())throw runtime_error("bad columns");
 cout<<(s.g.fine?"fine":"contact")<<'\t'<<s.g.xi<<'\t'<<name;
 for(double x:v){ if(!isfinite(x))throw runtime_error("bad estimate");cout<<'\t'<<x; }
 cout<<'\n'<<flush;
}
void jack(const Sample&s,Fit v,int b){
 vector<Result> reps;
 for(int i=0;i<4;i++) for(int j=0;j<s.length(i)/b;j++){
   Choose sel{b,i*(s.g.n/b)+j,-1};
   auto estimateWithoutBlock=estimate(s,sel,match(s,sel,v));
   // Compare Kish counts at the same sample size as the full-block baseline.
   int total=0;
   for(int chain=0;chain<4;++chain)total+=s.length(chain)/b*b;
   for(int col=6;col<=8;++col) estimateWithoutBlock[col]*=double(total)/(total-b);
   reps.push_back(estimateWithoutBlock);
 }
 const int n=reps.size();
 Result mean(names.size()),se=mean,bias=mean,corr=mean;
 Choose use{b,-1,-1};
 auto base=estimate(s,use,match(s,use,v));
 for(auto &row:reps)for(size_t i=0;i<row.size();i++)mean[i]+=row[i]/n;
 for(auto &row:reps)for(size_t i=0;i<row.size();i++){
    se[i]+=(row[i]-mean[i])*(row[i]-mean[i])*(n-1.)/n;
    corr[i]+=(row[i]-mean[i])*(row[13]-mean[13])*(n-1.)/n;
 }
 for(size_t i=0;i<names.size();i++){se[i]=sqrt(se[i]);bias[i]=(n-1.)*(mean[i]-base[i]);}
 for(size_t i=0;i<names.size();i++)corr[i]=se[i]>0?corr[i]/(se[i]*se[13]):0;
 output(s,"SE"+to_string(b),se);output(s,"bias"+to_string(b),bias);
 output(s,"corrD"+to_string(b),corr);
}
int main(){
 cout<<setprecision(12)<<"archive\txi\trow";
 for(auto &name:names)cout<<"\t"<<name;
 cout<<"\n";
 for(auto job:jobs){
   Sample s(job);
   auto v=match(s,{},{}); auto main=estimate(s,{},v);
   output(s,"all",main);output(s,"sampling",estimate(s,{},{}));
   exact=true;
   auto exactval=estimate(s,{},match(s,{},{}));
   exact=false;
   for(size_t j=0;j<names.size();j++)if(abs(exactval[j]-main[j])>1.e-7*(1+abs(main[j]))) throw runtime_error("Bessel disagreement");
   for(int parity:{0,1}){
     Choose subset{1,-1,parity};
     output(s,parity?"odd":"even",estimate(s,subset,match(s,subset,v)));
   }
   for(int b:{256,128,512})jack(s,v,b);
 }
}
