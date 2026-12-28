// Apply the later registered logarithmic derivative to already fitted baseline replicates.
// Run in the directory containing unpacked/TAG/c*/{parameters.txt,rows.tsv,bands.tsv}
// and TAG/{info.tsv,summary.tsv,replicas.tsv} from the primary analysis.
#include <fstream>
#include <sstream>
#include <iomanip>
#include <iostream>
#include <cmath>
#include <map>
#include <vector>
#include <string>
#include <stdexcept>
using namespace std;
void ensure(bool q){if(!q)throw runtime_error("inconsistent records");}
using Params=map<string,double>;
struct Data{int c,i;double energy,radius,base,p,u;};
vector<string> header(ifstream&in){string line,j;getline(in,line);istringstream s(line);vector<string> out;while(s>>j)out.push_back(j);return out;}
Params row(const string&line,const vector<string>&name){istringstream s(line);Params result;string word;for(auto&j:name){s>>word;ensure(bool(s));result[j]=stod(word);}return result;}
double weight(double x,double&y,bool exact){
 if(exact || x<30){
    double i=cyl_bessel_i(1.,x);y=x*cyl_bessel_i(2.,x)/i;return log(i/x);
 }
 auto asym=[x](int o){double q=1,s=1;for(int j=1;j<=14;++j){q*=((2*j-1)*(2*j-1)-4*o*o)/(8.*x*j);s+=q;}return s;};
 double i=asym(1);y=x*asym(2)/i;return x-1.5*log(x)-.5*log(2*acos(-1.))+log(i);
}
int main(int argc,char**argv){
 cout<<setprecision(12);
 for(int arg=1;arg<argc;arg++){
   string tag=argv[arg],line;
   ifstream summary(tag+"/summary.tsv");header(summary);
   Params a;
   while(getline(summary,line)){istringstream in(line);string k,val;in>>k>>val;a[k]=stod(val);}
   ifstream info(tag+"/info.tsv");auto ih=header(info);getline(info,line);
   istringstream ii(line);string name;
   int z,xi,L,n,nfft;double b0,h0,S,Se;
   ii>>name>>z>>xi>>L>>b0>>h0>>n>>nfft>>S>>Se;
   ensure(ii&&name==tag);
   vector<Data> raw;
   for(int c=0;c<4;++c){
     string p="unpacked/"+tag+"/c"+to_string(c)+"/";
     ifstream cheap(p+"rows.tsv"),high(p+"bands.tsv");
     header(cheap);auto names=header(high);
     int m=0;
     while(getline(cheap,line)){
       istringstream src(line);int j; double e,r;
       src>>j>>e>>r;ensure(src&&j==++m);if(j%4)continue;
       getline(high,line);auto b=row(line,names);ensure(b.at("i")==j);
       auto delta=[&](string key){
         return b.at("U_ax_"+key)+b.at("U_off_"+key)-4*(b.at("P_ax_"+key)+b.at("P_off_"+key));
       };
       double y;raw.push_back({c,j-1,e,r,weight(r*h0,y,true),delta("p2"),delta("l4")+delta("l5")});
     }
     ensure(m==n/4);
   }
   ensure(int(raw.size())==nfft);
   auto eval=[&](Params p,int block,bool full){
      double wu=0,wp=0,du=0,dp=0,W=0,Y=double(z*z*z*z)/4;
      for(auto&r:raw){
         if(!full && r.c==p["dropped_chain"] && r.i/block==p["dropped_block"])continue;
         double x=r.radius*p["h"], y=0;
         double logw=weight(x,y,full)-r.base+(r.energy-raw.front().energy)*(p["beta"]-b0);
         double w=exp(logw),m=1-4*y/(x*x);
         double dm=-4*(x*x-4*y-y*y)/(x*x);
         wu+=w*m*r.u;wp+=w*m*r.p;du+=w*(dm+m*(y-Y))*r.u;dp+=w*(dm+m*(y-Y))*r.p;
         W+=w;
      }
      double slope=du/wu-dp/wp,a2=.99*.99,lo=2*(a2*p["P.T"]-p["U.T"]),hi=2*(p["P.T"]-a2*p["U.T"]);
      ensure(abs(wu/(W*3*pow(L,4))/p["U.R"]-1)<1.e-9&&abs(wp/(W*3*pow(L,4))/p["P.R"]-1)<1.e-9);
      return Params{{"G",slope},{"Glo",lo},{"Ghi",hi},{"G-lo",slope-lo},{"hi-G",hi-slope},
       {"JD",p["J"]*p["D"]},{"SJDh",p["J"]*p["D"]*S/Y},{"pNorm",p["P.J"]*p["D"]},
       {"uNorm",p["U.J"]*p["D"]},{"movingNorm",p["moving.J"]*p["D"]},
       {"highY8",1-p["p1.fraction"]-p["p2.fraction"]-p["p3.fraction"]},
       {"highK2",p["l4.fraction"]+p["l5.fraction"]+p["l6.fraction"]+p["l7.fraction"]}};
   };
   auto central=eval(a,1,true);
   ifstream reps(tag+"/replicas.tsv");auto names=header(reps);
   map<int,vector<Params>> res;
   while(getline(reps,line)){auto p=row(line,names);int b=p["block"];res[b].push_back(eval(p,b,false));}
   for(auto &[key,val]:central){
     cout<<tag<<" "<<key<<" "<<val;
     for(int b:{256,128,512}){
       auto&v=res.at(b);int count=v.size();ensure(count==n/b);
       double mean=0,var=0;
       for(auto&r:v)mean+=r.at(key)/count;
       for(auto&r:v)var+=pow(r.at(key)-mean,2);
       cout<<" "<<sqrt(var*(count-1)/count);
     }
     cout<<"\n";
   }
 }
}
