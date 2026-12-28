// Recompute the two excluded calibration decisions using the registered solver.
// Reads the five matching columns and control metadata. No Markov updates.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
namespace fs=std::filesystem;
using namespace std;
void require(bool ok,const string&what){if(!ok)throw runtime_error(what);}
constexpr double PI=3.1415926535897932384626433832795;
struct Geo {
    int z,xi;
    double beta,h;
    int burn,records;
    int size()const{return z*xi;}
    string tag()const{return "z"+to_string(z)+"x"+to_string(xi);}
};
#include "pilot.hpp"
int main(int argc,char**argv){
    try{
        require(argc==2,"usage: replay-calibration EXTRACTED_ROOT/z4x12");
        Geo g{4,12,.60761,.0002285,512,512};
        for(int p=1;p<=2;++p){
            string stage="pilot"+to_string(p);
            auto dir=fs::path(argv[1])/stage;
            for(int j=0;j<4;j++){
                auto chain=dir/("c"+to_string(j));
                ifstream file(chain/"parameters.txt"),done(chain/"complete.txt");
                string line,header;getline(file,line);getline(done,header);
                require(line==header,"mismatched completion");
                istringstream f(header);
                string magic,tag,name;int burn,n,seed,index;double b,h;
                f>>magic>>tag>>b>>h>>burn>>n>>seed>>index>>name;
                require(f&&magic=="bands-v1"&&tag==g.tag()&&burn==g.burn&&n==g.records
                     &&seed==360241200+1000000*p+j&&index==j&&name==stage,"excluded stream identification");
                require(abs(b-g.beta)<1e-10&&abs(h-g.h)<1e-12,"action mismatch");
                g.beta=b;g.h=h;
                int total,saves; done>>total>>saves;
                require(done&&total==burn+n&&saves==n,"incomplete calibration");
            }
            auto rec=pilotfit::assess(dir,g,p);
            cout<<rec.details;
            require(rec.action==(p==1?"retry":"unresolved"),"calibration decision changed");
            g=rec.next;
        }
    }catch(const exception&e){cerr<<e.what()<<'\n';return 1;}
}
