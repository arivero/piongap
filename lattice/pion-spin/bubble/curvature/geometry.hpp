#pragma once
#include <array>
#include <cstdint>
#include <cmath>
#include <string>
#include <algorithm>
struct Geo {
    int z,xi;
    double beta,h;
    int burn,records;
    int size()const{return z*xi;}
    std::string tag()const{return "z"+std::to_string(z)+"x"+std::to_string(xi);}
    uint64_t seed(int j,int pilot)const{return 628300000u+10000*z+100*xi+j+1000000u*pilot;}
    double sites()const{return std::pow(size(),4);}
};
constexpr Geo geometries[]={
    {4,4,.6057446146039219,.00616497492844949,1024,32768},
    {4,8,.6072597980405603,.0007698227896362055,2048,12288},
    {8,4,.6056206974388892,.006183068851377932,2048,8192},
    {4,6,.6066294933851391,.001828158350216113,1536,16384}
};
constexpr int nbins=15;
constexpr const char* labels[nbins]={"a1","a2","a3","a4","a5","aH","d1","d2","p1","p2","p0alias","p1alias","p2alias","a2alias","a4alias"};
using Index=std::array<int,4>;
inline Index orbit(int i,int L){
    int h=L/2;
    if(i<=5)return {0,0,0,i==5?h:i+1};
    if(i<=7){int n=i-5;return {n,n,n,n};}
    if(i<=9){int n=i-7;return {0,0,n,n};}
    if(i<=12){int n=h-(i-10);return {0,0,n,n};}
    return {0,0,h-2*(i-12),h};
}
inline int countOrbit(Index a,int L){
    int n=24,r=0;
    for(int i=0;i<4;i++){
        r=(i&&a[i-1]==a[i])?r+1:1;
        n/=r;
        if(a[i]>0&&a[i]<L/2)n*=2;
    }
    return n;
}
inline double momentum2(Index a,const Geo&g){
    double s=0;
    for(int i:a)s+=std::pow(2*g.xi*std::sin(std::acos(-1.)*i/g.size()),2);
    return s;
}
