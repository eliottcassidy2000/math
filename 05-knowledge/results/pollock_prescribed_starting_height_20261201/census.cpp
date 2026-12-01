#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
// g++ -O3 -std=c++17 census.cpp -o census; ./census 100000
using namespace std;
struct Row {uint64_t key, word; bool operator<(Row rhs) const{return key<rhs.key||(key==rhs.key&&word<rhs.word);}};
int F(int x){return x*(x*x-1)/6;}
int main(int argc,char**argv){
 int H=argc>1?atoi(argv[1]):50000; assert(1<=H&&H<200000);
 vector<Row> rows;
 for(int a=2;5*F(a)<=H+1;++a)for(int b=a;F(a)+4*F(b)<=H+1;++b)
 for(int c=b;F(a)+F(b)+3*F(c)<=H+1;++c)
 for(int d=c;F(a)+F(b)+F(c)+2*F(d)<=H+1;++d)
 for(int e=d;F(a)+F(b)+F(c)+F(d)+F(e)<=H+1;++e){
 int s=a+b+c+d+e,q=a*a+b*b+c*c+d*d+e*e,z=F(a)+F(b)+F(c)+F(d)+F(e);
 assert(q<65536&&z<(1<<18)&&e<128);
 uint64_t w=0;for(int x:{e,d,c,b,a})w=(w<<7)|x;
 rows.push_back({(((uint64_t)s<<16)|q)<<18 | (uint64_t)z,w});
 }
 sort(rows.begin(),rows.end());
 constexpr uint64_t mask=(1<<18)-1;
 vector<int> best(H+1,128), share(H+1,128); vector<bool> dis(H+1);
 auto get=[](uint64_t w){array<int,5> a;for(int&i:a){i=w&127;w>>=7;}return a;};
 for(size_t i=0,j=0;i<rows.size();++i){
  auto x=rows[i];int z=x.key&mask;if(z>H)continue;
  j=max(j,i+1);while(j<rows.size()&&rows[j].key<x.key+1)++j;
  for(size_t k=j;k<rows.size()&&rows[k].key==x.key+1;++k){
   auto a=get(x.word),b=get(rows[k].word);
   int edit=0,shared=0; for(int l=0;l<5;++l)edit=max(edit,abs(a[l]-b[l]));
   for(int p=0,r=0;p<5&&r<5;){if(a[p]==b[r]){++shared;++p;++r;}else if(a[p]<b[r])++p;else ++r;}
   best[z]=min(best[z],edit); share[z]=min(share[z],shared);
   if(z==93351 || z==2652){
    if(edit==best[z]){cout<<"witness "<<z<<" (";for(int v:a)cout<<v<<",";cout<<") -> (";for(int v:b)cout<<v<<",";cout<<") edit "<<edit<<"\n";}
   }
   if(!shared&&adjacent_find(a.begin(),a.end())==a.end()&&adjacent_find(b.begin(),b.end())==b.end())dis[z]=true;
  }
 }
 cout<<rows.size()<<" representations\n";
 for(int lo:{1,1001,10001})if(lo<=H){int hi=min(H,lo==1?1000:lo==1001?10000:H);
 int cnt=0,bi=0,dist=0,mx=0,missing=0; for(int z=lo;z<=hi;++z)if(best[z]<128){++cnt;bi+=best[z]==1;dist+=dis[z];mx=max(mx,best[z]);}else missing=z;
 cout<<lo<<".."<<hi<<" covered "<<cnt<<", edit1 "<<bi<<", ten distinct "<<dist<<", max min-edit "<<mx<<", last missing "<<missing<<"\n";
 }
 for(int k=1;k<=30;++k){for(int z=1;z<=H;++z)if(best[z]==k){cout<<"first min edit "<<k<<": "<<z<<'\n';break;}}
 for(int z=1;z<=H;++z)if(dis[z]){cout<<"first ten-distinct: "<<z<<'\n';break;}
 for(int z=1;z<=H;++z)if(best[z]<128){cout<<"first covered: "<<z<<'\n';break;}
}
