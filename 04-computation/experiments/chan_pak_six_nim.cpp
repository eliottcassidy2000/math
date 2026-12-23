#include <cassert>
#include <algorithm>
// The order orientation contribution e=1 is the first Row, e=0 the second.
#include <array>
#include <iostream>
#include <vector>
#include <string>
#include <cstdlib>
#include <cstdint>
using namespace std;
using U=uint64_t;
using Sig=array<int,4>;
int n;
struct Row{
 // p q r s t u v w Y Z H K: EF EJ IF IJ XEF XEJ XIF XIJ YIF YIJ XYIF XYIJ
 int p=1,q=0,r=0,s=0,t=0,u=0,v=0,w=0,Y=0,Z=0,H=0,K=0;
 Row step(int x,int y)const{
  return {p,2*q+y*p,2*r+x*p,3*s+x*q+y*r,
   x*p,x*q+u+y*t,x*r+v+x*t,x*s+2*w+x*u+y*v,
   Y+y*(r+x*p),2*Z+y*(s+x*q)+y*Y,x*Y+y*(v+x*t),x*Z+y*(w+x*u)+K+y*H};
 }
};
Sig read(const Row &a,const Row &b,int w){
 return {a.K+b.K-a.v-b.v-a.Y-b.Y-a.u+a.p, -a.w-b.w-a.Z-b.Z+a.q+a.r+b.r,a.s+b.s,w};
}
// Fingerprints are only used as no-false-negative prefilters. Compare exact triples at the end.
U hash64(const Sig &a){
 U x=U(a[0])*0x9e3779b97f4a7c15ULL+U(a[1])*0x562ffbaeb05ebcc9ULL+U(a[2])*0x4F1BBCDCBFA53E0BULL;
 x = (x ^ (x >> 30))*0xbf58476d1ce4e5b9ULL;
 x = (x ^ (x >> 27))*0x94d049bb133111ebULL;
 return x ^ (x >> 31);
}
U pattern(U x){
 U m=0;
 for(int j=0;j<8;j++,x>>=3)m|=1ULL<<(8*j+(x&7));
 return m;
}
constexpr int B=25;
vector<U> seen;
vector<U> maybe;
vector<Sig> sigs;
template<bool pass2>
void rec(Row a,Row b,int i,int w){
 if(i==n){
  auto z=read(a,b,w);
  U h=hash64(z);
  auto &bucket=seen[h>>(64-B)];
  if constexpr(pass2){
    if(bucket && (bucket&pattern(h))==pattern(h))sigs.push_back(z);
  }else{
    U bits=pattern(h);
    if((bucket&bits)==bits)maybe.push_back(h);
    bucket|=bits;
  }
  return;
 }
 rec<pass2>(a.step(0,0),b.step(0,0),i+1,4*w);
 rec<pass2>(a.step(0,1),b.step(1,0),i+1,4*w+1);
 rec<pass2>(a.step(1,0),b.step(0,1),i+1,4*w+2);
 rec<pass2>(a.step(1,1),b.step(1,1),i+1,4*w+3);
}
string str(int x){string s(n,'0');for(int i=n-1;i>=0;i--){s[i]+=x%4;x/=4;}return s;}
int main(int argc,char**argv){
 n=argc>1?atoi(argv[1]):14;
 if(n<1||n>14)return 1;
 seen.resize(1ULL<<B);
 rec<false>(Row{},Row{},0,0);
 cerr<<"first pass "<<maybe.size()<<endl;
 fill(seen.begin(),seen.end(),0);
 for(U h:maybe)seen[h>>(64-B)]|=pattern(h);
 rec<true>(Row{},Row{},0,0);
 cerr<<"second pass "<<sigs.size()<<endl;
 sort(sigs.begin(),sigs.end());
 int all=0;
 for(int i=0;i<(int)sigs.size();i++)for(int j=i-1;j>=0;j--){
   auto a=sigs[i],b=sigs[j];if(!equal(a.begin(),a.begin()+3,b.begin()))break;
   int x=a[3],y=b[3];
   string u=str(y), v=str(x);
   if(a[2] && (u[0]!='0'||v[0]!='0') && (u[n-1]!='0'||v[n-1]!='0'))
      cout<<u<<" "<<v<<" "<<a[0]<<","<<a[1]<<","<<a[2]<<endl;
   all++;
 }
 cout<<"summary "<<n<<" pairs "<<all<<endl;
 if(n==14)assert(all==8298);

}
