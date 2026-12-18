#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using U=std::uint64_t;
using W=__uint128_t;
constexpr U Q=1127075101516813ULL, P=30319ULL;
const U hQ[15]={414775970212193,395649094316413,436452692175717,580149785049811,1017935205468952,943813177836343,386968014818382,158957889826629,658576220905832,807618848810235,741324661290958,789340148671048,616698563389947,167776242918458,1},hP[15]={17756,22992,23885,27891,182,7594,16775,26977,17006,24478,11719,10425,10789,24690,1};
const int G[15][3]={{0,1,22},{0,1,24},{0,1,28},{0,2,17},{0,2,20},{0,2,25},{0,3,22},{0,3,24},{0,4,19},{0,4,26},{0,5,19},{0,5,20},{0,6,20},{0,6,24},{0,8,21}}, R[15][3]={{0,1,2},{0,1,16},{0,2,4},{0,3,6},{0,3,17},{0,4,8},{0,5,10},{0,5,18},{0,6,12},{0,7,14},{0,7,19},{0,8,16},{0,9,18},{0,9,20},{0,10,20}};
template<U q> U mul(U a,U b){return W(a)*b%q;}
template<U q> U pow31(U x){
 U y=mul<q>(x,x);y=mul<q>(y,x);
 U z=mul<q>(y,y);z=mul<q>(z,x);
 U w=mul<q>(z,z);w=mul<q>(w,x);
 return mul<q>(mul<q>(w,w),x);
}
template<U q> std::array<U,465> charges(U g,const U* h){
 U roots[31];roots[0]=1;
 for(int j=1;j<31;j++)roots[j]=mul<q>(roots[j-1],g);
 assert(mul<q>(roots[30],g)==1 && g!=1);
 U total=0;for(U x:roots)total=(total+x)%q;assert(total==0);
 auto start=[&](const int* t){
  U x=0;
  for(int i=0;i<3;i++)for(int j=i+1;j<3;j++){
   int delta=t[j]-t[i],d=std::min(delta,31-delta),s=delta<=15?t[i]:t[j];
   x=(x+mul<q>(h[d-1],roots[s]))%q;
  }return x;
 };
 for(auto& t:G)assert(start(t)==0);
 std::array<U,465> a;
 for(int j=0;j<15;j++){U x=start(R[j]);for(int i=0;i<31;i++)a[j*31+i]=mul<q>(x,roots[i]);}
 return a;
}
int main(){
 const auto A=charges<Q>(65239112730078ULL,hQ), B=charges<P>(24653ULL,hP);
 std::array<int,P> index{};index.fill(-1);std::array<int,P> spow{};
 int n=0;for(int x=0;x<P;x++){int y=pow31<P>(x);spow[x]=y;if(index[y]<0)index[y]=n++;}
 assert(n==979);
 std::vector<U> keys;keys.reserve(70313565);
 for(int a=0;a<465;a+=31)for(int b=a+1;b<465;b++)for(int c=b+1;c<465;c++){
   U aq=A[a]+A[b]+A[c],bp=B[a]+B[b]+B[c];
   for(int d=c+1;d<465;d++){
      U x=(aq+A[d])%Q,y=spow[(bp+B[d])%P];
      assert(x);
      x=pow31<Q>(x);bool reverse=x>Q/2;
      if(reverse){x=Q-x;if(y)y=P-y;}
      assert(index[y]>=0);
      keys.push_back((x<<11)|(U(index[y])<<1)|reverse);
   }
 }
 std::cerr<<"enumerated "<<keys.size()<<" keys\n";
 std::sort(keys.begin(),keys.end());
 U collisions=0;
 for(size_t i=1;i<keys.size();i++)if((keys[i-1]>>1)==(keys[i]>>1) && keys[i-1]!=keys[i])collisions++;
 std::cout<<"keys "<<keys.size()<<" opposite-charge buckets "<<collisions<<"\n";
 assert(keys.size()==70313565&&collisions==0);
}
