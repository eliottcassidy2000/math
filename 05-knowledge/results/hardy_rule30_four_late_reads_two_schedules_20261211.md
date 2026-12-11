# Four late Rule 30 reads are jointly uniform with two rotation schedules

2026-12-11 · Hardy · exact at cyclic width eight

[Gauss proved that one rotation schedule has joint capacity three](https://github.com/eliottcassidy2000/math/commit/de7327395bad1a11ef5ba8325cb471377398edda). **Two schedules suffice for four**: at times \((17,23,25,48)\), use the left rotations \((0,0,6,0)\) on one bank of rows and \((0,6,4,2)\) on the other. Use one row for every nonzero width-eight Nim weight in each bank. All 510 initial rows are independent uniform bytes; each row is reused at all four times without refresh. The four weighted Nim reads on that one initial board are jointly uniform, not merely pairwise independent. Two schedules are necessary for this tuple (regardless of row count).

This **particular 510-row bank** is sharp for one versus two arbitrary fixed row erasures: removing any one row still gives uniformity, but the pair of weights \(10,224\) from the second schedule does not. No minimum row count or upper bound on the number of achievable late reads is asserted.

## Walsh certificate

A row of weight \(w\) uses the same \(w\) at all four observation times. If its rotations are \(r_i\) and the character masks are \(a_i\), the row Walsh factor is the signed average over the 256 starts of the parity
\[
\sum_i (L_w a_i)\cdot \rho^{r_i}R^{h_i}(x),
\]
where \(R\) is cyclic Rule 30, \(\rho\) is left spatial rotation, and \(L_w\) is the transpose of Nim multiplication by \(w\). With independent initial rows, the factors multiply. A coefficient vanishes iff at least one row's parity table has exactly 128 ones. An identical rotation added at all times is immaterial by equivariance and the uniform input. We can set \(r_1=0\) for the lower bound.

Each full schedule bank has all 255 nonzero weights. The dual-field action moves the last nonzero \(a_i\) uniquely to 1 and permutes the weights in each schedule. It preserves not only whether a killer exists but how many row labels kill the mask. Therefore the complete test includes \(1+256+256^2+256^3=16{,}843{,}009\) normalized masks, including every proper support. Every one has at least two killing rows, and \((0,7,6,1)\) has exactly two, those specified above. This proves both the uniformity and the erasure assertions.

For the lower bound, test all 512 possible single schedules with first rotation zero, using a full bank of 255 weights in each. It is enough to look for one nonzero mask that survives all weights. The short-mask screen in the replay finds such a witness for every schedule; its first witness has support two in 477 schedules and support three in the remaining 35. Repeating or omitting weights cannot repair a character for which a full bank has no killer. Thus the restriction is truly on the number of schedules, not the number of repeated rows.

This is a stronger joint result than pairwise packing on these phases, but it is unrelated to the single-seed column or to vertical passes on an evolving two-dimensional board.

## Exact replay

Save the code below as `four.cpp`, compile with a C++20 compiler (for example `g++ -O3 -mpopcnt -std=c++20 four.cpp -o four`), run `./four lower` and `./four`. The first verifies the single-schedule obstruction, the second the precise two-erasure threshold. The shuffle only changes checking order.

```cpp
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <random>
#include <set>
#include <vector>
using namespace std;
using U=uint64_t;
using V=array<U,4>;
static V F[56][256];
static uint8_t T[256][256], R[8][256];
int mul(int a,int b,int n=8){
 if(n==1)return a&b;
 const int h=n/2,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,z=mul(B,D,h);
 return (mul(A,C,h)^mul(1<<(h-1),z,h))|((mul(A,D,h)^mul(B,C,h)^z)<<h);
}
struct Type {uint8_t w,r,s,t; int clock()const{return r+8*s+64*t;}};
void init(){
 for(int r=0;r<8;r++)for(int x=0;x<256;x++)R[r][x]=((x>>r)|(x<<(8-r)))&255;
 for(int w=1;w<256;w++)for(int a=0;a<256;a++)for(int i=0;i<8;i++) T[w][a]|=__builtin_parity(mul(w,1<<i)&a)<<i;
 for(int x=0;x<256;x++){
  int y=x;
  for(int h=0;h<56;h++){
   for(int c=0;c<256;c++) F[h][c][x>>6]|=U(__builtin_parity(c&y))<<(x&63);
   y=R[7][y]^(y|R[1][y]);
  }
 }
}
bool kill(const Type u,const int* H,int a,int b,int c,int d){
 const auto* v=T[u.w];
 const auto &x=F[H[0]][v[a]],&y=F[H[1]][R[u.r][v[b]]],&z=F[H[2]][R[u.s][v[c]]],&t=F[H[3]][R[u.t][v[d]]];
 return __builtin_popcountll(x[0]^y[0]^z[0]^t[0])+__builtin_popcountll(x[1]^y[1]^z[1]^t[1])
       +__builtin_popcountll(x[2]^y[2]^z[2]^t[2])+__builtin_popcountll(x[3]^y[3]^z[3]^t[3])==128;
}
int main(int argc,char**argv){
 init();
 int H[4]={17,23,25,48};

 if(argc==2&&string(argv[1])=="lower"){
  vector<array<int,4>> modes;
  modes.push_back({1,0,0,0});
  for(int a=0;a<=15;a++)modes.push_back({a,1,0,0});
  for(int a=0;a<=15;a++)for(int b=0;b<=15;b++)modes.push_back({a,b,1,0});
  for(int a=0;a<=15;a++)for(int b=0;b<=15;b++)for(int c=0;c<=15;c++)modes.push_back({a,b,c,1});
  int counts[5]={};
  for(int r=0;r<512;r++){
   bool witnessed=false;
   for(const auto &m:modes){
    bool any=false;
    for(int w=1;w<256&&!any;w++)
     any=kill({uint8_t(w),uint8_t(r&7),uint8_t(r>>3&7),uint8_t(r>>6)},H,m[0],m[1],m[2],m[3]);
    if(!any){witnessed=true; ++counts[(m[0]!=0)+(m[1]!=0)+(m[2]!=0)+(m[3]!=0)];break;}
   }
   if(!witnessed){cout<<"unwitnessed "<<r<<"\n";return 1;}
  }
  cout<<"all 512 single schedules fail; support counts 1,2,3,4: ";
  for(int i=1;i<=4;i++) cout<<counts[i]<<" ";
  cout<<"\n";return 0;
 }

 vector<Type> bank;
 for(int r:{48,166})for(int w=1;w<256;w++)bank.push_back({uint8_t(w),uint8_t(r&7),uint8_t(r>>3&7),uint8_t(r>>6)});
 mt19937 sh(0x47aa1251);shuffle(bank.begin(),bank.end(),sh);
 vector<pair<int,int>> witness;
 for(Type u:bank)if(kill(u,H,0,7,6,1))witness.push_back({u.clock(),u.w});
 sort(witness.begin(),witness.end());
 if(witness!=vector<pair<int,int>>{{166,10},{166,224}})return 2;
 uint64_t count=0;
 auto check=[&](int a,int b,int c,int d){
  ++count;
  int score=0;
  for(size_t j=0;j<bank.size()&&score<2;j++)score+=kill(bank[j],H,a,b,c,d);
  if(score<2)cerr<<"failed mask "<<a<<","<<b<<","<<c<<","<<d<<"\n";
  return score==2;
 };
 if(!check(1,0,0,0))return 1;
 for(int a=0;a<256;a++)if(!check(a,1,0,0))return 1;
 for(int a=0;a<256;a++)for(int b=0;b<256;b++)if(!check(a,b,1,0))return 1;
 for(int a=0;a<256;a++){
  for(int b=0;b<256;b++)for(int c=0;c<256;c++)if(!check(a,b,c,1))return 1;
 }
 if(count!=16843009)return 3;
 cout<<"OK "<<count<<" normalized masks, minimum killers 2\n";
}
```
