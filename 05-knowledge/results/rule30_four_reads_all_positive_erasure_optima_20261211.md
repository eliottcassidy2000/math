# Every positive erasure budget for the four fixed Rule 30 reads is exact

Keep times (17,23,25,48) and rotations (0,0,6,0), (0,6,4,2), as in [Hardy's complete four-read replay](https://github.com/eliottcassidy2000/math/commit/5c910fdce2bcdf1fa9c9dc6889140e21fb1c258f). For **every e≥1**, the minimum number of independently seeded row slots guaranteeing uniformity after any e fixed erasures is **255(e+1)**. Repeated weights on independent rows are allowed. Without erasures the aligned lower bound can be improved from 255 to **258**, with the exact no-erasure minimum still unknown.

## Erasures: the missing three-slot seed

Nemenyi's [aligned pair](https://github.com/eliottcassidy2000/math/commit/cabf7ca42561195cb5dde3ab41dd1b4b85e6f9cb) yields 255 disjoint same-weight pairs of eligible row types, each needing e+1 physical copies. For e=1 the two complete banks supply two per weight and pass. For e=2, take **one** copy of each weight in the first schedule and **two** in the second. This 765-slot bank passes every nonzero normalized Walsh constraint. Its weighted killer minimum is exactly three, since the aligned mask has one killer in each schedule, of multiplicity one and two. All 16,843,009 normalized masks, including all proper supports, were replayed in the compiled certificate below. Scalar rescaling preserves this bank because multiplicities are constant within each schedule.

Any integer k=e+1≥2 is a nonnegative sum of twos and threes. Stack that many independent copies of the two-slot and three-slot patterns. The number of distinct physical row slots killing any fixed nonzero mask adds. This matches the lower bound at every e≥1. The no-erasure (one-slot tradeoff) is not inferred by subtracting two banks, because zero factors are not equivalent constraints under such subtraction.

## At most two doubled weights cannot give no-erasure uniformity

Repeating a type does not help when there is no erasure. The aligned orbit forces each of the 255 weights represented at least once. A bank of size 255, 256, or 257 can thus be assumed to have both schedules at zero, one, or two weights respectively, and exactly one schedule at every other weight. Put one binary variable on each undoubled weight (which schedule gets it). Take ten explicit Walsh witnesses, recompute their full killer lists, and impose the 255 translates of each list. This turns each translate into a disjunction of at most four signed variables; a translate containing a doubled weight needs no constraint. A common shift rotates the doubled sites; there are only 127 cyclic separations to test for two.

The propagation search below enumerates all branches of the shortest remaining clause after forcing its unit clauses (each later branch excludes previous options). It rejects all cases. There are 3,284 visited search nodes with no doubles, 2,836 with one double, and 374,406 across all two-double separations. None hits its sanity cap. These ten constraints are only a necessary subsystem; rejecting them is sufficient for the lower bound. This is a test of the fixed schedule pair, not an unrestricted bound across other readings. The short-list cover argument of [Hardy](hardy_rule30_four_reads_short_orbit_lower_20261211.md) and the [exact masked parity cut](https://github.com/eliottcassidy2000/math/commit/de739bf220dc283d3e99f846bf0f29d8d5e21c96) suggested keeping the choice made at each physical weight, rather than summing the two schedules' cover inequalities separately.

## Replay A: exact 765-slot bank

Uses Hardy's evaluator with the weighted stopping rule. Compile with `g++ -O3 -mpopcnt -std=c++20 weighted.cpp -o weighted`; run without arguments. Output: `OK 16843009 normalized masks, weighted killer count at least 3`.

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
  for(size_t j=0;j<bank.size()&&score<3;j++)if(kill(bank[j],H,a,b,c,d))score+=bank[j].clock()==166?2:1;
  if(score<3)cerr<<"failed mask "<<a<<","<<b<<","<<c<<","<<d<<"\n";
  return score>=3;
 };
 if(!check(1,0,0,0))return 1;
 for(int a=0;a<256;a++)if(!check(a,1,0,0))return 1;
 for(int a=0;a<256;a++)for(int b=0;b<256;b++)if(!check(a,b,1,0))return 1;
 for(int a=0;a<256;a++){
  for(int b=0;b<256;b++)for(int c=0;c<256;c++)if(!check(a,b,c,1))return 1;
 }
 if(count!=16843009)return 3;
 cout<<"OK "<<count<<" normalized masks, weighted killer count at least 3\n";
}

```

## Replay B: 258-row lower bound with no erasures

```js


const p=new Uint8Array(256);for(let x=1;x<256;x++)p[x]=p[x>>1]^(x&1);
function mul(a,b,n=8){
 if(n===1)return a&b;
 const h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,z=mul(B,D,h);
 return (mul(A,C,h)^mul(1<<(h-1),z,h))|((mul(A,D,h)^mul(B,C,h)^z)<<h);
}
const T=Array.from({length:256},(_,w)=>Uint8Array.from({length:256},(_,a)=>{
 let b=0;for(let i=0;i<8;i++)b|=p[mul(w,1<<i)&a]<<i;return b;
}));
const rot=(x,r)=>((x>>r)|(x<<(8-r)))&255;
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
let f=Array.from({length:256},(_,x)=>x);
const A=[];
for(let h=0;h<56;h++){
 if(h>=16){
  const v=new Uint32Array(256*8);
  for(let a=0;a<256;a++)for(let x=0;x<256;x++)v[a*8+(x>>5)]|=p[a&f[x]]<<(x&31);
  A[h]=v;
 }
 f=f.map(x=>rot(x,7)^(x|rot(x,1)));
}
const H=[17,23,25,48], X=H.map(x=>A[x]), clocks=[[0,0,6,0],[0,6,4,2]];
function kills(m,s,w) {
 const k=T[w],r=clocks[s];
 const u=rot(k[m[0]],r[0])*8,v=rot(k[m[1]],r[1])*8,z=rot(k[m[2]],r[2])*8,t=rot(k[m[3]],r[3])*8;let C=0;
 for(let i=0;i<8;i++)C+=pop(X[0][u+i]^X[1][v+i]^X[2][z+i]^X[3][t+i]);
 return C===128;
}
const W=[1];while(W.length<255)W.push(mul(W.at(-1),18));
const log=new Map(W.map((x,i)=>[x,i]));if(log.size!==255)throw Error("generator");

const witnesses=[{"m":[0,7,6,1],"a":[[1,24],[1,51]]},{"m":[1,3,0,1],"a":[[0,218],[1,218]]},{"m":[13,15,4,1],"a":[[1,230],[1,78]]},{"m":[15,14,7,1],"a":[[1,236],[1,12]]},{"m":[1,2,3,1],"a":[[0,200],[0,238],[0,211],[0,186]]},{"m":[2,15,5,1],"a":[[0,200],[0,117],[0,148],[0,186]]},{"m":[5,15,15,1],"a":[[0,170],[0,143],[1,94],[1,197]]},{"m":[6,0,7,1],"a":[[0,66],[0,117],[0,148],[0,97]]},{"m":[7,4,0,1],"a":[[1,151],[1,182],[1,0],[1,228]]},{"m":[13,6,15,1],"a":[[1,234],[1,222],[1,220],[1,104]]}];
for(const {m,a} of witnesses){
 const b=[];for(let s=0;s<2;s++)for(let j=0;j<255;j++)if(kills(m,s,W[j]))b.push(255*s+j);
 if(b.join()!==a.map(([s,j])=>255*s+j).sort((x,y)=>x-y).join())throw Error("killer lists");
}
function run(W,D){
const n=255,seen=new Map(),clauses=[];
for(const {m,a} of W)for(let t=0;t<n;t++){
 if(a.some(([s,x])=>D.includes((x+t)%n)))continue;
 const L=a.map(([s,x])=>2*((x+t)%n)+s).sort((a,b)=>a-b);
 if(L.some(x=>L.includes(x^1)))continue;
 const key=L.join(",");if(!seen.has(key)){seen.set(key,1);clauses.push(L);}
}
const occ=Array.from({length:2*n},()=>[]);clauses.forEach((c,i)=>c.forEach(x=>occ[x].push(i)));
const A=new Int8Array(n).fill(-1),done=new Int8Array(clauses.length),left=Uint8Array.from(clauses,c=>c.length);
let trace=[],calls=0,guard=false;
function mark(l){
 if(A[l>>1]>=0)return A[l>>1]===(l&1);
 A[l>>1]=l&1;trace.push(l);
 for(const i of occ[l])done[i]++;
 let bad=false;for(const i of occ[l^1])if(--left[i]===0&&!done[i])bad=true;
 if(bad)return false;
 for(const i of occ[l^1])if(!done[i]&&left[i]===1){
  const v=clauses[i].find(x=>A[x>>1]<0);
  if(v===undefined||!mark(v))return false;
 }
 return true;
}
function undo(L){
 while(trace.length>L){const l=trace.pop();A[l>>1]=-1;for(const i of occ[l])done[i]--;for(const i of occ[l^1])left[i]++;}
}
function dfs(){
 if(++calls>500000){guard=true;return false;}
 let bestL=6,cl=null;
 for(let j=0;j<clauses.length;j++)if(!done[j]&&left[j]<bestL){bestL=left[j];cl=clauses[j];}
 if(!cl)return true;
 const opts=cl.filter(l=>A[l>>1]<0).sort((x,y)=>occ[y].length-occ[x].length),k=trace.length;
 for(const l of opts){
  if(mark(l)&&dfs())return true;
  undo(k);if(guard)return false;
  if(!mark(l^1))break;
 }
 undo(k);return false;
}
const ok=dfs();
return {ok,guard,calls,clauses:clauses.length,A:ok?Array.from(A):null};}
const z=run(witnesses,[]),o=run(witnesses,[0]);
if(z.ok||z.guard||o.ok||o.guard||z.calls!==3284||o.calls!==2836)throw Error("0 or 1 doubled slots");
let total=0;
for(let d=1;d<=127;d++){
 const a=run(witnesses,[0,d]);if(a.ok||a.guard)throw Error("two doubled slots");total+=a.calls;
}
if(total!==374406)throw Error("branch count");
console.log({zero:z.calls,one:o.calls,two:total});
```
