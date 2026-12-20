# Exactly 27 elliptic trace lanes for five erasures

**The unrestricted minimum is 27.** This settles the finite nine-CM trace-bank design, not BSD. [Hardy's cyclic witness](https://github.com/eliottcassidy2000/math/blob/857b1ab72aa145ddc8904932042fdaf51f3dbecb/research/hardy-elliptic-four-five-erasure-transitive-twenty-seven.md) takes the nine cyclic rotations of each of the distinct masks 3,11,37. Its ambient distance is 8 and all nine named exterior distances are 6. Earlier exclusions left [only the all-weight-eight 26-lane case](https://github.com/eliottcassidy2000/math/blob/68cdeac5541107e97ff8d266d5a46ad871a2598a/research/gauss-elliptic-five-erasure-only-all-eight-at-26.md). The complete residual census below excludes that case.

## Why one catalog covers the remaining search

Each pair of names meets in at most two lanes. The 72 incidences on 26 lanes force at least 66 total pair intersections by convex balancing, so the total deficit from the pair cap 72 is at most 6. The graph of intersection-one pairs has at most six edges: **choose a pinned row R of degree at most one** in that graph. Deleting its eight sites gives a binary [18,8,6] residual, because the other eight named rows are independent there, the minimum distance must be at least six, and [Table A6 of Li–Shi](https://www.mdpi.com/2227-7390/13/15/2491) gives maximum six. Their [first-version generator catalog](https://zenodo.org/records/15771416) covers all 918 inequivalent codes. A zero or duplicate exterior column cannot occur because all exterior columns have zero R coordinate and all lane labels are distinct nonzero masks.

A named exterior row weighs 6, 7 or 8, carrying two, one or zero inside sites respectively. In an odd residual one named selector must have odd weight, so precisely one single-port row is present: pin it next, normalizing its inside site. In an even residual there are none. There must then be some two-port row (eight zero-port rows would exceed deficit six); choose the smallest such outside selector as second pivot, normalizing its pair of sites. Later outside selectors are read in increasing order; this is compatible with permuting sites with identical earlier membership signatures. Two-port parity domains give an additional necessary test: if an exterior word has three coordinates outside a named two-port row, both lifts must use exactly three of its six remaining inside sites. The parity on the two occupied sites must be 1 plus the exterior word's parity. Enumerate the linear forms realizing those equations before growing the bank and restrict their values on every named selector. The full extension also preserves the two lifts of every selector, tests both against every named row, and imposes the overlap budget and [Cauchy's maximum column load four](https://github.com/eliottcassidy2000/math/blob/f54cdeb36bfc61fdb718968a548c58c246e6077a/research/cauchy-elliptic-five-erasure-26-all-eight-no-five-load.md).

The full 918-chart replay gives counts at depths 1 through 8 (excluding R):
 
    40296 1968501 15048173 35378163 20424570 647444 8 0

The eight depth-seven survivors have no final named row. The minimum is therefore exactly 27, of density 27/512 in this fixed quotient. This joins the cycle/degree argument for selecting a low pivot, the previous QR parity domains for keeping named bits, and the code-equivalence catalog in place of a heuristic search around a witness.

**Relaxed replay.** Replacing the single load check `ld[__builtin_ctz(x)]>=4` by `>=5` allows all five-name columns, using only [Parmenides's no-six proof](https://github.com/eliottcassidy2000/abstract-structures/blob/e002788f34bf8d5bb994b3af2b5196fb6bf615da/abstract-concepts/elliptic-five-erasure-all-eight-no-six-load.md). I ran all 918 classes again with this weaker cap. The totals are `40296 1968501 15048173 35385514 20468254 655849 8 0`. Thus exclusion does not depend on the five-load subcase argument.

## Reproduce

Extract `Optimal codes and hulls/F2-dimension8/18_8_6.2` from the first-version ZIP linked above. The raw member's SHA256 is `68ee0fbcc581b20d3cd6436849b01ba0d1135ddf2ab7002618a3045dbaf66baf`. Convert its 918 matrices to eight decimal integers per line:

```python
import re, sys
raw = open(sys.argv[1], 'rb').read()
gs = re.findall(rb'^\?8 18 2 \d+.*\r?\n((?:[01]{18}\r?\n){8})', raw, re.M)
assert len(gs) == 918
for g in gs:
    print(*(int(row, 2) for row in g.split()))
```

Compile the following with `g++ -O3 -std=c++17` and pass the converted catalog on stdin. Optional arguments select a half-open range of zero-based catalog indices. The totals above sum runs covering [0,918).

```cpp
#include <bits/stdc++.h>
using namespace std;
int pc(unsigned x){return __builtin_popcount(x);}
const unsigned O=(1u<<18)-1,R=255u<<18;
struct Row{unsigned v;int t,b,used;bitset<256> F;};
unsigned D[256],W[256],res[9];int T[256],maskrow[9],ld[26],sz[9];
bool seen[256],odd;long long stats[9];int vmin[256];
vector<Row> pool;
Row chosen[8];bitset<256> dom[8];
int pc8[256]; bitset<256> par[256][2];
bool go(int d,int slack,int min2,const vector<Row>& pool){
 stats[d]++;
 if(d==8){
   for(int i=0;i<8;i++)res[i]=chosen[i].v;
   res[8]=R;return true;
 }
 int sig[8]={}, prev[8]={};
 for(int j=0;j<8;j++){
  for(int i=0;i<d;i++)sig[j]|=((chosen[i].b>>j)&1)<<i;
  for(int k=0;k<j;k++)if(sig[k]==sig[j])prev[j]|=1<<k;
 }
 const int len=1<<d;
 for(size_t k=0;k<pool.size();k++){
  const Row &r=pool[k];if(seen[r.t])continue;
  if(pc8[r.b]==2&&r.t<min2)continue;
  int s=slack-(2-pc8[r.b]);if(s<0)continue;
  bool ok=true;
  for(int i=0;i<d;i++){s-=2-pc(r.v&chosen[i].v);if(s<0){ok=false;break;}}
  if(!ok)continue;
  for(int j=0;j<8;j++)if((r.b>>j&1)&&(prev[j]&~r.b)){ok=false;break;}
  if(!ok)continue;
  int f=pc8[r.b]&1;
  bitset<256> E=r.F;
  bitset<256> next[8];
  for(int i=0;i<d;i++){
   next[i]=dom[i];
   if(pc8[chosen[i].b]==2){
    int v=pc8[r.b&chosen[i].b]&1;
    next[i]&=par[r.t][v];
    if(next[i].none()){ok=false;break;}
   }
   if(pc8[r.b]==2){
    int v=pc8[r.b&chosen[i].b]&1;
    E&=par[chosen[i].t][v];
    if(E.none()){ok=false;break;}
   }
  }
  if(!ok)continue;
  for(unsigned x=r.v;x;x&=x-1)if(ld[__builtin_ctz(x)]>=4){ok=false;break;}
  if(!ok)continue;
  if(d==7){ // at completion prohibit duplicate and zero columns
   unsigned got[26]={};
   for(int j=0;j<26;j++){
    got[j]=(((R>>j)&1u)<<8)|(((r.v>>j)&1u)<<7);
    for(int i=0;i<7;i++)got[j]|=((chosen[i].v>>j)&1u)<<i;
    if(!got[j]){ok=false;break;}
    for(int i=0;i<j;i++)if(got[i]==got[j]){ok=false;break;}
    if(!ok)break;
   }
  }
  if(!ok)continue;
  for(int j=0;j<len;j++){
   unsigned u=W[j],v=u^r.v;
   if(j&&min(pc(u&~r.v),pc((u^R)&~r.v))<6){ok=false;break;}
   if(pc(v& O)==6&&(!(v>>18)||(v>>18)==255)){ok=false;break;}
   for(int i=0;i<d;i++)if(min(pc(v&~chosen[i].v),pc((v^R)&~chosen[i].v))<6){ok=false;break;}
   if(!ok)break;
   W[j+len]=v;T[j+len]=T[j]^r.t;
  }
  if(!ok)continue;
  for(int j=len;j<2*len;j++)seen[T[j]]=true;
  for(unsigned x=r.v;x;x&=x-1)ld[__builtin_ctz(x)]++;
  chosen[d]=r;
  bitset<256> old[8];for(int i=0;i<d;i++){old[i]=dom[i];dom[i]=next[i];}
  dom[d]=E;
  vector<Row> C;
  for(size_t j=k+1;j<pool.size();j++)if(!seen[pool[j].t]&&pc(pool[j].v&r.v)<=2)C.push_back(pool[j]);
  if(go(d+1,s,min2,C))return true;
  for(int i=0;i<d;i++)dom[i]=old[i];
  for(unsigned x=r.v;x;x&=x-1)ld[__builtin_ctz(x)]--;
  for(int j=len;j<2*len;j++)seen[T[j]]=false;
 }
 return false;
}
int main(int argc,char **argv){
 for(int i=0;i<256;i++)pc8[i]=pc(i); for(int t=0;t<256;t++)for(int l=0;l<256;l++)par[t][pc8[t&l]&1].set(l);
 int start=argc>1?stoi(argv[1]):0,end=argc>2?stoi(argv[2]):10000;
 unsigned B[8];int count=0;vector<int> lead;
 while(cin>>B[0]){
  for(int j=1;j<8;j++)cin>>B[j];
  int ind=count++; if(ind<start||ind>=end)continue;
  D[0]=0;for(int t=1;t<256;t++)D[t]=D[t&(t-1)]^B[__builtin_ctz(t)];
  int mind=18;odd=false;
  for(int t=1;t<256;t++){mind=min(mind,pc(D[t]));odd|=pc(D[t])&1;}
  if(mind!=6){cerr<<"bad residual "<<ind<<":"<<mind<<"\n";return 2;}
  int col[18]={};bool bad=false;
  for(int j=0;j<18;j++){
   for(int i=0;i<8;i++)col[j]|=((B[i]>>j)&1u)<<i;
   if(!col[j])bad=true;
   for(int i=0;i<j;i++)if(col[i]==col[j])bad=true;
  }
  if(bad)continue;
  vector<Row> small,piv;
  for(int t=1;t<256;t++){
   int need=8-pc(D[t]);if(need<0||need>2)continue;
   int m=18;for(int u=1;u<256;u++)if(u!=t)m=min(m,pc(D[u]&~D[t]));
   if(2*m+8-need<12)continue;
   bitset<256> F;F.set();
   if(need==2){
    for(int u=1;u<256;u++)if(u!=t&&pc(D[u]&~D[t])==3){
     int b=(pc(D[u])&1)^1;
     F&=par[u][b];
    }
    F&=par[t][0];
    if(F.none())continue;
   }
   for(int j=0;j<256;j++)if(pc8[j]==need){
    Row r={D[t]|(unsigned(j)<<18),t,j,need,F};
    if((odd&&j==1)||(!odd&&j==3))piv.push_back(r);
    if(need!=1)small.push_back(r);
   }
  }
  for(const Row &p:piv){
   fill(ld,ld+26,0);for(int j=18;j<26;j++)ld[j]=1;
   for(unsigned x=p.v;x;x&=x-1)ld[__builtin_ctz(x)]++;
   memset(seen,0,sizeof(seen));seen[0]=seen[p.t]=true;W[0]=0;W[1]=p.v;T[0]=0;T[1]=p.t;
   chosen[0]=p;dom[0]=p.F;
   vector<Row> C;for(auto &r:small)if(r.t!=p.t&&pc(r.v&p.v)<=2&&(odd||r.used!=2||r.t>=p.t))C.push_back(r);
   if(go(1,4+p.used,odd?0:p.t,C)){
    cout<<"FOUND "<<ind<<"\n";for(auto r:res)cout<<r<<" ";cout<<"\n";return 0;
   }
  }
  if(ind%10==0){cerr<<ind<<" ";for(long long k:stats)cerr<<k<<",";cerr<<"\n";}
 }
 cout<<"DONE n="<<count<<" range "<<start<<" "<<end<<"\n";for(long long k:stats)cout<<k<<",";cout<<"\n";
}

```
