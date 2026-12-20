# Six erasures require at least 30 trace lanes

For the nine-CM design, the unrestricted six-erasure optimum is **30–33**. The upper bound is [Hardy's 33-lane witness](https://github.com/eliottcassidy2000/math/blob/ae7055ca2686505a42f4e801068b45f76f23fb80/research/hardy-elliptic-four-five-erasure-transitive-twenty-seven.md#six-erasures-the-next-transitive-minimum-is-33). This note excludes every 29-lane bank by the unique [19,8,7] residual. The previous [five-erasure optimum](https://github.com/eliottcassidy2000/math/blob/67d856482b0cc2ebd63fb5dba34b8d3721b23844/research/gauss-elliptic-five-erasures-exact-twenty-seven-lanes.md) is 27.

Every nonzero word weighs at least eight at 29 lanes. Words below seven are forbidden. A weight-seven word not among the names would have to be disjoint from the whole named basis. If it were a name, the other eight names would all be supported on its complement of length 22; puncturing another named support would leave dimension seven, distance at least seven, and length at most 15, contradicting the Griesmer bound 17.

Every name has weight 8, 9 or 10 because a dimension-eight distance-seven residual needs length at least 19 by [Li and Shi, Table A6](https://www.mdpi.com/2227-7390/13/15/2491). For a,b,c names of those weights, the incidence count is s=8a+9b+10c; balancing these incidences over 29 lanes gives the minimum overlap sum, while distinct pairs have overlap at most the smaller weight minus seven. The maximum overlap sum is 36+binomial(b+c,2)+binomial(c,2). The resulting profiles, in order, are (0,0,9), (0,1,8), (0,2,7), (0,3,6), (1,0,8). Each has a ten; pin it. Its complement is the unique [19,8,7] code, using the [first-version classification generator](https://zenodo.org/records/15771416), file 19_8_7.2, SHA256 bf9851b689cb8a57f741d26a218470b3b3c30f0398999dbba6597ab6789ea4ac. Its only weights usable by a named exterior row are 7 and 8.

Choose every possible inside support for each exterior selector. Normalize by permutation only among sites having identical earlier membership signatures. This preserves outside selector order. The search is a relaxation: we need neither pairwise distinct lanes at completion nor every possible parity check in mixed cases. For each addition, track both lifts of every subset XOR and test against every named row, keeping the pair-deficit and single-column load ceilings obtained by the same balanced incidence bound. A weight-eight exterior at a two-port row has tight outside words with three surviving exterior sites. Those force exactly four survivors among the eight other inside sites. In all-even profiles this pins the parity on the occupied pair to the exterior parity. In mixed profiles the code uses only the weaker condition that the form vanishes on its own selector, and filters evaluations on independent selected rows; this cannot exclude a real lift.

The five replays respectively reach maximum depths 5,6,5,4,5, never the required eight (depth excludes the pinned ten). Exclusion at 29 also excludes fewer by padding with extra distinct nonzero lanes.

```cpp
#include <bits/stdc++.h>
using namespace std;
int wt(unsigned u){return __builtin_popcount(u);}
using B256=bitset<256>;
const unsigned O=(1u<<19)-1,R=1023u<<19;
const int B[]={524160,16192,116512,186640,223752,242692,322562,367105};
unsigned D[256],W[256];int T[256],ld[29];bool seen[256];
B256 parity[256][2],dom[8];
struct Row{int t,b,w;unsigned x; B256 f;};
Row X[8]; vector<Row>C;
int countleft[3],cap; long long stats[9];int usebit[8];
int paircap(const Row&a,const Row&b){return min(a.w,b.w)-7;}
int bal(int n,int k){int d=n/k,r=n%k;return k*d*(d-1)/2+r*d;}
bool go(int dep,int slack,const vector<const Row*>& C){
 stats[dep]++;
 if(dep==8){for(auto r:X)cout<<r.x<<" ";cout<<R<<"\n";return true;}
 int sig[10]={},lo[10]={};
 for(int j=0;j<10;j++){
  for(int i=0;i<dep;i++)sig[j]|=((X[i].b>>j)&1)<<i;
  for(int k=0;k<j;k++)if(sig[k]==sig[j])lo[j]|=1<<k;
 }
 const int len=1<<dep;
 for(size_t k=0;k<C.size();k++){
  const Row &r=*C[k];if(!countleft[r.w-8]||seen[r.t])continue;
  int s=slack-(r.w-7-wt(r.b));if(s<0)continue;
  bool ok=true;
  for(int i=0;i<dep;i++){s-=paircap(r,X[i])-wt(r.x&X[i].x);if(s<0){ok=false;break;}}
  if(!ok)continue;
  for(int j=0;j<10;j++)if((r.b>>j&1)&&(lo[j]&~r.b)){ok=false;break;}
  if(!ok)continue;
  B256 E=r.f,next[8];
  bool active=wt(D[r.t])==8&&wt(r.b)==2;
  for(int i=0;i<dep;i++){
   next[i]=dom[i];int v=wt(r.b&X[i].b)&1;
   if(usebit[i]){next[i]&=parity[r.t][v];if(next[i].none()){ok=false;break;}}
   if(active){E&=parity[X[i].t][v];if(E.none()){ok=false;break;}}
  }
  if(!ok)continue;
  for(unsigned x=r.x;x;x&=x-1)if(ld[__builtin_ctz(x)]>=cap){ok=false;break;}
  if(!ok)continue;
  for(int j=0;j<len;j++){
   unsigned u=W[j],v=u^r.x;
   if(j&&min(wt(u&~r.x),wt((u^R)&~r.x))<7){ok=false;break;}
   if(wt(v&O)==7&&(!(v>>19)||(v>>19)==1023)){ok=false;break;}
   for(int i=0;i<dep;i++)if(min(wt(v&~X[i].x),wt((v^R)&~X[i].x))<7){ok=false;break;}
   if(!ok)break;
   W[j+len]=v;T[j+len]=T[j]^r.t;
  }
  if(!ok)continue;
  for(int j=len;j<2*len;j++)seen[T[j]]=true;
  for(unsigned x=r.x;x;x&=x-1)ld[__builtin_ctz(x)]++;
  X[dep]=r;usebit[dep]=active;
  B256 old[8];for(int i=0;i<dep;i++){old[i]=dom[i];dom[i]=next[i];}
  dom[dep]=E;countleft[r.w-8]--;
  vector<const Row*> V;
  for(size_t j=k+1;j<C.size();j++)if(!seen[C[j]->t]&&countleft[C[j]->w-8]&&wt(C[j]->x&r.x)<=paircap(*C[j],r))V.push_back(C[j]);
  if(go(dep+1,s,V))return true;
  countleft[r.w-8]++;
  for(int i=0;i<dep;i++)dom[i]=old[i];
  for(unsigned x=r.x;x;x&=x-1)ld[__builtin_ctz(x)]--;
  for(int j=len;j<2*len;j++)seen[T[j]]=false;
 }
 return false;
}
int main(int argc,char **argv){
 int profile=argc>1?atoi(argv[1]):0;
 for(int t=0;t<256;t++)for(int l=0;l<256;l++)parity[t][wt(t&l)&1].set(l);
 for(int t=1;t<256;t++)D[t]=D[t&(t-1)]^B[__builtin_ctz(t)];
 int a=profile==4?1:0,b=profile==4?0:profile,c=9-a-b;
 countleft[0]=a;countleft[1]=b;countleft[2]=c-1;
 int up=36+(b+c)*(b+c-1)/2+c*(c-1)/2,s=8*a+9*b+10*c;
 for(int j=0;j<=9;j++)if(j*(j-1)/2+bal(s-j,28)<=up)cap=j;
 for(int t=1;t<256;t++){
  int wo=wt(D[t]);if(wo>10)continue;
  for(int j=0;j<1024;j++){
   int wi=wt(j),w=wo+wi;if(w<8||w>10||!countleft[w-8]||wi>w-7)continue;
   bool ok=true;
   for(int u=1;u<256;u++)if(u!=t&&2*wt(D[u]&~D[t])+10-wi<14){ok=false;break;}
   if(!ok)continue;
   B256 F;F.set();
   if(wo==8&&wi==2){
    // Full code parity is not fixed in mixed profiles; defer the tight-pair form in those cases.
    if(b==0)for(int u=1;u<256;u++)if(u!=t&&wt(D[u]&~D[t])==3)F&=parity[u][wt(D[u])&1];
    F&=parity[t][0];
   }
   if(F.any())C.push_back({t,j,w,D[t]|(unsigned(j)<<19),F});
  }
 }
 vector<const Row*> Q;for(auto &r:C)Q.push_back(&r);
 for(int i=19;i<29;i++)ld[i]=1;
 seen[0]=true;
 bool found=go(0,up-bal(s,29),Q);
 cout<<profile<<":"<<cap<<":"<<found<<" ";
 for(auto z:stats)cout<<z<<",";cout<<"\n";
}

```

Run the executable with profile argument 0,1,2,3,4. Expected depth counts (including depth zero):
 
    1,130,5112,112970,895768,609984,0,0,0
    1,260,16023,473354,5075992,3472416,2880,0,0
    1,260,19734,451436,2502904,807552,0,0,0
    1,104,2334,17636,10080,0,0,0,0
    1,260,4806,86564,364168,89856,0,0,0
