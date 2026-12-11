# Independent radical-4290 signed-row projection certificate

This confirms the last case in the [five-prime primary Schur classification](https://github.com/eliottcassidy2000/math/commit/9e8eaaab33d515caeb41f3fb813a2aeb89446938). For a nonzero mixed chart with retained core B=330 and new prime R=13, an independent capped signed-row computation gives physical cost at least **4467**, above the stable budget **4290**. This is not an assertion that 4467 is the exact uncapped optimum. The mathematical classification was already closed by the cited proof.

Normalize the physical center to zero in the circular relaxation (the sum of circular distances is concave between consecutive integer centers). Rotation permutes rows and multiplies all normalized readings by the same root. The R rows each supply one representation of the same nonzero value in the B-th cyclotomic field, with roots normalized as powers of one primitive B-th root.

If a chart were within budget BR, some row would cost at most B. Enumerate all such cheap pivot representations, identifying an overall ± sign. Project their values into the prime field of size 600002371 using 426081561 as primitive 330th root. There were 16,390,436 distinct nonzero residues up to sign. None of the nonempty cheap pivot supports had zero image; the replay includes an exact integer coefficient reduction for any such candidate. Thus every genuine nonzero within-budget chart appears on the list. For a residue on the list, enumerate each row's signed supports through cost 440, retain the minimum row cost, and charge 441 if no representation was found. Projection collisions can only make these minima smaller. The exact minimum of the resulting 13-row sums is 4467 (in the unit residue class). As a control, cap 410 yields only 4257 and does not certify the result.

The modulus and root order are verified by the replay. The allocation is dense in field residues and takes about 1.8 GB of virtual memory. Inputs and output are exact integers. The exclusion is valid even if distinct true readings collide away from zero, since the zero check is needed only at the cheap pivot and all other collisions relax the cost.

```cpp
#include <vector>
#include <array>
#include <cstdint>
#include <cstdio>
#include <algorithm>
#include <cstdlib>
using namespace std;
constexpr unsigned M=330,R=13,P=600002371,ROOT=426081561,DEG=80;
static constexpr int phi[DEG+1]={1,-1,1,0,0,1,-1,1,0,0,0,1,-1,1,0,-1,2,-2,1,0,-1,1,-1,0,0,0,-1,1,-1,0,1,-2,2,-2,1,0,-1,1,-1,1,-1,1,-1,1,-1,0,1,-2,2,-2,1,0,-1,1,-1,0,0,0,-1,1,-1,0,1,-2,2,-1,0,1,-1,1,0,0,0,1,-1,1,0,0,1,-1,1};
static uint32_t *sumv;
static uint16_t *low;
static unsigned powers[M];

static int co[M][DEG];
struct Site{int cost;unsigned res,value;};
static vector<Site> pool;
static vector<unsigned> touched;
static unsigned zeros=0,bad=0;
static unsigned long long leaves=0;
static array<int,100> sel{};
static void check_zero(int depth){
 zeros++;
 int c[DEG]={0};
 for(int i=0;i<depth;i++){
  int t=sel[i],x=abs(t)-1,sign=t>0?1:-1;
  for(unsigned j=0;j<DEG;j++)c[j]+=sign*co[x][j];
 }
 for(auto v:c)if(v){bad++;break;}
}
template<bool CHEAP> static void rec(int i,int spent,unsigned h,int depth,int cap){
 if(depth){
  const unsigned k=min(h,P-h);
  if constexpr(CHEAP){
   if(k)sumv[k]=1;else check_zero(depth);
  }else if(k&&sumv[k]){
   if(!low[k]){low[k]=spent+1;touched.push_back(k);}
   else if(low[k]>(unsigned)(spent+1))low[k]=spent+1;
  }
 }
 for(;i<(int)pool.size();i++){
  auto t=pool[i];int z=spent+t.cost;if(z>cap)break;
  unsigned a=h+t.value;if(a>=P)a-=P;
  if constexpr(CHEAP)sel[depth]=t.res+1;
  rec<CHEAP>(i+1,z,a,depth+1,cap);
  if(depth){
   unsigned b=h+P-t.value;if(b>=P)b-=P;
   if constexpr(CHEAP)sel[depth]=-(int)(t.res+1);
   rec<CHEAP>(i+1,z,b,depth+1,cap);
  }
 }
}
static void mk(int r,int cap){
 pool.clear();
 for(int x=-cap;x<=cap;x++)if((x-r)%int(R)==0){
  unsigned j=(x%int(M)+M)%M;pool.push_back({abs(x),j,powers[j]});
 }
 sort(pool.begin(),pool.end(),[](Site a,Site b){return a.cost<b.cost||(a.cost==b.cost&&a.res<b.res);});
}
int main(int ac,char**av){
 int cap=ac>1?atoi(av[1]):390;
 powers[0]=1;co[0][0]=1;
 for(unsigned i=1;i<M;i++){
  powers[i]=(uint64_t)powers[i-1]*ROOT%P;
  int top=co[i-1][DEG-1];
  for(unsigned j=0;j<DEG;j++)co[i][j]=(j?co[i-1][j-1]:0)-top*phi[j];
 }
 auto pow=[](unsigned a,unsigned n){unsigned v=1;for(;n;n>>=1,a=(uint64_t)a*a%P)if(n&1)v=(uint64_t)v*a%P;return v;};
 for(unsigned d=2;d*d<=P;d++)if(P%d==0)abort();
 if(pow(ROOT,M)!=1)abort();for(unsigned q:{2,3,5,11})if(pow(ROOT,M/q)==1)abort();
 sumv=(uint32_t*)calloc(P/2+1,sizeof(uint32_t));low=(uint16_t*)calloc(P/2+1,sizeof(uint16_t));
 if(!sumv||!low)abort();
 for(unsigned r=0;r<R;r++){mk(r,M);rec<true>(0,0,0,0,M);printf("cheap %u zero %u bad %u\n",r,zeros,bad);fflush(stdout);}
 if(bad)return 2;
 for(unsigned r=0;r<R;r++){
  mk(r,cap);touched.clear();rec<false>(0,0,0,0,cap);
  for(unsigned k:touched){sumv[k]+=cap+2-low[k];low[k]=0;}
  printf("row %u hits %zu\n",r,touched.size());fflush(stdout);
 }
 unsigned best=0,num=0,key=0;for(unsigned j=1;j<=P/2;j++)if(sumv[j]){num++;if(sumv[j]>best)best=sumv[j],key=j;}
 printf("B %u R %u cap %d candidates %u zero %u bad %u lower %u key %u\n",M,R,cap,num,zeros,bad,R*(cap+1)+1-best,key);
}

```
