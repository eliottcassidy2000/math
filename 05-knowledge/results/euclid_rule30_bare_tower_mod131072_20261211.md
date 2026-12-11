# The bare Rule 30 tower reads 17 clock bits

The infinite one-vertex delayed tournament intrinsically recovers all birth labels 0 through 42 and every chronological residue modulo **131,072**. This extends the [intrinsic mod-256 hierarchy](euclid_rule30_bare_tower_mod256_20261211.md). The new step uses graph-defined unions of marked classes, not an assumption that every refined time residue has already been named. Full rigidity remains open.

## A bootstrapping rule on partial clock signatures

Assume the bare graph already knows residues mod P=256 and some finite set of ordered anchors. The vector consisting of the known residue and the directions of spokes from these fixed anchors defines intrinsic classes. At every late vertex the vector equals a code of its time phase t=v−1, computable by the exact right-register orbit. Finitely many early exceptions to a code do not alter whether a vertex has finite outdegree or indegree into its class.

For candidate i<P, only vertices i+kP, k>=1, can be confused with it. If its bit is 1 at *every* time phase having a certain signature, it has finite indegree from that signature class. Suppose the class contains a phase t0 with 2t0<i+P. Then every competing address has bit 0 at t0: at time t0 the seeded finite support ends at right-register index 2t0. Pure periodicity repeats that failure arbitrarily late, so all competing vertices have infinite indegree into the class. This recovers i. The dual test groups the signature classes on which i always reads zero. For every competing address show one 1 in this union at some phase, using the left rim; repeat it periodically to force infinite outdegree. The dual is needed for anchor 40 in the short certificate below.

## Exact certificates

The mod-256 classes at residues 38 and 144 first distinguish anchors 26 and 28, respectively, within their own mod-256 source classes: each named anchor has finite outdegree into the indicated receiving class, while every other source in its residue has infinite outdegree there. These two tests already produce 874 distinct time signatures. The successive bootstrapping steps are:

| Input signature count | Newly fixed labels | First-hitting phase for finite indegree, or left check |
|---:|---|---|
|874|24,25,27,30,31,32,33,35|21,29,18,28,28,27,28,52|
|6002|29,34,38,40|15,19,21; left witness for 40|
|27888|36,37,39,42|23,23,30,36|
|98280|41|23|
|131072|none needed|all labels through 42 fixed; no time aliases|

In the left tests, write every candidate as i'=2s-g. Use the 16,384-bit left register, which has equality at times 21,922 and 21,954. By determinism it repeats with period dividing 32 thereafter. The time signatures repeat with period 131,072, so larger s can be reduced to one additional interval of that length, preserving both the source residue and all the witness phases. Each finite test hits inside the 16,384-bit window. For 40, the largest needed delay j=t-s is 3418.

## Replays (C++17)

The first two anchors use the single-class version. Compile and run with arguments `256 16384 24 28`; in rows 26 and 28 check that residues 38 and 144 respectively are printed.

```cpp
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <algorithm>
using namespace std;
int main(int ac,char**av){
 if(ac!=5)return 2;
 int P=atoi(av[1]),W=atoi(av[2]),imin=atoi(av[3]),imax=atoi(av[4]),Q=W/64;
 if(P%32||W%64||imax>=62||imin<1)return 3;
 vector<uint64_t> rows; int pre=-1,T=0;rows.resize(Q);rows[0]=1;
 for(T=1;T<4*W;T++){
   rows.resize((T+1ull)*Q);
   const uint64_t *a=rows.data()+1ull*(T-1)*Q;uint64_t *b=rows.data()+1ull*T*Q;
   uint64_t p=0;for(int z=0;z<Q;z++){auto x=a[z];b[z]=((x<<2)|(p>>62)) ^ (((x<<1)|(p>>63))|x);p=x;}
   if(T>=32&&!memcmp(b,b-32ull*Q,8*Q)){pre=T-32;break;}
 }
 if(pre<0)return 4;
 printf("P%d W%d transitive-to-lag-32 at t%d, pre %d\n",P,W,T,pre);fflush(stdout);
 auto getrow=[&](int t){if(t>=T)t=pre+(t-pre)%32;return rows.data()+1ull*t*Q;};
 uint64_t x=1,m=(1ull<<(imax+1))-1;int t=0;vector<vector<bool>> H(imax+1,vector<bool>(P));
 do{unsigned rr=(t+1)%P;uint64_t y=x&~1ull;while(y){unsigned i=__builtin_ctzll(y);H[i][rr]=1;y&=y-1;}x=(x^((x<<1)|(x<<2)))&m;t++;
 if(t>25000000)return 5;}while(x!=1||t%P);
 printf("right period with phase multiple: %d\n",t);fflush(stdout);
 for(int i=imin;i<=imax;i++){
   vector<int> b(P);int g=i&1,s0=(i+g)/2,n=0;
   for(int s=s0+P/2;s<pre+P+P/2;s+=P/2){
    vector<bool> seen(P);n++;
    for(int j=0;2*j+g<W;j++){int k=2*j+g;if((getrow(s+j)[k/64]>>(k%64))&1)seen[(s+j+1)%P]=1;}
    for(int r=0;r<P;r++)if(!seen[r])b[r]++;
   }
   printf("%d checked %d s =",i,n);for(int r=0;r<P;r++)if(!b[r]&&!H[i][r])printf(" %d",r);
   puts("");fflush(stdout);
 }
}
```

The remaining anchors use the joint-signature version. Compile and run with `256 16384 24 42`. The reported exact 131,072 distinct phases cover the whole pure periodic orbit of the right register through bit 42, and there are no unnamed early vertices, so the class labels apply to every vertex.

```cpp
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <unordered_map>
using namespace std;
int main(int ac,char**av){
 if(ac!=5)return 2;
 int P=atoi(av[1]),W=atoi(av[2]),imin=atoi(av[3]),imax=atoi(av[4]),Q=W/64;
 if(P%32||W%64||imax>=62||imin<1)return 3;
 vector<uint64_t> rows; int pre=-1,T=0;rows.resize(Q);rows[0]=1;
 for(T=1;T<4*W;T++){
   rows.resize((T+1ull)*Q);
   const uint64_t *a=rows.data()+1ull*(T-1)*Q;uint64_t *b=rows.data()+1ull*T*Q;
   uint64_t p=0;for(int z=0;z<Q;z++){auto x=a[z];b[z]=((x<<2)|(p>>62)) ^ (((x<<1)|(p>>63))|x);p=x;}
   if(T>=32&&!memcmp(b,b-32ull*Q,8*Q)){pre=T-32;break;}
 }
 if(pre<0)return 4;
 printf("P%d W%d transitive-to-lag-32 at t%d, pre %d\n",P,W,T,pre);fflush(stdout);
 auto getrow=[&](int t){if(t>=T)t=pre+(t-pre)%32;return rows.data()+1ull*t*Q;};
 uint64_t x=1,m=(1ull<<(imax+1))-1;int t=0;
 vector<uint64_t> R;
 do{R.push_back(x);x=(x^((x<<1)|(x<<2)))&m;t++;if(t>4000000)return 5;}while(x!=1||t%P);
 vector<int> A={26,28};printf("right period %d\n",t);fflush(stdout);
 for(int cycle=0;cycle<8;cycle++){
  vector<int> C(t);unordered_map<uint64_t,int>D;
  for(int j=0;j<t;j++){uint64_t k=j%P;for(int i:A)k=2*k+((R[j]>>i)&1);auto [p,b]=D.emplace(k,D.size());C[j]=p->second;}
  int K=D.size();printf("iter %d classes %d:",cycle,K);
  vector<int> add;
  for(int i=imin;i<=imax;i++){
   if(find(A.begin(),A.end(),i)!=A.end())continue;
   vector<uint8_t> H(K,0);for(int j=0;j<t;j++)H[C[j]]|=(R[j]>>i)&1?2:1;
   int g=i&1,s0=(i+g)/2,lim=pre+t+P/2;
   int inbound=-1,mj=0;
   for(int j=0;j<t&&2*j<i+P;j++)if(H[C[j]]==2){inbound=j;break;}
   if(inbound>=0){add.push_back(i);printf(" %d(in%d)",i,inbound);continue;}
   if(find(H.begin(),H.end(),1)==H.end())continue;
   bool pass=true;
   for(int s=s0+P/2;s<lim;s+=P/2){
    int j=0;for(;2*j+g<W;j++){int k=2*j+g;
      if(H[C[(s+j)%t]]==1&&((getrow(s+j)[k/64]>>(k%64))&1))break;}
    if(2*j+g>=W){pass=false;break;}mj=max(mj,j);
   }
   if(pass){add.push_back(i);printf(" %d(out%d)",i,mj);}
  }
  puts("");fflush(stdout);if(add.empty())break;
  for(int i:add)A.push_back(i);
 }
}
```
