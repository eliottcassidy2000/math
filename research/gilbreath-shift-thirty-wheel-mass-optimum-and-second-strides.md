# The densest endpoint-compatible joint wheel is not necessarily the shortest

Both [shortest CRT moduli](https://github.com/eliottcassidy2000/math/blob/8ae0bd46ca3417530a446f0bcf349d663f50f874/research/gilbreath-shift-thirty-joint-23-target-minimum-stride.md) have [only one compatible class](https://github.com/eliottcassidy2000/math/blob/045dba893e0e14e8d579b2f9590884daebbdb057/research/gilbreath-shift-thirty-shortest-stride-unique-residues.md). To draw a different class, one can optimize the fraction of locally endpoint-compatible starts rather than the modulus itself. The distinction is exact on any finite prime wheel containing the bank.

Let ν_p be the number of marked endpoint residues at p, and take the uniform distribution on start classes conditioned on all protected endpoints avoiding all wheel primes. A bank B pins one legal residue at each selected prime. Independence of CRT coordinates gives its exact retained mass
```
                     ∏_(p∈B) 1/(p−ν_p).
```
Thus for this objective replace the price p by p−ν_p. This conditions only on finite modular tests, not primality. At any additional unpinned prime the common factor cancels between the two banks.

| Protected endpoints | Minimum product of legal-class counts | One attaining bank |
|---:|---:|---|
| 11 | 8,411,558,400 | the least-modulus eleven-endpoint bank |
| 12 | 32,646,136,320 | (5,1),(11,9),(13,12),(17,10),(19,8),(23,14),(29,10),(31,20),(37,29),(131,32) |

For twelve endpoints the least-modulus bank instead costs 95,217,897,600 in this metric. The ten-prime mass optimum therefore retains exactly **35/12** as much endpoint-compatible wheel mass as the nine-prime shortest bank. It has parity-inclusive actual stride 46,291,271,221,910, which is larger, so the two objectives genuinely disagree. The lower bound allows every compatible whole bank, not just nine primes. As in the minimal-product proof, an optimum may be taken irredundant and then uses at most 23 primes. For large p the price is p−n and hence strictly increasing; the same replacement in (365,500] cuts off all larger primes and lets the search use generic singleton primes in increasing order. Branching on a live target and the exact product-knapsack relaxation give the certificate below.

## Second distinct moduli and actual starts

Excluding the known optimal product in the same search gives the exact second odd moduli **2,337,610,424,435** and **22,525,517,524,081**. Each fixes one compatible residue vector (use the [full residue census](https://github.com/eliottcassidy2000/math/blob/045dba893e0e14e8d579b2f9590884daebbdb057/research/gilbreath-shift-thirty-shortest-stride-unique-residues.md) with the prime lists below). In the first replace 19 by 23 to cover the one private loss at half-offset 60. In the second the prime sets change 23,47 to 31,41 and the selected residues also move. A minimizer for the second value is irredundant: a redundant odd prime costs at least a factor of three, larger than these candidate ratios to the optimal modulus. Replacing a prime above 500 cannot accidentally give the forbidden first product, whose prime factors are all at most 131. This proves the same cap reduction for the second problem.

| Fresh bank | Parity-inclusive W | CRT start S | Sieve survivors out of first 480 million indices |
|---|---:|---:|---:|
| Second distinct modulus, eleven protected | 4,675,220,848,870 | 1,139,410,341,513 | 1,610 |
| Early substitution candidate, twelve protected | 51,643,869,445,454 | 48,169,514,342,965 | 1,103 |
| Second distinct modulus, twelve protected | 45,051,035,048,162 | 36,417,764,382,157 | 1,131 |
| Most wheel mass, twelve protected | 46,291,271,221,910 | 13,208,119,927,303 | 3,813 |

Tested the **eleven** endpoints on all four. None passed all endpoint primality tests. The four progressions are pairwise disjoint by CRT; overlaps with the [preceding scan](https://github.com/eliottcassidy2000/math/blob/f160e290542ea10f732b57e68b48f78710637a0e/research/gilbreath-shift-thirty-exact-stride-fresh-scan.md) are 19,478,261 for the first and 14,451,613 for the early substitution, zero for the others. Thus this adds 1,886,070,126 starts to that prior scan. Replay the linked scanner with K=20,000,000, R=24, cap 4001 and low=0. The larger survivor count is an observation over the actual searched indices, separate from the exact finite-wheel ratio.

## Executable certificate for the mass optimum

Run `./weight 11 0 8411558400` and `./weight 12 0 95217897600`. The exact certificate visits 1,067,000 and 4,501,448 states. For the second modulus use the code below with the indicated two edits and lifted incumbent (as described below the block).

```cpp
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using M=__uint128_t;
struct O{int p,r,i;uint32_t b;};
struct S{uint32_t m;U a,b;bool operator==(S const&s)const{return m==s.m&&a==s.a&&b==s.b;}};
struct Key{size_t operator()(S const&s)const{return (s.a*0x9e3779b97f4a7c15ULL)^(s.b*0xbf58476d1ce4e5b9ULL)^(s.m*0x94d049bb133111ebULL);}};
const vector<int> H={32,95,161,191,236,242,285,294,312,324,8,20,42,60,75,140,144,152,168,233,272,282,300};
const vector<int> E={0,30,62,99,137,167,215,245,275,305,335,365};
vector<int>P;int costs[100];vector<O>A;vector<int>by[23];vector<O> trace,win;unordered_set<S,Key> seen;
U best;long long nodes=0;int sizeRule;
bool has(int i,U a,U b){return i<64? a>>i&1: b>>(i-64)&1;}
int pc(uint32_t t){return __builtin_popcount(t);}
void go(uint32_t m,U a,U b,U d){
 ++nodes;if(d>=best)return;if(!m){if(!sizeRule||trace.size()==9){best=d;win=trace;}return;}if(sizeRule&&trace.size()==9)return;
 if(!seen.insert({m,a,b}).second)return;
 int g=-1;for(int i=0;i<(int)P.size();i++)if(P[i]>365&&!has(i,a,b)){g=i;break;}
 vector<int> choice;int plus=100000,need=pc(m),capc=sizeRule?9-trace.size():need;U limit=(best-1)/d;
 for(int j=0;j<23;j++)if(m>>j&1){
  vector<int> now;for(int t:by[j])if(!has(A[t].i,a,b)&&(A[t].p<=365||A[t].i==g)&&U(costs[A[t].i])<=limit)now.push_back(t);
  if(now.empty())return;if((int)now.size()<plus){plus=now.size();choice=move(now);}
 }
 int maxv[100]={0};for(O const&o:A)if(!has(o.i,a,b))maxv[o.i]=max(maxv[o.i],pc(m&o.b));
 U zp[24];fill(zp,zp+24,limit+1);zp[0]=1;
 for(int i=0;i<(int)P.size();i++)if(maxv[i])for(int j=need-1;j>=0;j--)if(zp[j]<=limit/costs[i]){
  int k=min(need,j+maxv[i]);zp[k]=min(zp[k],zp[j]*costs[i]);
 }
 if(zp[need]>limit)return;
 if(sizeRule){vector<int> v(maxv,maxv+P.size());sort(v.begin(),v.end(),greater<int>());
   if(accumulate(v.begin(),v.begin()+min((int)v.size(),capc),0)<need)return;}
 sort(choice.begin(),choice.end(),[m](int x,int y){auto a=A[x],b=A[y];return log(costs[a.i])/pc(a.b&m)<log(costs[b.i])/pc(b.b&m);});
 for(int t:choice){auto o=A[t];if(M(d)*costs[o.i]>=best)continue;trace.push_back(o);
   go(m&~o.b,a|(o.i<64?1ULL<<o.i:0),b|(o.i>=64?1ULL<<(o.i-64):0),d*costs[o.i]);trace.pop_back();}
}
int main(int argc,char**argv){
 int n=atoi(argv[1]);sizeRule=atoi(argv[2]);best=stoull(argv[3])+1;
 for(int p=3;p<=500;p+=2){bool f=true;for(int d=3;d*d<=p;d+=2)if(p%d==0)f=false;if(f)P.push_back(p);}
 for(int i=0;i<(int)P.size();i++){int p=P[i];map<uint32_t,int> ar;set<int> V;for(int e=0;e<n;e++)V.insert(E[e]%p);costs[i]=p-V.size();
  for(int r=0;r<p;r++){
   bool ok=true;for(int j=0;j<n;j++)if(E[j]%p==r)ok=false;if(!ok)continue;uint32_t m=0;
   for(int j=0;j<23;j++)if(H[j]%p==r)m|=1U<<j;if(m)ar[m]=r;
  }
  for(auto [m,r]:ar){bool dom=false;for(auto [w,z]:ar)if(w!=m&&(w&m)==m)dom=true;if(dom)continue;
   for(int j=0;j<23;j++)if(m>>j&1)by[j].push_back(A.size());A.push_back({p,r,i,m});}
 }
 go((1U<<23)-1,0,0,1);
 cout<<n<<" "<<sizeRule<<" "<<best<<" "<<nodes<<endl;for(auto o:win)cout<<o.p<<":"<<o.r<<" ";cout<<endl;
}

```

Second modulus edits: replace every cost used by the solver with the corresponding prime itself (equivalently `costs[i]=p`), store a fourth CLI argument `skip=stoull(argv[4])`, and insert `if(d==skip)return;` immediately inside the leaf `if(!m){...`. Run with `11 0 2337610424435 1931069481055` and `12 0 25821934722727 19158209632991`. The second twelve-endpoint bank is (11,9),(13,12),(17,4),(19,8),(29,28),(31,3),(41,13),(101,60),(131,32). The early substitution is (11,9),(13,12),(17,10),(19,8),(29,10),(31,16),(47,3),(101,60),(131,32).
