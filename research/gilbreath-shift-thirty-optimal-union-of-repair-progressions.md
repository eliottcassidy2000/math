# Exact best unions of fresh repair progressions

A [single endpoint-conditioned class](https://github.com/eliottcassidy2000/math/blob/07f5d486e41ee013abc5dff06dc74bc2021a1742/research/gilbreath-shift-thirty-wheel-mass-optimum-and-second-strides.md) has local mass 1/C, where C is the product of each chosen prime's number of allowed endpoint residues. [Euler found a second physical class on the twelve-endpoint mass-optimal prime list](https://github.com/eliottcassidy2000/math/blob/866e1256e7270c8817232b326b334b1bdeb04783/research/gilbreath-shift-thirty-mass-optimum-unsearched-sibling.md). The new result is a global optimization of the **union mass**, not a count just on that list. All classes still clear the 23 named near-miss sites.

- Eleven endpoints: there is only one best class, with cost C=8,411,558,400 (modulo adding primes with only one allowed residue). The second-best individual cost is 14,019,264,000=(5/3)C, again one class. They overlap, and the **best two-class union has mass 23/(15C)**, not 8/(5C) from adding the separate masses.
- Twelve endpoints: there are exactly two best classes of cost C=32,646,136,320 and exactly two next classes of cost 35,064,368,640=(29/27)C. All four are pairwise disjoint, so **the best four-class union has mass 112/(29C)**. This also identifies the best two- and three-class sums on this horizon.

To get the eleven-endpoint runner-up, take the best vector and replace (19,3) by (23,14). It overlaps the best on every shared prime, and conditionally on the runner-up, membership in the best fixes the remaining mod-19 coordinate, which has nine eligible values. Thus its incremental mass is (8/9)·3/(5C). A pair omitting the optimum has mass at most 6/(5C), so cannot win. Any alternative second class with cost above 15,771,672,000 cannot match that increment even if disjoint. The exact low-cost search rules out other candidates within this cutoff. On the twelve-endpoint side the two next vectors use the following common prime list and are disjoint from both best vectors:
```
(5,1),(11,9),(13,12),(17,4),(19,8),(23,14),(29,28),(31,3),(41,13),(131,32)
(5,1),(11,9),(13,12),(17,10),(19,8),(23,2),(29,10),(31,20),(41,19),(131,32)
```
The first of those two costs more in modulus than some alternatives; the conclusion here is only about finite local probability.

**Completeness for the union objective.** Exhaust by forward branching on an uncovered target with the integer product bound from the earlier mass theorem. Fix the free mod-3 and mod-7 selections at the outset, since they are automatic under the conditioning. Every other prime costs at least two. A paid redundant prime can be removed to lower cost; since each displayed cutoff is less than twice the best cost there are no such primes within the searched band. In particular every paid prime in the band has a private target and there are at most 23. Large primes above 365 all behave as interchangeable singletons in the coverage search; take them in smallest available order. Replacing a singleton by a smaller one above 365 preserves compatibility with whichever optimal listed class one is comparing against, because none of those listed primes is large. So for the eleven-endpoint union proof any omitted choice of larger singleton could only lower its incremental mass relative to the optimum. This justifies the cutoff and generic rule even for the union problem. For the twelve-endpoint cost tiers it suffices that replacements strictly lower cost without moving the paid support to the listed all-small optimum. Once eligible prime sets are identified, enumerate physical residues **without** dominance, using the sibling source's replay with each listed factorization. Exact small integer products control pruning; floating logs only sort search order.

**Fresh scans with the free primes already built in.** Since p=3 and p=7 each give just one eligible class, adding them to the physical progression lets us skip 20 out of every 21 of the old progression indices immediately and costs no conditioned wheel mass. The six actual runs below test the eleven endpoints on the best and next classes from both horizons. The 480m-index scans on the three best classes follow the earlier raw scans on the same classes. The separate raw scan of the sibling at 40,651,942,447,703 had 3,804 sieve survivors in 480m indices and no endpoint hit; it is *not counted again* below.

| Wheel | Saturated stride | Saturated base | First index | Indices | Small-prime survivors |
|---|---:|---:|---:|---:|---:|
| 11 best | 81104918204310 | 27158030717833 | 21333333 | 480000000 | 46071 |
| 12 best, first | 972116695660110 | 707577188255953 | 22857143 | 480000000 | 80356 |
| 12 best, sibling | 972116695660110 | 781312281998263 | 22857143 | 480000000 | 80575 |
| 11 runner-up | 98179637826270 | 5814631190383 | 22857143 | 200000000 | 13889 |
| 12 next, first | 1077210392488230 | 559634240733583 | 20074534 | 200000000 | 34360 |
| 12 next, second | 1077210392488230 | 803532302751193 | 0 | 200000000 | 34481 |

Only the two eleven-endpoint rows overlap, in 10,526,315 tested starts (solve the common CRT and intersect their finite ranges). So this batch has **2,029,473,685 distinct starts**, before cross-batch deduplication, and no eleven-endpoint hit among the 289,732 survivor evaluations. Replay the [prior C++ screen](https://github.com/eliottcassidy2000/math/blob/f160e290542ea10f732b57e68b48f78710637a0e/research/gilbreath-shift-thirty-exact-stride-fresh-scan.md) using block width 20,000,000, cap 4001, the indicated low index, and 24 or 10 rows. This is not a theorem on whether either shift-30 packet exists.

## Integer cutoff replay

Build the following and run `./band 11 0 15771672000` and `./band 12 0 35064368640`. Outputs list eligible paid prime sets; canonicalize duplicates before rereading physical residues.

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
 ++nodes;if(d>=best)return;if(!m){if(!sizeRule||trace.size()==9){if(d<best){cout<<d<<":";vector<int> ret;for(auto o:trace)ret.push_back(o.p);sort(ret.begin(),ret.end());for(int i:ret)cout<<i<<",";cout<<endl;}}return;}if(sizeRule&&trace.size()==9)return;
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
 uint32_t root=(1U<<23)-1;U bits=0;for(int i=0;i<(int)P.size();i++)if(costs[i]==1){bits|=1ULL<<i;for(O const&o:A)if(o.i==i)root&=~o.b;}
 go(root,bits,0,1);
 cout<<n<<" "<<sizeRule<<" "<<best<<" "<<nodes<<endl;for(auto o:win)cout<<o.p<<":"<<o.r<<" ";cout<<endl;
}

```
