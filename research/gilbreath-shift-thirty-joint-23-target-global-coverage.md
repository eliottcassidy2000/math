# The joint 23-site repair costs two live sites at cap 73

The [two-near-miss minimum-bank theorem](https://github.com/eliottcassidy2000/math/blob/f2eda3ed6ee7fcfeadccd029c82f283ee949f165/research/gilbreath-shift-thirty-both-near-miss-nine-prime-bank.md) counts primes needed to kill two disjoint target masks. [The flexible ten-target repair](https://github.com/eliottcassidy2000/math/blob/301d56bd6a5231fe2a15b6ac299b291993359aa1/research/gilbreath-shift-thirty-flexible-targets-single-residue-cap73.md) establishes a one-site full-window premium for the first mask. We now minimize *all* live interior sites subject to clearing *both* masks on one fresh wheel. The complete conditional frontier is:

| Cap | Protect eleven: live sites (physical classes) | Protect twelve: live sites (physical classes) |
|---:|---:|---:|
| 43 | 77 (2) | 85 (1) |
| 59 | 61 (1) | 69 (8) |
| 67 | 54 (1) | 61 (6) |
| 73 | 47 (2) | 53 (7) |

The unrestricted cap-73 minima are 45 and 51, so both joint repairs cost two. The equality is not obtained by adding independent premiums or pinning a minimum-size bank. The two concrete optimal cap-73 vectors, in successive odd prime order, are
```
11: 1 1 3 1 3 9 18 19 8 14 20 12 11 32 35 34 50 17 39 63
12: 1 1 3 10 12 4 18 14 9 23 33 36 42 8 29 47 44 48 24 20
```
These are excluded half-offset residues r; set the fresh start to −2r modulo p and to odd parity. They do not preserve the prime endpoints of any old hit.

**Exact exhaustion.** At each prime enumerate every endpoint-legal residue. Maintain two masks: the full remaining interior, and a separate 23-bit target mask. The suffix oracle on the latter is exact: some allowed residue mask must reduce the needed set to one completable by the remaining primes. Equal and dominated masks are removed only inside that Boolean oracle (not in enumeration of actual residue choices or class counts). If the prefix survives, bound future full-window coverage above by the sum of each remaining prime's best currently live contribution. For the current prime only, this maximum ignores options that the exact suffix oracle rejects. Both bounds are safe for ties, so the search counts every attaining physical residue vector. The cap-73 search visits 2,317,756 and 1,721,670 full-window prefix nodes. The code has no random pruning and initial bounds are larger than the attained values.

```cpp
#include <bits/stdc++.h>
using namespace std;using U=uint64_t; using Mask=array<U,6>;
struct O{int r;uint32_t tm;Mask m;};
vector<int> P={3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73},T={32,95,161,191,236,242,285,294,312,324,8,20,42,60,75,140,144,152,168,233,272,282,300};
vector<O> A[20];vector<uint32_t> tos[20];uint32_t futureMask[21];unordered_map<uint32_t,bool> memo[21];
int best,k,nopt=0;long long nodes=0;int ids[20],win[20];
bool can(int i,uint32_t N){if(!N)return true;if(N&~futureMask[i])return false;
 auto f=memo[i].find(N); if(f!=memo[i].end())return f->second;
 for(auto v:tos[i])if(can(i+1,N&~v))return memo[i][N]=true;
 return memo[i][N]=false;
}
int gain(Mask const &a,Mask const &b){int s=0;for(int j=0;j<6;j++)s+=__builtin_popcountll(a[j]&b[j]);return s;}
void go(int i,Mask const&M,uint32_t N,int rem){++nodes;if(i==k){if(N)return;if(rem<best)best=rem,nopt=0;if(rem==best){nopt++;copy(ids,ids+k,win);}return;}
 int zs=0,ms=0;vector<int> d(A[i].size(),0);for(int j=i;j<k;j++){
  int m=0;for(int l=0;l<(int)A[j].size();l++){const O&o=A[j][l];if(j==i&&!can(i+1,N&~o.tm)){d[l]=-1;continue;}
    int a=gain(M,o.m);if(i==j)d[l]=a; m=max(m,a);
  }zs+=m;if(j==i)ms=m;
 }
 if(rem-zs>best)return;
 for(int l=0;l<(int)A[i].size();l++)if(d[l]>=0&&rem-zs+ms-d[l]<=best){
  const O&o=A[i][l];Mask V;for(int j=0;j<6;j++)V[j]=M[j]&~o.m[j];ids[i]=o.r;
  go(i+1,V,N&~o.tm,rem-d[l]);
 }
}
int main(int argc,char **argv){int L=atoi(argv[1]),cap=atoi(argv[2]);best=atoi(argv[3]);
 vector<int>E={0,30,62,99,137,167,215,245,275,305,335,365},H;E.resize(L);Mask R{};for(int h=1;h<E.back();h++)if(find(E.begin(),E.end(),h)==E.end())H.push_back(h);
 for(int j=0;j<(int)H.size();j++)R[j/64]|=1ULL<<(j%64);
 k=upper_bound(P.begin(),P.end(),cap)-P.begin();
 for(int i=0;i<k;i++)for(int r=0;r<P[i];r++){
  int p=P[i];bool valid=true;for(int e:E)if(e%p==r)valid=false;if(!valid)continue;
  O o{};o.r=r;for(int j=0;j<(int)H.size();j++)if(H[j]%p==r)o.m[j/64]|=1ULL<<(j%64);
  for(int j=0;j<(int)T.size();j++)if(T[j]%p==r)o.tm|=1U<<j;
  A[i].push_back(o);tos[i].push_back(o.tm);
 }
 for(int i=k-1;i>=0;i--){
  futureMask[i]=futureMask[i+1];auto v=tos[i];tos[i].clear();for(auto a:v){futureMask[i]|=a;bool dominated=false;for(auto b:v)if(a!=b&&(a&b)==a)dominated=true;if(!dominated)tos[i].push_back(a);}
  sort(tos[i].begin(),tos[i].end());tos[i].erase(unique(tos[i].begin(),tos[i].end()),tos[i].end());
  sort(tos[i].begin(),tos[i].end(),[](auto a,auto b){return __builtin_popcount(a)>__builtin_popcount(b);});
 }
 uint32_t T0=(1U<<T.size())-1;
 if(can(0,T0))go(0,R,T0,H.size());
 cout<<L<<" "<<cap<<" "<<best<<" "<<nopt<<" "<<nodes<<endl;
 for(int i=0;i<k;i++)cout<<win[i]<<" ";cout<<endl;
}

```

Replay with `g++ -O3 joint.cpp -o joint`, then run `./joint 11 CAP 90` and `./joint 12 CAP 100` for each of the displayed caps. For a prime search the width-extended wheel is a choice of fresh CRT vectors, not a proof that any such vector contains a start with the required prime endpoints or no other prime.
