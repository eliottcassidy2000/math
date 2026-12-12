# Exact minimum guard cap for every gap-16 depth-99 witness

For the [80 depth-99 gap-16 words](https://github.com/eliottcassidy2000/math/commit/3ce76c98b9162d2701a92125ef936483391294c4), allow any number of legal distinct-prime CRT guards and minimize the largest prime used. The exact distribution is:

| Smallest possible largest prime | Shapes in one orientation | Both orientations |
|---:|---:|---:|
| 167 | 19 | 38 |
| 173 | 18 | 36 |
| 179 | 3 | 6 |

Thus the [universal 179 construction](https://github.com/eliottcassidy2000/math/commit/69d06f177da75c3f83cd07f10ce3f0d3809aea2b) is optimal, even with no bound on the number of guards. The three hardest words in the orientation with missing marked residue 6 mod 7 are indices 0, 4, and 5, in the order of the linked bank after filtering that orientation (zero-based). This optimizes the prime cap only: it is not a minimum guard-count or minimum-product result, nor a prime occurrence claim.

## Reduction and exact certificates

Use half-offsets in [0,473]. A guard (p,r) is legal if no marked half-offset is r mod p; it forces divisibility at skipped sites in that class by prescribing the original start to be -2r mod p. Different guards must use different primes. A singleton allowed residue at a prime can always be installed without loss when that prime is below the proposed cap. Reflection x -> 473-x transports all covers and lower certificates to the opposite orientation.

The [certificate data](https://github.com/eliottcassidy2000/math/blob/1519b2ff52e6bdf6e04500c5251a6c3f5da0cb34/05-knowledge/results/data/euclid_gap16_minimum_guard_caps_20261212.json) have one row for each oriented word. Each upper certificate is checked against all 101 marked and 373 skipped sites, including distinctness of its primes. It is sufficient to exclude its immediately preceding prime as a cap.

* **Eighteen lower bounds use exact integer site weights.** Each prime can contribute at most the maximum weight of one of its legal residue classes. The sum of those maxima is strictly below the total demanded weight.
* **Twenty-two lower bounds use an exact weighted Hall search.** Each residual set of sites has a neighbors-in-primes bipartite matching test. If it fails, take the deficient set reached by one augmenting search; some remaining guard must cover two or more sites of that set, or Hall's inequality would be violated. Branch only on those legal classes (or, if fewer, the choices covering the least flexible uncovered site). Uncovered residual masks and used guards are exact integer bitsets. For pruning, use a nonnegative integer site-weight vector. Let the sum of maximum class weights minus the residual site weight be the slack. If the slack is negative, the state is impossible. If a class is worse than its own prime's maximum by more than the slack, choosing it is also impossible. Iterate this with several weight vectors where useful; removing an impossible option preserves all solutions. A matching that covers the remaining sites directly yields distinct-prime guards, so singleton assignments need not be guessed.

A floating-point optimizer helped *find* some upper covers and promising lower-bound weights. None of its infeasibility flags is required by the certificate: every exclusion below is an integer inequality or an exhaustive finite search. The replay explicitly rejects timeouts or node-limit exits rather than treating them as exclusions.

## Replay

Compile the C++ block as `guard_hall` with `g++ -O3 -std=c++17`. Run the Python block with three arguments: the Markdown source of the word bank, the linked certificate JSON, and the path to the compiled solver. The JSON rows consist of word index, upper cap, preceding prime, upper cover, lower-proof type (0 direct weighted; 1 exact search), and the required integer weight data. The C++ leaf and branching code uses only exact integer operations.

```cpp

#include <bits/stdc++.h>
using namespace std; using U=uint64_t;
struct Pair{U a,b; bool operator==(const Pair&x)const{return a==x.a&&b==x.b;}};
struct Hasher{size_t operator()(const Pair&x)const{return x.a*1299709ULL^(x.b*11995408973635179863ULL);}};
struct Guard{int prime; vector<pair<U,int>> z;};
vector<Guard> G;
U elig[64],cur[64]; int W[6][8][256]; int nw; int mu[64]; long long calls,limit=2000000;
unordered_set<Pair,Hasher> fail;
int pop(U x){return __builtin_popcountll(x);}
int next(U& x){int i=__builtin_ctzll(x);x&=x-1;return i;}
bool aborting;
inline int weight(U v,int h){int s=0;for(int i=0;v;i++,v>>=8)s+=W[h][i][v&255];return s;}
vector<pair<int,int>> ans;
U visitedP,visites;
bool augment(int i){
 visites|=1ULL<<i;
 U A=cur[i]&~visitedP;
 while(A){int j=next(A);U p=1ULL<<j;if(visitedP&p)continue;visitedP|=p;
  if(mu[j]<0||augment(mu[j])){mu[j]=i;return true;}}
 return false;
}
bool hall(U s,U a){
 if(!s)return true;
 if(++calls>limit){aborting=true;return false;}
 Pair key{s,a}; if(fail.count(key))return false;
 pair<int,int> spec[64]; int nn=0;
 
 int maxW[6][64],slack[6]; U vv[64]{};
 for(U q=a;q;){int j=next(q);vv[j]=(1ULL<<G[j].z.size())-1;}
 for(int round=0;round<3;round++){
  bool change=false;
  for(int h=0;h<nw;h++){
   slack[h]=-weight(s,h);
   for(U q=a;q;){int j=next(q),v=0;for(U t=vv[j];t;){int k=next(t);v=max(v,weight(G[j].z[k].first&s,h));}maxW[h][j]=v;slack[h]+=v;}
   if(slack[h]<0)return false;
   for(U q=a;q;){int j=next(q);if(maxW[h][j]<=slack[h])continue;
    for(U t=vv[j];t;){int k=next(t);if(maxW[h][j]-weight(G[j].z[k].first&s,h)>slack[h]){vv[j]^=1ULL<<k;change=true;}}
   }
  }
  if(!change)break;
 }
 U ee[64]={}; for(U q=a;q;){int j=next(q);
  for(U t=vv[j];t;){int k=next(t);for(U m=G[j].z[k].first&s;m;){int i=next(m);ee[i]|=1ULL<<j;}}
 }
 const auto legal=[&](int j, U z){for(U t=vv[j];t;){int k=next(t);if(G[j].z[k].first==z)return true;}return false;};

 U t=s;
 while(t){int i=next(t);U x=ee[i];cur[i]=x;if(!x)return false;
  int deg=pop(x);
  if(deg==1){int j=__builtin_ctzll(x);
   for(auto [z,r]:G[j].z)if((z&(1ULL<<i))&&legal(j,z)){
    if(hall(s&~z,a&~x)){ans.emplace_back(G[j].prime,r);return true;}
    return false;
   }}
  spec[nn++]={deg,i};
 }
 if(nn>pop(a)){
  int uniform=0;U pp=a;
  while(pp){int j=next(pp),c=0;for(auto [z,r]:G[j].z)if(legal(j,z))c=max(c,pop(z&s));uniform+=c;}
  if(uniform<nn)return false;
 }
 sort(spec,spec+nn);
 fill(mu,mu+64,-1);
 U H=0,P=0;
 for(int j=0;j<nn;j++){
  visitedP=visites=0;
  if(!augment(spec[j].second)){H=visites;P=visitedP;break;}
 }
 if(!H){
  for(int j=0;j<(int)G.size();j++)if(mu[j]>=0)
   for(auto [z,r]:G[j].z)if(z&(1ULL<<mu[j])){ans.emplace_back(G[j].prime,r);break;}
  return true;
 }
 vector<tuple<int,int,int,U>> M;
 int supply=0;
 while(P){
  int j=next(P),maxc=0;
  for(auto [z,r]:G[j].z)if(legal(j,z)){
   int t=pop(z&H);maxc=max(maxc,t);
   if(t>=2)M.emplace_back(-pop(z&s),j,r,z);
  }
  supply+=maxc;
 }
 if(supply<pop(H))return false;
 if(spec[0].first<(int)M.size()){
  int i=spec[0].second;U x=cur[i];M.clear();
  while(x){int j=next(x);for(auto [z,r]:G[j].z)if((z&(1ULL<<i))&&legal(j,z))M.emplace_back(-pop(z&s),j,r,z);}
 }
 sort(M.begin(),M.end());
 for(auto [k,j,r,z]:M){
  if(hall(s&~z,a&~(1ULL<<j))){ans.emplace_back(G[j].prime,r);return true;}
  if(aborting)return false;
 }
 fail.insert(key);return false;
}
int main(int argc,char** argv){
 if(argc>1)limit=atoll(argv[1]);
 int k,n;cin>>n>>k;
 G.resize(k);for(int i=0;i<k;i++){
  int m; cin>>G[i].prime>>m;
  for(int j=0;j<m;j++){int r;U s;cin>>r>>s;G[i].z.emplace_back(s,r);
   while(s){int t=next(s);elig[t]|=1ULL<<i;}
  }
 }
 cin>>nw; for(int h=0;h<nw;h++){int wt[64];for(int i=0;i<n;i++)cin>>wt[i];for(int i=n;i<64;i++)wt[i]=0;for(int g=0;g<8;g++)for(int i=1;i<256;i++){const int j=__builtin_ctz(i);W[h][g][i]=W[h][g][i&(i-1)]+wt[8*g+j];}}
 bool ok=hall((1ULL<<n)-1,(1ULL<<k)-1);
 cout<<(ok?"yes":aborting?"unknown":"no")<<" "<<calls<<" "<<fail.size()<<endl;
 if(ok)for(auto [p,r]:ans)cout<<p<<" "<<r<<endl;
}

```

```python

import json,re,subprocess,sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from math import prod
# argv: word-bank Markdown, certificate JSON, compiled exact solver.
full=re.findall(r'"([1-8]{100})"',open(sys.argv[1]).read())
def marked(w):
 a=[0]
 for g in w:a.append(a[-1]+int(g))
 return a
X=[marked(w) for w in full];W=[a for a in X if all(2*x%7!=6 for x in a)]
assert len(full)==80 and len(set(full))==80 and len(W)==40
assert {tuple(x) for x in X}=={tuple(x) for x in W}|{tuple(473-u for u in reversed(x)) for x in W}
D=json.load(open(sys.argv[2]))
P=[p for p in range(3,200,2) if all(p%q for q in range(3,int(p**.5)+1,2))]
def replay(row):
 i,cap,prev,Y,typ,weights=row; X=W[i]
 assert cap in P and prev==P[P.index(cap)-1] and max(p for p,r in Y)==cap
 assert len(Y)==len({p for p,r in Y}) and all(p in P for p,r in Y)
 assert all(u%p!=r for u in X for p,r in Y)
 assert all(any(u%p==r for p,r in Y) for u in range(474) if u not in X)
 L=[(p,{u%p for u in X}) for p in P if p<=prev]
 F=[(p,next(i for i in range(p) if i not in S)) for p,S in L if len(S)==p-1]
 U=[u for u in range(474) if u not in X and not any(u%p==r for p,r in F)]
 G=[]
 for p,S in L:
  if len(S)==p-1:continue
  M={}
  for j,u in enumerate(U):
   r=u%p
   if r not in S:M[r]=M.get(r,0)|(1<<j)
  if M:G.append((p,M))
 if not typ:
  assert [u for u,w in weights]==U and all(w>=0 for u,w in weights)
  def weight(m):
   return sum(w for i,(u,w) in enumerate(weights) if m>>i&1)
  assert sum(w for u,w in weights)>sum(max(map(weight,M.values())) for p,M in G)
  return i,cap,'dual',0
 assert all(len(y)==len(U) and all(w>=0 for w in y) for y in weights)
 inp=f'{len(U)} {len(G)}\n'+'\n'.join(f'{p} {len(M)} '+' '.join(f'{r} {z}' for r,z in M.items()) for p,M in G)+'\n'
 inp+=str(len(weights))+'\n'+'\n'.join(' '.join(map(str,x)) for x in weights)+'\n'
 ans=subprocess.check_output([sys.argv[3],'100000000'],input=inp.encode()).decode().split()
 assert ans[0]=='no',(i,prev,ans)
 return i,cap,'Hall',int(ans[1])
if __name__=='__main__':
 with ProcessPoolExecutor(max_workers=8) as e:
  # fixed ordering independent of process completion
  R=list(e.map(replay,D))
 assert len(R)==40
 print(Counter(q for _,q,_,_ in R))
 print(Counter(t for _,_,t,_ in R))
 for z in R:print(*z)

```
