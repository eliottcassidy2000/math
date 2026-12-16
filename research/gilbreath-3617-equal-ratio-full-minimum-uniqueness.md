# The equal-ratio 3617 full-cover minimum is unique even with overlaps

**Proved by an exhaustive finite certificate.** In the original width-eight equal-filler/scale two-block prefix at p=3617, the unique 451-step minimum is the coset of −6 under the eighth-power subgroup, with the step −6 removed. This is uniqueness of normalized residues, not physical lifts. It closes the overlapping case left by the [disjoint-minimum proof](https://github.com/eliottcassidy2000/math/blob/1016206065fbb6a3594bc91590e5e0876d7e1612/research/gilbreath-full-continuations-multiplicative-tiling-exact-minimum-helly.md), and extends the [first five excess-hit exclusions](https://github.com/eliottcassidy2000/math/blob/5a38ed7475ac8e6962083075060b77c917c50540/research/gilbreath-3617-equal-ratio-four-overlap-exclusion.md). This does not claim uniqueness for other ratios; [one such ratio admits overlapping minima](https://github.com/eliottcassidy2000/math/blob/5441306102e8dbd40fd259f887c56503051e10e4/research/littlewood-gilbreath-overlapping-minima-one-tile-exchange.md).

## Exactly what must be enumerated

The normalized full stencil is {1,…,8}; the backward full prefix tile is the dilation by −6. It is contained in the prefix, hence cannot occur among the optional steps of a minimum. Restore it to make 452 distinct nonzero steps. Their total incidence count is 3616 and every tile hits each of the eight log colors once. Any missed nonzero point belongs to the eight extra prefix points, at offsets −60, −58, −57, −55, −54, −52, −51, −49. Let H be the set of misses there, and Y the multiset of excess incidences. The two have the same size and same per-color multiplicity, and disjoint support. Both may be empty, but otherwise 1≤|H|=|Y|≤8.

At generator 3, the basic tile has log stencil (0,18,1,36,2085,19,2055,54). For every nontrivial character with vanishing stencil sum, the character sums on H and Y must agree. The search uses five exact auxiliary characters whose values depend only on log mod 226, then one additional character in the prime field, x↦x^2595. In a given color each slot modulo 226 has exactly four lifts. For each of all 255 nonempty H, split the ordered color slots into two lists of at most four. Sort all signatures on one side and check each complement signature from the other side, then lift directly. Identical-color slots may be sorted *separately within either list*, since this only permutes an unlabeled multiset. The Bloom table rejects absent signatures only and does not replace the full-key comparison. No assumptions about how many tiles were replaced, which cosets they came from, or whether a multiply covered point has two or more hits are used.

## Exact parity weight closes the finite list

Let A be the log-stencil polynomial and F=X^3616−1 over F₂. The observed parity transcript is the all-ones wheel with the contributions of H and Y toggled. That transcript is a necessary condition for a step mask. The gcd of A and F is G=1+X+⋯+X^7; extended Euclid gives a particular solution, and the kernel consists of toggles of an even number of all-color masks. Thus form the weight-minimizing choice separately in each of the eight log colors, and if the number of selected toggles is odd, pay the smallest single parity-fixing weight change. The exact replay returns:

| Excess incidences | Distinct moment-compatible defect pairs | Least binary step weight |
|---:|---:|---:|
| 1 | 0 | — |
| 2 | 0 | — |
| 3 | 1 | 1734 |
| 4 | 6 | 1734 |
| 5 | 43 | 1680 |
| 6 | 199 | 1678 |
| 7 | 427 | 1686 |
| 8 | 430 | 1688 |

All 1106 listed defect pairs have a binary solution, but no solution is remotely as light as 452. Hence H and Y must both be empty. The restored family therefore is an exact tiling. The perfect-step classification in the linked disjoint proof forces a full color coset: at dyadic orders A vanishes exactly at orders 2,4,8, and at orders with a 113-part it never vanishes because its eight log exponents are distinct mod 113. Thus an exact-tiling mask is constant on log colors and its size forces precisely one color. The restored step −6 fixes that color.

## Replay

Save the two blocks as `search.cc` and `weight.py`. Run `g++ -O3 -std=c++17 search.cc -o search && ./search 1 8 | python3 weight.py`. The longest matching pass uses about 450 MB for its packed tuples. The Python stage checks the final counts and weights. This is a synthetic wheel computation, not a proof of Gilbreath's conjecture or a claim about consecutive prime tapes.

```cpp
#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
constexpr int N=3616,p=3617;
const array<int,5>M={227,227,227,2939,197299};
using V=array<int,5>;
array<V,226>S;
int pv[N],L[p]; vector<int>B[8];
int pos(int x,int q){x%=q;return x<0?x+q:x;}
int pw(int a,int e,int q){int z=1;for(;e;e/=2,a=U(a)*a%q)if(e&1)z=U(z)*a%q;return z;}
U pack(V v){U z=0;for(int i=0;i<5;i++)z=z*M[i]+pos(v[i],M[i]);return z;}
struct In { U key;uint32_t id; };
constexpr U BLM=(1u<<27)-1;
vector<U> bloom((BLM+1)/64);
U hash1(U x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;x^=x>>31;return x;}
bool touch(U k,bool put){U z=hash1(k)&BLM, &v=bloom[z/64], m=1ULL<<(z%64);if(put){v|=m;return 1;}return v&m;}
template<class F> void each(const vector<int>&cs,V start,int sign,F&&cb){
 auto rec=[&](auto&& self,int j,V a,uint32_t id,int last)->void{
  if(j==(int)cs.size()){cb(pack(a),id);return;}
  const auto& b=B[cs[j]]; for(int i=(j&&cs[j-1]==cs[j]?last:0);i<113;i++){
   unsigned x=b[i];
   V v;for(int r=0;r<5;r++)v[r]=a[r]+sign*S[x][r];
   self(self,j+1,v,id|(x<<(8*j)),i);
  }};
 rec(rec,0,start,0,0);
}
U countv(vector<int> cs){U r=1;map<int,int>C;for(int c:cs)C[c]++;
 for(auto [c,k]:C){U v=1;for(int i=1;i<=k;i++)v=v*(112+i)/i;r*=v;}return r;}
int main(int argc,char**argv){
 int low=argc>1?atoi(argv[1]):1,high=argc>2?atoi(argv[2]):8;
 vector<int>E={0,18,1,36,2085,19,2055,54};
 for(int i=0,x=1;i<N;i++,x=x*3%p){pv[i]=x;L[x]=i;}
 vector<int>offs={-60,-58,-57,-55,-54,-52,-51,-49};vector<int>F;
 for(int x:offs)F.push_back(L[x+p]);
 int root[5]={2,2,2,2314,48226},e[5]={85,129,209,76,117};
 for(int j=0;j<5;j++){assert(pw(root[j],N,M[j])==1&&pw(root[j],e[j],M[j])!=1);int v=0;for(int a:E)v=(v+pw(root[j],e[j]*a,M[j]))%M[j];assert(v==0);}
 assert(pw(3,N,p)==1&&pw(3,N/2,p)!=1&&pw(3,N/113,p)!=1&&gcd(2595,N)==1);
 {int v=0;for(int a:E)v=(v+pv[(a*2595)%N])%p;assert(v==0);}
 for(int i=0;i<226;i++)for(int j=0;j<5;j++)S[i][j]=pw(root[j],i*e[j],M[j]);
 for(int c=0;c<8;c++)for(int i=0;i<113;i++)B[c].push_back((c+8*i)%226);
 for(int hmask=1;hmask<256;hmask++){
  int n=__builtin_popcount((unsigned)hmask);if(n<low||n>high)continue;
  vector<int>H,cs;V target={};int targ=0;
  for(int i=0;i<8;i++)if(hmask>>i&1){int h=F[i];H.push_back(h);cs.push_back(h%8);
    for(int j=0;j<5;j++)target[j]+=S[h%226][j];targ=(targ+pv[h*2595%N])%p;}
  sort(cs.begin(),cs.end());vector<int>A,C;U best=UINT64_MAX;
  for(int m=1;m<(1<<n);m++){
   if(__builtin_popcount((unsigned)m)>4||n-__builtin_popcount((unsigned)m)>4)continue;
   vector<int>a,c;for(int i=0;i<n;i++)((m>>i&1)?a:c).push_back(cs[i]);
   U ca=countv(a),cc=countv(c);if(ca>cc)continue;U k=ca*5+cc;
   if(k<best){best=k;A=a;C=c;}
  }
  if(A.empty()){A={cs[0]};C.clear();}
  vector<In>T;T.reserve(countv(A));fill(bloom.begin(),bloom.end(),0);
  each(A,V{},1,[&](U k,uint32_t id){T.push_back({k,id});touch(k,true);});
  sort(T.begin(),T.end(),[](In a,In b){return a.key<b.key;});
  unsigned long long count=0,lifts=0;array<int,8>Y;
  each(C,target,-1,[&](U k,uint32_t right){
    if(!touch(k,false))return;
    auto t=lower_bound(T.begin(),T.end(),k,[](In q,U x){return q.key<x;});
    for(;t!=T.end()&&t->key==k;t++){
      count++;
      auto rec=[&](auto&&self,int i,int a){
       if(i==n){if(a==targ){++lifts;cout<<hmask;for(int j=0;j<n;j++)cout<<' '<<Y[j];cout<<'\n';}return;}
       int j=i<A.size()?i:i-A.size(), color=i<A.size()?A[j]:C[j];
       unsigned id=i<A.size()?t->id:right; int x=(id>>(j*8))&255;
       for(int l=x;l<N;l+=226)if(l%8==color&&find(H.begin(),H.end(),l)==H.end()){
        Y[i]=l;self(self,i+1,(a+pv[(2595*l)%N])%p);}
      };
      rec(rec,0,0);
    }
  });
  cerr<<"mask "<<hmask<<" size "<<n<<" left "<<T.size()<<" right "<<countv(C)<<" aux "<<count<<" lifted "<<lifts<<"\n";
 }
}

```

```python
import sys
N=3616
E=[0,18,1,36,2085,19,2055,54]
A=sum(1<<i for i in E)
F=(1<<N)^1
def div(a,b):
    q=0
    while a.bit_length()>=b.bit_length():
        t=a.bit_length()-b.bit_length()
        a^=b<<t
        q|=1<<t
    return q,a
def mul(a,b):
    c=0
    while b:
        t=b&-b
        b^=t
        c^=a<<(t.bit_length()-1)
    return c
a,b,u,v=F,A,0,1
while b:
    q,t=div(a,b)
    a,b,u,v=b,t,v,u^mul(q,v)
assert a==255
K,r=div(F,a)
assert not r
sol=[]
rem=[]
for j in range(N):
    q,r=div(1<<j,a)
    rem.append(r)
    sol.append(div(mul(u,q),K)[1])
ref=sum(1<<i for i in range(1827%8,N,8))
col=[sum(1<<i for i in range(c,N,8)) for c in range(8)]
H=[314,2857,881,685,1829,1148,629,2302]
# This order is determined from the offsets in the C++ enumeration.
L={pow(3,i,3617):i for i in range(N)}
assert H==[L[x+3617] for x in [-60,-58,-57,-55,-54,-52,-51,-49]]
from collections import defaultdict
cnt=defaultdict(int)
S={}
wght={}
def check(line):
    m,*Y=map(int,line.split())
    key=(m,tuple(sorted(Y)))
    if key in wght:return
    hs=[H[i] for i in range(8) if (m>>i)&1]
    rr=0; W=ref
    for i in hs+Y:rr^=rem[i];W^=sol[i]
    if rr: wght[key]=None;return
    ws=[(W&q).bit_count() for q in col]
    flips=sum(w>226 for w in ws)
    ans=sum(min(w,452-w) for w in ws)
    if flips%2:ans+=min(abs(452-2*w) for w in ws)
    wght[key]=ans
    n=len(Y)
    cnt[n]+=1
    S[n]=min(S.get(n,3616),ans)
    if ans<=452:print("LOW",key,ans,flush=True)
for line in sys.stdin:
    if line.strip():check(line)
print("unique binary-compatible plans by size",dict(cnt))
print("minimum weights",S)
assert dict(cnt)=={3:1,4:6,5:43,6:199,7:427,8:430}
assert S=={3:1734,4:1734,5:1680,6:1678,7:1686,8:1688}
assert len(wght)==1106

```
