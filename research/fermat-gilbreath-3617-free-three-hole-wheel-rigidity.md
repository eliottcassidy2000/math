# No one-, two-, or three-hole near-tiling on the whole 3617 wheel

**Exact finite result.** Let (T=\{1,\ldots,8\}\subset\mathbf F_{3617}^{\times}). Take any multiset of 452 nonzero steps, each contributing one dilate of (T). There are either no uncovered nonzero addresses or at least **four**. In the zero-hole case the steps are exactly one log-color class (a coset of the eighth powers), each used once. There is no assumption about a two-block prefix, where the missing addresses sit, or how many steps differ from a reference. For two and three holes, the smallest binary preimages surviving the exact moment filters weigh **1696** and **1658**, respectively, more than the total available multiplicity 452.

The motivating [41-replacement certificate](https://github.com/eliottcassidy2000/math/blob/9b6b1a553651bbf48abe888498bcfb697955ae1d/research/gilbreath-3617-pin-prefix-holes-excludes-40.md) investigates the same fixed equal-ratio prefix as the [complete uniqueness certificate](https://github.com/eliottcassidy2000/math/blob/ee7c523bc92c4f383b1c50dbb0f57fab84420555/research/gilbreath-3617-equal-ratio-full-minimum-uniqueness.md). I ran the latter end to end and reproduced its 1,106 candidates and minimum weight 1678. The new result **drops the fixed-prefix constraint** and counts missing points, not replacements. The four-hole bound is sharp by the known single exchange below. This makes no claim about consecutive primes.

## Certificate

Use discrete log in base 3, with (N=3616). The eight tile exponents (E=(0,18,1,36,2085,19,2055,54)) are a transversal mod 8. Every address is supposed to occur once, so the set (H) of missing addresses and the **multiset** (Y) of extra incidences have the same count in each color, and disjoint support. At every nontrivial multiplicative character annihilating the tile they have identical moments. The prime-field moment (3^{2595j}) alone excludes one hole because 2595 is coprime to 3616.

For two or three holes, translate the log wheel so one hole is 0. This does not assume any extra incidence has a specified location. The five auxiliary moments factor through log modulo 226. First match coarse sums (allow repeated coarse entries even within H), then lift both sides to actual addresses and match the complete eight-color incidence vector and the prime-field moment. For triples, tabulate all coarse hole pairs with 0 adjoined and scan each unordered coarse excess triple. Reject duplicates only in H and reject intersections of H with Y. The normalized census is:

| Holes | Moment-compatible defect records | Minimum binary preimage weight |
|---:|---:|---:|
| 1 | 0 | — |
| 2 | 9 | 1696 |
| 3 | 166164 | 1658 |

To lift parity, take (A=\sum_{j\in E}X^j\) modulo (F=X^{3616}-1\) over \(\mathbf F_2\). The gcd is (G=1+X+\cdots+X^7\). The kernel is exactly the seven-dimensional space of even combinations of full log-color masks: each single color convolves to the all-ones wheel, and the masks are independent. Start with one reference color and add a preimage of the XOR of the two defect multisets, built by extended Euclid. In each log-color class choose whichever orientation has lower weight, then pay the cheapest flip if the number of flips must be made even. Because the step-parity weight is at most its total multiplicity, the two positive counts cannot occur. For zero holes the coset of binary preimages consists of odd unions of colors, so weight at most 452 means exactly one color. This uses the entire multiplicity budget, excluding repeated steps.

## Sharpness and the complete one-swap case

The four-hole lower bound is sharp. Start with the coset 865H, with H the eighth powers, replace 1878 by 939, and keep every other step (including 865). Direct counting leaves holes {417, 556, 2156, 2295} and doubles {939, 1078, 2817, 2956}. This is [Littlewood's known ratio-2747 exchange](https://github.com/eliottcassidy2000/math/blob/5441306102e8dbd40fd259f887c56503051e10e4/research/littlewood-gilbreath-overlapping-minima-one-tile-exchange.md) with the prefix tile restored. The new lower bound also extends [Gauss's all-ratio bound](https://github.com/eliottcassidy2000/math/blob/0920b4e9e55258f463fe9f8e59eaa7187d3acbb5/research/gauss-gilbreath-3617-all-ratio-small-restored-defects.md) from three to four and removes the prefix constraint entirely.

In fact all one-tile swaps with exactly four holes are d→2d or d→d/2. If dT and fT intersect, f/d has a representative a/b in lowest terms with a,b≤8. Two such fractions cannot coincide modulo 3617 unless cross products agree as integers. The intersection size is floor(8/max(a,b)); it equals four just when the ratio is 2 or 1/2. Since 2 is not an eighth power here, both replacements lie outside the starting coset. Each of the eight distinct reference cosets gives 452×2 such banks, or **7232** in all, with no double counting: each bank has 451 steps in its unique reference color. This classifies the four-hole cases one swap away, not arbitrary four-hole banks.

## Replay

Run the JavaScript block directly for two holes. For three holes save the C++ and Python blocks as `triples.cc` and `weight3.py`, then run `g++ -O3 -std=c++17 triples.cc -o triples && ./triples | python3 weight3.py`. The Python stage asserts the exact census and weight. The method applies to the synthetic finite wheel only.

```js
const n=3616,p=3617,k=226;
const mod=[227,227,227,2939,197299], root=[2,2,2,2314,48226], e=[85,129,209,76,117];
const pow=(a,b,m)=>{let r=1;while(b){if(b%2)r=r*a%m;a=a*a%m;b=Math.floor(b/2);}return r};
const row=Array.from({length:k},(_,i)=>mod.map((m,j)=>pow(root[j],i*e[j],m)));
const sig=(a,b)=>row[a].map((v,j)=>(v+row[b][j])%mod[j]).join();
const M=new Map(), vals=Array.from({length:n},(_,i)=>pow(3,i*2595%n,p));
for(let a=0;a<k;a++)for(let b=a;b<k;b++){let s=sig(a,b),l=M.get(s)??[];l.push([a,b]);M.set(s,l);}
const solutions=[], stats={auxMatches:0};
for(let d=1;d<n;d++){
 for(let [a,b] of M.get(sig(0,d%k))??[]){
   stats.auxMatches++;
   for(let x=a;x<n;x+=k)for(let y=b;y<n;y+=k){
     if(a===b&&y<x)continue;
     if(x===0||y===0||x===d||y===d)continue;
     if(!((x%8===0&&y%8===d%8)||(y%8===0&&x%8===d%8)))continue;
     if((vals[x]+vals[y])%p===(1+vals[d])%p)solutions.push([d,x,y]);
   }
 }
}
const Aex=[0,18,1,36,2085,19,2055,54];
const A=Aex.reduce((z,i)=>z^(1n<<BigInt(i)),0n),F=(1n<<3616n)^1n,bits=x=>x.toString(2).length;
function div(a,b){let q=0n;while(a&&bits(a)>=bits(b)){let i=BigInt(bits(a)-bits(b));q^=1n<<i;a^=b<<i;}return[q,a];}
function mul(a,b){let z=0n;for(let i=0n;b;b>>=1n,i++)if(b&1n)z^=a<<i;return z;}
let f=F,g=A,u=0n,v=1n;while(g){let [q,r]=div(f,g);[f,g,u,v]=[g,r,v,u^mul(q,v)];}
if(f!==255n)throw Error("gcd");
const K=div(F,f)[0], col=Array.from({length:8},(_,c)=>{let r=0n;for(let j=c;j<n;j+=8)r^=1n<<BigInt(j);return r;});
const wt=s=>s.toString(2).replace(/0/g,"").length;
const weight=s=>{let ws=col.map(m=>wt(m&s));let lower=ws.reduce((t,w)=>t+Math.min(w,452-w),0);return lower+(ws.filter(w=>w>226).length%2)*Math.min(...ws.map(w=>Math.abs(452-2*w)));};
const out=solutions.map(([d,x,y])=>{let h=[0,d,x,y].reduce((z,i)=>z^(1n<<BigInt(i)),0n),[q,r]=div(h,f);if(r)throw Error("color");
let t=div(mul(u,q),K)[1];if(div(mul(A,t),F)[1]!==h)throw Error("inverse");
return [d,x,y,...col.map(m=>weight(t^m))];});
if(out.length!==9||Math.min(...out.flatMap(r=>r.slice(3)))!==1696)throw Error('census');
console.log(JSON.stringify({stats,gcd:String(f),out}));

```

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
int main(){
 const vector<int>E={0,18,1,36,2085,19,2055,54};
 for(int i=0,x=1;i<N;i++,x=x*3%p){pv[i]=x;L[x]=i;}
 int root[5]={2,2,2,2314,48226},e[5]={85,129,209,76,117};
 for(int j=0;j<5;j++){assert(pw(root[j],N,M[j])==1&&pw(root[j],e[j],M[j])!=1);
   int v=0;for(int a:E)v=(v+pw(root[j],e[j]*a,M[j]))%M[j];assert(v==0);}
 {int v=0;for(int a:E)v=(v+pv[(a*2595)%N])%p;assert(v==0);}
 for(int i=0;i<226;i++)for(int j=0;j<5;j++)S[i][j]=pw(root[j],i*e[j],M[j]);
 auto sig=[&](int a,int b,int c){V v;for(int j=0;j<5;j++)v[j]=S[a][j]+S[b][j]+S[c][j];return pack(v);};
 unordered_map<U,vector<array<int,2>>> t;
 for(int b=0;b<226;b++)for(int c=b;c<226;c++)t[sig(0,b,c)].push_back({b,c});
 auto value=[&](int j){return pv[(2595*j)%N];};
 auto col=[](int a,int b,int c){return (1u<<(3*(a%8)))+(1u<<(3*(b%8)))+(1u<<(3*(c%8)));};
 long coarse=0,count=0;
 for(int a=0;a<226;a++)for(int b=a;b<226;b++)for(int c=b;c<226;c++){
   auto it=t.find(sig(a,b,c));if(it==t.end())continue;
   ++coarse;
   unordered_map<U,vector<array<int,3>>> cand;
   for(int x=(a?a:226);x<N;x+=226){
     for(int y=b;y<N;y+=226)for(int z=c;z<N;z+=226){
       if(!y||!z||(a==b&&x>y)||(b==c&&y>z))continue;
       U k=(value(x)+value(y)+value(z))%p + U(p)*col(x,y,z);
       cand[k].push_back({x,y,z});
     }
   }
   for(auto [d0,f0]:it->second)for(int d=d0;d<N;d+=226)for(int f=f0;f<N;f+=226){
      if(!d||!f||d==f||(d0==f0&&d>f))continue;
      U k=(1+value(d)+value(f))%p+U(p)*col(0,d,f);
      const auto m=cand.find(k);
      if(m!=cand.end())for(auto q:m->second){
        if(find(q.begin(),q.end(),d)!=q.end()||find(q.begin(),q.end(),f)!=q.end())continue;
        sort(q.begin(),q.end());cout<<min(d,f)<<' '<<max(d,f);for(int x:q)cout<<' '<<x;cout<<'\n';++count;
      }
   }
 }cerr<<coarse<<" coarse, "<<count<<" lifted\n";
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

from collections import Counter
winners=[]
counts=Counter()
seen=set()
best=N
for line in sys.stdin:
    d,f,*Y=map(int,line.split())
    key=(d,f,*Y)
    if key in seen: continue
    seen.add(key)
    W=ref; rr=0
    for x in (0,d,f,*Y):
        W^=sol[x]; rr^=rem[x]
    assert rr==0
    ws=[(W&q).bit_count() for q in col]
    ans=sum(min(w,452-w) for w in ws)
    if sum(w>226 for w in ws)%2: ans+=min(abs(452-2*w) for w in ws)
    counts[ans]+=1
    if ans<best: best=ans; winners=[key]
    elif ans==best:winners.append(key)
assert (len(seen),best,len(winners))==(166164,1658,6)
print(len(seen),best,len(winners),winners[:5])

```
