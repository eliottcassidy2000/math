# The two early Collatz square joins have exact common horizon 32

For the positive shortcut, let (B=8^k m), where (k ≥ 7) and (m>0) is 1 mod 8. The seed is (n=B-5); the early landings are (y_1=3B/2-7) and (y_2=9B/4-10). At each landing the rival must be positive, smaller than (n), approach along the other incoming edge, and have square **raw** sum with that landing. Measure the larger of the two rival lengths in shortcuts.

**The minimum is exactly 32.** The two rivals can share the same seed, with (k=7), infinitely often. This is a square-join theorem, not a descent certificate or a proof of Collatz.

## Why 31 fails

Extend the [length-30 shared-seed trie](https://github.com/eliottcassidy2000/math/blob/d5617e26589a2694771330b2eb8ba3ec40f7690d/research/collatz-shared-seed-two-raw-square-joins-ternary-separation.md) using an exact integer compiler and retain all three lanes. At length 31 the square-eligible tape bank sizes (conservative upper bounds if a high 2-adic valuation is left unchecked) and legal pairs are:

| B mod 3 | First bank | Second bank | Compatible ordered pairs |
|--:|--:|--:|--:|
|0|177474|548|0|
|1|2599|68|0|
|2|56658|3022|3|

The code conservatively keeps val₂(C) ≥ 17 rather than claiming a fixed low-precision decision. One may therefore use these counts for exclusion without any extrapolation of the prior guard. The trie is not enough: three pairs remain. Write their two raw sums on a common progression as (au+c) and (bu+d), reduce (A=a/gcd(a,b), C=b/gcd(a,b)), and put (N=Cc-Ad). Then the two roots (x,y) satisfy (Cx^2-Ay^2=N). The reduced triples below do not depend on (k) or on the representative of the common progression: the two slope ratios are fixed and the shared anchor cancels in (Cc-Ad).

| lengths | A | C | N | veto prime |
|--|--:|--:|--:|--:|
|31, 21|11268536098|15046824627|−25632878806|41|
|31, 28|11268536098|11265659571|−14177660118|43|
|29, 31|10194794274|12607836851|23154247204|773|

At each displayed (p), the product (AC) is a nonsquare modulo (p), and (v_p(N)=1). Reduction mod (p) forces (x=y=0) there; reduction mod (p^2) then contradicts (v_p(N)=1). In particular the 41 clock is a true obstruction to these *simultaneous squares*, not a return-time analogy. The reusable dictionary is: use the ternary prefix to preserve an actual named seed, then use the odd valuation of the binary quadratic norm to detect a failed joint lift. An independent local square in each column is not enough.

For the compiler, inverse moves 0 and 1 are (u → 2u) and (u → (2u-1)/3). The first bit must be 0; all candidates have denominator (2^j3^h), and exact integrality is equivalent to the stored ternary residue once (2^{3k} divides B). It implies integrality at every earlier inverse step, since a missed factor of 3 cannot be canceled by later numerators. The affine height comparison is checked at (B=2^{21}) plus its slope for all larger (B). Pruning an entire non-smaller subtree uses the lower bound furnished by taking the odd inverse at every remaining step: on positive inputs the even inverse is larger; the consecutive all-odd lower bounds decrease, so if the final lower bound is at least (B-5), every shorter continuation also stays too high. For an individual square, retain the necessary dyadic unit guard and the odd prime-power guards on the step (2^L+3^h); no positive existence assertion is inferred from these guards. The C++ replay reproduces the length-30 counts before producing the length-31 table.

## Why 32 works

Use the two inverse words (from landing to rival):
```text
00100011011011011111111111001011
00001011111111101111111100001011
```
Choose (B=28633905319903232+58498535041007616u). Its base and step fix (B=2^{21} mod 2^{24}). The two raw sums are (au+c) and (bu+d), with
```text
(a,c) = (123776599580475392,60586259651158916)
(b,d) = (185664899370713088,90879389476738369).
```
Here (3a=2b) and (3c-2d=10), so the shared-seed square test is (3x^2-2y^2=10).

An exact compact seed is specified by
```text
X + y√6 = (6 + √6)(5 + 2√6)^1396758314638357,
x = X/3,
u = (x²-c)/a.
```
The norm is 30; (3 divides X). Repeated squaring modulo (3a) verifies (x^2=c mod a), so the displayed (u) is integral. It is positive by monotone growth after just ten powers. The norm gives (y^2=bu+d) with that **same** (u). Adding any multiple of 185664899358130176 to the exponent preserves the congruence (the unit power is the identity modulo (3a)). The affine replay below verifies all 64 inverse steps over the actual integer progression, positivity, strict size, freshness, and no earlier encounter with the seed or its preceding landing(s). Thus the formula is an integer witness, not a survivor of a modular filter. No minimality of the exponent or the resulting seed is claimed.

The [raw phase atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/0dbd7a8fd7653b925bff0e0967c2816abe33df6a/concepts/guarded-computation/collatz-raw-square-sum-phase-fence-and-aliquot-test.md) supplied the raw-label guard; the two-variable reduction follows the [paired Pell test](https://github.com/eliottcassidy2000/math/blob/4ff009760985a35a2d2fb0b63c054d0370088ecf/research/collatz-simultaneous-raw-square-joins-pell-test.md). The extra key is to check the norm at prime-square precision for exclusion, then find a compatible Pell exponent for an actual common seed.

## Witness replay (Python 3)

```python
from fractions import Fraction as F
from math import gcd

B0,R = 28633905319903232,58498535041007616
a,c = 123776599580475392,60586259651158916
b,d = 185664899370713088,90879389476738369
e,P = 1396758314638357,185664899358130176

def mul(z,w,m):
    x,y=z;u,v=w
    return ((x*u+6*y*v)%m,(x*v+y*u)%m)
def unit(e,m):
    u,z=(5,2),(1,0)
    while e:
        if e&1: z=mul(z,u,m)
        u=mul(u,u,m);e//=2
    return z

X,Y = mul((6,1),unit(e,3*a),3*a)
assert X%3==0 and (X//3)**2%a==c
assert unit(P,3*a)==(1,0)
assert 3*a==2*b and 3*c-2*d==10
assert B0%2**24==2**21 and R%2**24==0 and B0>0
N=(F(1),F(-5))
landings=[(F(3,2),F(-7)),(F(9,4),F(-10))]
words=["00100011011011011111111111001011",
       "00001011111111101111111100001011"]
def value(f,B): return f[0]*B+f[1]
def sub(f,g):return (f[0]-g[0],f[1]-g[1])
def positive(f):return f[0]>=0 and value(f,B0)>0
def different(f,g):return positive(sub(f,g)) or positive(sub(g,f))

for j,(word,landing) in enumerate(zip(words,landings)):
    tape=[landing]
    for bit in word:
        u,v=tape[-1]
        tape.append((2*u,2*v) if bit=="0" else (2*u/3,(2*v-1)/3))
    assert len(word)==32 and word[0]=="0"
    assert all(positive(f) for f in tape)
    assert positive(sub(N,tape[-1]))
    for i,f in enumerate(tape):
        assert all(different(f,g) for g in tape[:i])
        assert value(f,B0).denominator==value(f,R+ B0).denominator==1
        if i: assert all(different(f,g) for g in [N]+landings[:j+1])
    u,v=tape[-1]
    expect=[(a,c),(b,d)][j]
    assert ((u+landing[0])*R,value(tape[-1],B0)+value(landing,B0))==expect
```

## Exclusion census (C++20)

Compile with g++ -O3 -std=c++20 and run with argument 30 or 31. The printed matching tape rows give length, odd depth, residue, modulus, affine numerator constant, and word at each landing.

```cpp
#include <bits/stdc++.h>
using namespace std;
using I=__int128_t; using U=uint64_t;
long long P[41],D[41]; int L,J,Z;
using F=vector<pair<U,int>>;
map<pair<int,int>,F> fc;
long long iv[41][41];
struct W{int l,h; long long r,R,b; U w;};vector<W>x,y;
long long mod(I x,long long p){return (x%p+p)%p;}
U pw(U a,U e,U p){U z=1;for(;e;e>>=1,a=I(a)*a%p)if(e&1)z=I(z)*a%p;return z;}
bool prime(U n){if(n<2)return false;for(U p:{2,3,5,7,11,13,17,19,23,29,31,37})if(n%p==0)return n==p; U d=n-1;int s=0;while(!(d&1)){d>>=1;s++;}for(U a:{2,3,5,7,11,13,17,19,23,29,31,37}){U z=pw(a,d,n);if(z==1||z==n-1)continue;bool ok=false;for(int j=1;j<s;j++){z=I(z)*z%n;if(z==n-1){ok=true;break;}}if(!ok)return false;}return true;}
U rho(U n){if(n%3==0)return 3;for(U c=1;;c++){U a=2,b=2,g=1;auto f=[&](U x){return (I(x)*x+c)%n;};while(g==1){a=f(a);b=f(f(b));g=gcd(a>b?a-b:b-a,n);}if(g<n)return g;}}
void fact(U n, map<U,int>&m){if(n==1)return;if(prime(n)){m[n]++;return;}U g=rho(n);fact(g,m);fact(n/g,m);}
F& factors(int l,int h){auto k=make_pair(l,h);if(!fc.count(k)){map<U,int> m;fact(D[l]+P[h],m);fc[k]=F(m.begin(),m.end());}return fc[k];}
void dfs(vector<W>&out,long long a,long long b,long long d,int h,int l,U word){
 const long long B=1LL<<21;
 long long g=P[min(h,J)];if(b%g)return;
 if(a<d){
   if(I(a-d)*B+b+I(5)*d>=0)throw runtime_error("height");
   long long C=(b-Z*d)/D[J],c=C;
   if(!c)throw runtime_error("zero");
   int v=__builtin_ctzll((U)c);
   if(v>=17 || (v%2==0 && mod(I(c/D[v])*P[h],8)==1)){
     bool ok=true;for(auto [p,e]:factors(l,h)){long long u=C;int k=0;while(k<e&&u%(long long)p==0){k++;u/=(long long)p;}if(k<e&&(k%2||pw(mod(I(u)*P[h],p),(p-1)/2,p)!=1)){ok=false;break;}}
     if(ok){long long r=P[max(0,h-J)];out.push_back({l,h,r,mod(-I(b/g)*iv[l][max(0,h-J)],r),b,word});}
   }
 }else{
    if(I(a-d)*B+b+I(5)*d<0)throw runtime_error("exceptional");
    if(l<L){auto e=L-l;I pa=I(a)*D[e],pd=I(d)*P[e],pb=I(D[e])*(b-d)+pd;
    if(pa>=pd&&(pa-pd)*B+pb+5*pd>=0)return;}
 }
 if(l==L)return;
 dfs(out,a*2,b*2,d,h,l+1,word*2);dfs(out,a*2,b*2-d,d*3,h+1,l+1,word*2+1);
}
void show(W a){string w;for(int j=a.l-1;j>=0;j--)w+=char(48+((a.w>>j)&1));cout<<a.l<<" "<<a.h<<" "<<a.R<<" "<<a.r<<" "<<a.b<<" "<<w;}
int main(int argc,char**argv){
 L=atoi(argv[1]);if(L>36||L<1)return 2;
 P[0]=D[0]=1;for(int i=1;i<=L+1;i++){P[i]=3*P[i-1];D[i]=2*D[i-1];}
 for(int h=1;h<=L;h++){iv[0][h]=1;for(int l=1;l<=L;l++)iv[l][h]=(iv[l-1][h]+(iv[l-1][h]%2?P[h]:0))/2;}
 J=1;Z=7;dfs(x,2*P[J],-2*Z*D[J],D[J],0,1,0);
 J=2;Z=10;dfs(y,2*P[J],-2*Z*D[J],D[J],0,1,0);
 long long nx[3]={},ny[3]={},n[3]={};
 map<pair<long long,long long>,vector<int>> roots,prefs;
 set<pair<long long,long long>> needed;
 for(auto t:y){needed.insert({t.r,t.R});ny[t.R%3]++;}
 for(int i=0;i<(int)x.size();i++){auto t=x[i];nx[t.R%3]++;roots[{t.r,t.R}].push_back(i);for(long long r=t.r;r;r/=3)if(needed.count({r,t.R%r}))prefs[{r,t.R%r}].push_back(i);}
 for(auto b:y) {
  auto print=[&](vector<int>&a){for(int i:a){n[b.R%3]++;if(n[b.R%3]<=100){show(x[i]);cout<<" | ";show(b);cout<<"\n";}}};
  print(prefs[{b.r,b.R}]);for(long long r=b.r/3;r;r/=3)print(roots[{r,b.R%r}]);
 }
 for(int i=0;i<3;i++)cout<<i<<": "<<nx[i]<<" "<<ny[i]<<" "<<n[i]<<"\n";
}
```
