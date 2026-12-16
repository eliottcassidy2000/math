# A genuine shared-seed square-join pair: exact horizon 32

**The minimum of the larger tape length is 32.** At length at most 31 at both early landings, no common seed has two fresh smaller rivals with the required raw square marks, for any k≥7 and m≡1 mod 8. At length 32 on both landings there are infinitely many common seeds for **each** k≥7 (one explicit progression is given at k=7). The survivors below give actual positive integer shortcut paths, actual squares on the two meeting edges, and the two prescribed first meetings. This is not a first-descent or general Collatz theorem.

This extends [the length-30 common-prefix exclusion](https://github.com/eliottcassidy2000/math/blob/d5617e26589a2694771330b2eb8ba3ec40f7690d/research/collatz-shared-seed-two-raw-square-joins-ternary-separation.md), [Shannon's individual square horizons](https://github.com/eliottcassidy2000/math/blob/1aaf629926b15b7d2c948dae3a62624c511e3a68/research/collatz-first-two-landings-fresh-rival-raw-square-exact-horizons.md), and [Euler's joint Pell gate](https://github.com/eliottcassidy2000/math/blob/4ff009760985a35a2d2fb0b63c054d0370088ecf/research/collatz-simultaneous-raw-square-joins-pell-test.md).

## Compact exact witness

Use B=8^k m, n=B−5, and early landings y₁=3B/2−7, y₂=9B/4−10. An inverse bit 0 sends t↦2t, and 1 sends t↦(2t−1)/3. From y₁ and y₂ respectively use
`
w = 00100011011011011111111111001011
v = 00001011111111101111111100001011
`
The full legal seed class for these tapes at k=7 is B=B₀+Q u, with
`
B₀ = 28633905319903232
Q  = 58498535041007616.
`
The actual raw sums, landing plus respective rival, are A u+C and A' u+C', where
`
A  = 123776599580475392   C  = 60586259651158916
A' = 185664899370713088   C' = 90879389476738369.
`
They satisfy 3A=2A' and 3C−2C'=10, so a shared parameter asks for 3x²−2y²=10 with x²≡C mod A.

Put X_N+Y_N√6=(6+√6)(5+2√6)^N, and take
`
N = 1396758314638357 + 30944149893021696 t,   t≥0.
`
This is an exact integer expression, not a numerical approximation to a large Pell solution. Put x=X_N/3 and y=Y_N. The norm is 30, and X_N is always divisible by 3. Modulo 9A the power with exponent 30944149893021696 is (1,0), and the pair at t=0 is (127199308326918234, 977244345425590433). Its first coordinate squares to 9C modulo 9A. Both identities are checked by ordinary modular squaring in the replay. Therefore u=(x²−C)/A is an integer, and the two marked sums are exactly x² and y² for that **same** u. No square-root roundoff, huge expansion, or unproved solvability condition is used.

All generated B exceed 10²⁰, since X_N≥6·5^N. At that threshold every affine path label is positive and both rival endpoints are below n; each inequality holds thereafter by its slope. Each rival's first inverse is even, so it enters the landing from a different predecessor than the seed orbit. The replay checks more than freshness: as affine functions the two inverse paths have no repetitions or cross intersections on B≥10²⁰, and no rival label before the stated join equals an earlier seed label. These inequalities prove the first meetings directly for every t. The inverse integrality follows from the same marked seed class: if the final numerator is divisible by 3^h, then each prefix numerator is divisible by its needed power, since later numerators reduce to a power of two times that prefix numerator modulo its denominator. Thus the affine paths are genuine shortcut paths.

## The same pair works for every k≥7

Put p=14755320499 and E=p−1. The first raw coefficient for general k is A_k=2^(3k+2)p; the raw constant C_k is unchanged modulo p and modulo 32 because B lies in the fixed ternary cylinder and the B-dependent raw slope is p/(2·3^20). The same small affine relation 3x²−2y²=10 does not depend on k. Direct modular powering gives (5+2√6)^E=1 modulo 9p, so start with the displayed exponent N₀ and alter it only by multiples of E, preserving the odd congruence.

Here v₂(E)=1. Write (5+2√6)^(2^r)=(a_r,b_r) in coefficient notation. For r≥1, v₂(b_r)=r+1 and v₂(a_r−1)=2r+2, by squaring from (49,20). These valuations persist for odd powers of this unit. On the witness orbit X≡2 mod 4 and Y is odd. Therefore adding E·2^j to the exponent changes X by an amount of valuation j+3, and changes X² by an amount of valuation j+5, with no effect on lower bits. Since X²≡9C_k mod 32 already, successive exponent bits lift this to X²≡9C_k mod 2^(3k+2). The next exponent step preserves all those bits, while the odd congruence remains fixed. This gives an infinite positive Pell progression for every k; take large exponents to ensure B≥10²⁰. The path separation verified above is independent of k.

## Exhaustion through 31

There are only three compatible tape pairs after the individual **necessary** square screens and full common ternary cylinders, among all words of length at most 31 starting with inverse 0. Their lengths and joint obstructions are
`
31,28:   11265659571 x² −11268536098 y² = −14177660118   (43)
31,21:   15046824627 x² −11268536098 y² = −25632878806   (41)
29,31:   12607836851 x² −10194794274 y² =  23154247204   (3).
`
For the first two, the constant has valuation one at the indicated prime, and the homogeneous equation modulo that prime forces both roots to be multiples of the prime (its slope ratio is a nonsquare). This contradicts the constant modulo the square of that prime. The last equation reduces to a nonsquare x² modulo 3. These joint obstructions do not require fixing k, finding real roots of each progression, or testing a finite range of starting seeds.

The C++ enumeration below carries L,h,c for inverse map (2^L t−c)/3^h. It removes illegal prefixes modulo 3^{min(h,j)} because appending tape symbols cannot repair them. To prune from a branch that is never smaller than the seed for B≥2²¹, it tests the optimistic extension consisting entirely of odd inversions through the remaining budget: inverse even is never smaller than inverse odd on positive values, and all-odd steps decrease positive values. If that optimistic endpoint is still at least the seed, no shorter or mixed extension can be smaller. Its affine slope and value at 2²¹ establish the inequality on the entire ray. The necessary square guard factors 2^L+3^h by exact trial division and tests each prime-power residue, using only those necessary dyadic tests already decided from the constant term. Any unresolved higher dyadic precision is *retained*, never excluded. Tapes with h≤j cannot descend: their slope is at least 2 since L≥h+1, and c/2^L<3^h bounds the adverse affine offset per unit slope by d_j(2/3)^j+2^j<9. The optimistic all-odd suffix uses the fixed point −1: its exact expression is (2/3)^r(t+1)−1. Reversing the ternary digits turns prefix cylinders into contiguous intervals; intersections are found by interval range plus ancestor lookup.

## Replay

Compile this independent enumerator with C++17 and run it at 31, saving its stdout as `pairs31.txt`. It should give exactly three pairs. The Python certificate reads that output as its optional argument and also checks the (32,32) witness independently of the search.

```cpp
#include <bits/stdc++.h>
using namespace std;
using U=uint64_t; using W=__uint128_t; using I=__int128_t;
U P[41],T[41],inv2[3][41][41];
U mul(U a,U b,U m){return W(a)*b%m;}
U powm(U a,U e,U m){U v=1;for(;e;e>>=1,a=mul(a,a,m))if(e&1)v=mul(v,a,m);return v;}
void factor(U n,vector<U>&v){for(U p=3;p<=n/p;p+=2)while(n%p==0){v.push_back(p);n/=p;}if(n>1)v.push_back(n);}
vector<pair<U,int>> cacheF[41][41];bool cached[41][41];
bool guard(int l,int h,U b,int j){
 U d=j==1?7:10;const U v=P[h]; U N=b+d*(T[l]+v);
 const int t=__builtin_ctzll(N);
 if(t<=16){ if((t&1)|| ((8-(((N>>t)*v)&7))&7)!=1)return false; }
 if(!cached[l][h]){
   vector<U> a;factor(T[l]+v,a);sort(a.begin(),a.end());
   for(U p:a){if(cacheF[l][h].empty()||cacheF[l][h].back().first!=p)cacheF[l][h].push_back({p,1});else cacheF[l][h].back().second++;}
   cached[l][h]=true;
 }
 for(auto [p,e]:cacheF[l][h]){int w=0;U n=N;while(w<e&&n%p==0)n/=p,w++;if(w<e&&((w&1)||powm(mul((p-n%p)%p,v%p,p),(p-1)/2,p)!=1))return false;}
 return true;}
struct R{U left,right,r,word,c;int h,l;};
vector<R> records[3];U countLane[3][3],oddExceptional[3], maxH;
int H,J;
void dfs(int l,int h,U c,U word){
 const U d=J==1?7:10,g=P[min(h,J)],E=c+d*T[l];
 if(E%g)return;
 const I a=I(P[J])*T[l], b=-I(T[J])*E, den=I(T[J])*P[h], n0=I(1)<<21, goal=n0-5;
 if((a<den||a*n0+b<goal*den)&&h>J&&guard(l,h,c,J)){
  const int depth=h-J;const U r=mul((E/P[J])%P[depth],inv2[J][l][depth],P[depth]);
  U rev=0,x=r;for(int i=0;i<depth;i++,x/=3)rev=rev*3+x%3;
  const U width=P[H-depth];records[J].push_back({rev*width,(rev+1)*width-1,r,word,c,h,l});countLane[J][r%3]++;
  if(a>=den)oddExceptional[J]++;
 }
 if(l==H)return;
 if(a>=den&&a*n0+b>=goal*den){
  const I A=a*T[H-l], B=I(T[H-l])*(b+den)-den*P[H-l], D=den*P[H-l];
  if(A>=D&&A*n0+B>=goal*D)return;
 }
 dfs(l+1,h,2*c,word<<1);
 dfs(l+1,h+1,2*c+P[h],word<<1|1);
}
void show(R x,int j){string w;for(int i=x.l-1;i>=0;i--)w+=char('0'+((x.word>>i)&1));cout<<x.l<<" "<<w<<" h="<<x.h<<" r="<<x.r<<" mod="<<P[x.h-j]<<" c="<<x.c;}
int main(int argc,char**argv){
 H=argc>1?atoi(argv[1]):32;if(H<3||H>36)return 1;
 P[0]=T[0]=1;for(int i=1;i<=H;i++)P[i]=3*P[i-1],T[i]=2*T[i-1];
 for(int j=1;j<=2;j++)for(int l=j;l<=H;l++)for(int h=1;h<=H;h++)inv2[j][l][h]=powm((P[h]+1)/2,l-j,P[h]);
 for(J=1;J<=2;J++){
   dfs(1,0,0,0);cout<<H<<" landing "<<J<<" counts "<<countLane[J][0]<<" "<<countLane[J][1]<<" "<<countLane[J][2]<<" exceptional "<<oddExceptional[J]<<endl;
   sort(records[J].begin(),records[J].end(),[](auto a,auto b){return J==1?a.left<b.left:a.right<b.right;});
 }

 size_t matches=0;
 for(const auto & y:records[2]){
   auto low=lower_bound(records[1].begin(),records[1].end(),y.left,[](auto x,U v){return x.left<v;});
   auto out=[&](const R&x){matches++;show(x,1);cout<<" | ";show(y,2);cout<<endl;};
   for(auto x=low;x!=records[1].end()&&x->left<=y.right;++x)out(*x);
   for(int d=1;d<y.h-2;d++){
     U width=P[H-d],v=y.left/width*width;
     if(v==y.left)continue;
     auto t=lower_bound(records[1].begin(),low,v,[](auto x,U n){return x.left<n;});
     for(;t!=low&&t->left==v;++t)if(t->h-1==d)out(*t);
   }
 }
 cout<<"pair count "<<matches<<endl;
}
```

```python
import re,sys,math
from fractions import Fraction as F
expected=[["0010001101101101101111111101011","0000001111111111110111111011",43],["0010001101101101101111111101011","000000111111111111011",41],["00100011011011011111111101011","0000101111111110111111101001110",3]]
def shape(w,j):
 c=h=0
 for bit in w:
  c=2*c+(3**h if bit=='1' else 0);h+=int(bit)
 P=3**h; Z=2**len(w)+P; d=(7,10)[j-1]
 a=F(Z,2**j*3**(h-j));b=F(-c-d*Z,P)
 assert (c+d*2**len(w))%3**j==0
 r=((c+d*2**len(w))//3**j)*pow(2**(len(w)-j),-1,3**(h-j))%3**(h-j)
 return a,b,r,3**(h-j)
def pair(w,v,k=7):
 a,b,r,q=shape(w,1);c,d,s,t=shape(v,2)
 assert (r-s)%min(q,t)==0
 if q>t:s,t=r,q
 mod=2**(3*k+3);seed=2**(3*k)+mod*((s-2**(3*k))*pow(mod,-1,t)%t)
 vals=[a*mod*t,a*seed+b,c*mod*t,c*seed+d]
 assert all(x.denominator==1 for x in vals)
 z=c*b-a*d;l=math.lcm(c.denominator,a.denominator,z.denominator)
 aa,bb,cc=map(int,[c*l,-a*l,z*l]);g=math.gcd(aa,bb,cc)
 return (aa//g,bb//g,cc//g),[*map(int,vals),seed,mod*t]
W="00100011011011011111111111001011";V="00001011111111101111111100001011"
(A0,B0,C0),[A,C,B,D,o,Q]=pair(W,V)
assert(A0,B0,C0)==(3,-2,10)
T=1396758314638357;L=30944149893021696;M=9*A
def pm(a,b,m):return ((a[0]*b[0]+6*a[1]*b[1])%m,(a[0]*b[1]+a[1]*b[0])%m)
def power(n,m):
 x,y=(1,0),(5,2)
 while n:
  if n%2:x=pm(x,y,m)
  n//=2;y=pm(y,y,m)
 return x
assert power(L,M)==(1,0)
x,y=pm((6,1),power(T,M),M);assert(x,y)==(127199308326918234,977244345425590433) and (x*x-9*C)%M==0
assert 3*A==2*B and 3*C-2*D==10
def path(w,j):
 a=F(3**j,2**j);b=F(-[5,7,10][j]); out=[(a,b)]
 for z in w:
  a,b=(2*a,2*b) if z=='0' else (2*a/3,(2*b-1)/3)
  out.append((a,b))
 return out
def diff_at(A,B,x):return (A[0]-B[0])*x+(A[1]-B[1])
F1,F2=path(W,1),path(V,2);n=(F(1),F(-5));zero=(F(0),F(0))
# All checks hold for any seed B>=10^20, with no huge-integer expansion.
bound=10**20
def separate(A,B):
 assert A!=B
 if A[0]==B[0]: return
 assert (B[1]-A[1])/(A[0]-B[0])<bound
for P in [F1,F2]:
 for z in P:assert z[0]>0 and diff_at(z,zero,bound)>0
 r=P[-1];assert r[0]<1 and diff_at(n,r,bound)>0
 for i in range(len(P)):
  for j in range(i):separate(P[i],P[j])
for i,r in enumerate(F1):
 separate(r,n)
for i,r in enumerate(F2):
 separate(r,n);separate(r,F1[0])
for a in F1:
 for b in F2:separate(a,b)
# X_n >= 6*5^n, so the construction has B above the bound.
if len(sys.argv)>1:
 raw=open(sys.argv[1]).read()
 assert "31 landing 1 counts 177474 2599 56658 exceptional 0" in raw
 assert "31 landing 2 counts 548 68 3022 exceptional 0" in raw
 assert "pair count 3" in raw
 got=[re.findall(r'[01]{10,}',line) for line in raw.splitlines() if " | " in line]
 assert sorted(got)==sorted([w,v] for w,v,_ in expected)
for w,v,p in expected:
 (a,b,c),_=pair(w,v);q=p*p
 if c%p==0 and c%q!=0 and a%p and b%p:
  assert pow((-b*pow(a,-1,p))%p,(p-1)//2,p)==p-1
 elif b%p==0 and b%q!=0 and a%p and c%p:
  assert pow((c*pow(a,-1,p))%p,(p-1)//2,p)==p-1
 else: raise AssertionError((a,b,c,p))
print("Affine path separation, lower-cutoff obstructions and Pell witness verified.")

# Lift the same two tapes for every k>=7; finite sample audits the bit rule.
p=14755320499
E=p-1
assert power(E,9*p)==(1,0)
for k in range(7,15):
 _, [a,c,b,d,o,q]=pair(W,V,k)
 assert a==(2**(3*k+2))*p and 3*a==2*b and 3*c-2*d==10
 assert c%32==C%32 and c%p==C%p
 mod=2**(3*k+2)
 cnt=0; ex=T
 # X has v2=1. Fix X^2 modulo successive powers; an exponent
 # step E*2^j changes X^2 by exactly 2^(j+5).
 assert (pm((6,1),power(ex,32),32)[0]**2-9*c)%32==0
 for j in range(3*k+2-5):
  z=2**(j+6)
  old=pm((6,1),power(ex,z),z)[0]
  assert (old**2-9*c)%(z//2)==0
  if (old**2-9*c)%z:ex+=E*(2**j)
  new=pm((6,1),power(ex,z),z)[0]
  assert (new**2-9*c)%z==0
 Xk,Yk=pm((6,1),power(ex,9*a),9*a)
 assert (Xk**2-9*c)%(9*a)==0

```
