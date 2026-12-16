# Sharp common-seed raw-square cutoff: 31 excluded, 32 attained

This concerns the two earliest rising landings of the positive shortcut Collatz seed `n=B−5` with `B=8^k m`, `k≥7`, and `m≡1 (mod 8)`. They are `y₁=3B/2−7` and `y₂=9B/4−10`. At each landing a separate positive source smaller than (n) must arrive through a different incoming edge, and the sum of source and landing must be an actual integer square. The exact least possible maximum of the two shortcut lengths is **32**. This is not a Collatz descent proof.

The [length-30 prefix obstruction](https://github.com/eliottcassidy2000/math/blob/d5617e26589a2694771330b2eb8ba3ec40f7690d/research/collatz-shared-seed-two-raw-square-joins-ternary-separation.md) leaves three pairs upon extension to 31 (first/second lengths 31/21, 31/28 and 29/31). The [joint conic test](https://github.com/eliottcassidy2000/math/blob/4ff009760985a35a2d2fb0b63c054d0370088ecf/research/collatz-simultaneous-raw-square-joins-pell-test.md) excludes them all. At 32, 21 pairs pass the separate square and shared ternary tests; proving a surviving pair needs only one of them.

## A compact exact seed at 32

Use (e=1396758314638357) and define (u,v) by
```
u + v sqrt(6) = (1 + sqrt(6)) (5 + 2 sqrt(6))^e.
M = 30944149895118848
C = 15146564912789729
t = (v^2 - C)/M
B = 28633905319903232 + 58498535041007616*t.
```
The pair ((u,v)) modulo (M) is ((17975698676906145,21199884721153039)); modular exponentiation gives `v²≡C (mod M)`, and (u^2-6v^2=-5) by the norm. Both coefficients are positive and increasing; even exponent 10 already clears (v^2>C), hence (t) is nonnegative. This seed has (k=7).

Read these tapes from the landing backwards, with inverses (zmapsto 2z) and (zmapsto(2z-1)/3):
```
00100011011011011111111111001011
00001011111111101111111100001011
```
Writing their starting sources as (z_1,z_2), direct affine composition gives
```
y_1 + z_1 = 4(M t+C) = (2v)^2
y_2 + z_2 = 6(M t+C)-5 = u^2.
```
The certificate below verifies affine legality and parity at every step for every `t≥0`, positivity, both smaller-source inequalities, and no previous intersections of either rival with the marked main prefix. It also checks that the two rival paths themselves are disjoint. Both terminal predecessors are even, while the main predecessors are odd. Multiplying by `(5+2√6)^7736037473255424` preserves the marked root residues, giving arbitrarily large examples at the same (k) (the exponent is a common multiple of the orders at (2^{21}) and at the split prime (14755320499); alternately verify the modular identity by repeated squaring).


## The same tapes work at every k >= 7

Put P=14755320499, J=3486784401, and K=92064214136. For the displayed tape pair define B=(8 J v^2+K)/P. The first and second sums on this ray are exactly 4v^2 and 6v^2-5. The congruence v^2=7090758744 mod P makes B integral, and K/P mod J is 2944409909, the required common ternary residue. Modular powering gives
```
(1+sqrt(6)) (5+2 sqrt(6))^4920977179
  = 14723678896 + 930368801 sqrt(6) mod P,
(5+2 sqrt(6))^(P-1) = 1 mod P.
```
Prescribe the exponent modulo P-1 by 4920977179; it is odd.

For any fixed k >= 7 the remaining condition B=2^(3k) mod 2^(3k+3) is
```
v^2 = (P*2^(3k-3) - K/8)/J mod 2^(3k).
```
The right side is 1 mod 8, so a square root exists with v=3 mod 4. If U=5+2 sqrt(6) and U^(2^a)=A_a+D_a sqrt(6), then v2(D_a)=a+1 and v2(A_a-1)>=a+2. This follows under squaring from D becoming 2AD and A-1 becoming 12D^2. The rational coefficient u and the sqrt(6) coefficient v of (1+sqrt(6))U^e stay odd. Adding 2^a to the exponent therefore changes v by a quantity of valuation exactly a+1. The initial v=1 and one step gives v=7, so by bit lifting the odd exponents modulo 2^(3k-1) biject to the residues v=3 mod 4 modulo 2^(3k). Select the exponent for the required square root.

The two exponent congruences agree on parity and gcd(P-1,2^(3k-1))=2. CRT gives a positive exponent progression; increasing through it makes B arbitrarily large. The ternary residue and B=0 mod 2^(3k) give the same integral inverse tapes and their prescribed parities (each inverse odd numerator is indivisibly odd after division by 3). The affine height and overlap checks from the witness apply beyond the very same fixed lower bound; in fact the code checks all B >= B0 for the inequalities and nonintersections. Thus there are infinitely many examples on every rung k>=7, not just on the original rung k=7.

## Why 31 cannot work

After (l) inverse steps containing (h) odd inverses at landing (j), the raw rival is ((3^j2^l B+b)/(2^j3^h)). Start inverse search with one even inverse; recursively update (b) to (2b) or (2b-2^j3^h). The legal ternary cylinder is found by solving the one affine congruence over (3^h). For exclusion a cylinder only has to be necessary. The leaf height tests use (Bge2^{21}) and affine slopes: if currently above the cutoff, the smallest possible continuation of up to (L-l) steps is bounded below by using the odd inverse at every remaining step (its iterate is (1+(2/3)^s(z-1)) for (zge1)).

For the raw sum write (C_0=(b-d_j2^j3^h)/2^j), where (d_1=7,d_2=10). After division by the odd (3^h), the numerator on the seed class is congruent to
```
C_0 + 3^j(2^l+3^h) 2^(3k-j)  mod 2^(3k+3-j).
```
This handles the new high-valuation tapes at horizon 31 rather than extending the old low-valuation shortcut beyond its range. Once `3k−j≥v₂(C₀)+3`, the dyadic test stabilizes. For an odd prime power `p^f` exactly dividing `2^l+3^h`, evaluate (C_0/3^h) for its square residue. Intersect the remaining ternary prefixes, retaining both tapes.

For a common ternary progression (B=R+3^d s), multiply the two raw sums by (2^{2j}), a square, and write them (As+C',Ds+E'). Their common norm equation is ((D/g)x^2-(A/g)y^2=(D/g)C'-(A/g)E'), `g=gcd(A,D)`. The three reported pairs give the following certificates:
```
lengths  reduced y^2 coefficient A/g  reduced x^2 coefficient D/g  right side      obstruction
31/21         5634268049                   30093649254        -205063030448    41
31/28         5634268049                   22531319142        -113421280944    43
29/31         5097397137                   25215673702         185233977632    729 (shared progressions)
```
In the first two rows the respective prime divides the right side exactly once and the ratio of the coefficients is a nonsquare mod that prime. The left side can only be zero mod that prime if both variables are zero, which would force its valuation at least two. In the third row, no single s mod 729 makes both affine values squares.

## Replay the actual witness

```python
from fractions import Fraction as F
e=1396758314638357
M=30944149895118848
C=15146564912789729
B0=28633905319903232
Q=58498535041007616
words=['00100011011011011111111111001011','00001011111111101111111100001011']
def mul(A,B,n): return ((A[0]*B[0]+6*A[1]*B[1])%n,(A[0]*B[1]+A[1]*B[0])%n)
def powr(x,e,n):
 r=(1,0)
 while e:
  if e&1:r=mul(r,x,n)
  x=mul(x,x,n);e>>=1
 return r
u,v=mul((1,1),powr((5,2),e,M),M)
assert (u,v)==(17975698676906145,21199884721153039)
assert v*v%M==C
assert B0%(2**24)==2**21 and Q%(2**24)==0
paths=[]
rails=[(F(1),F(-5)),(F(3,2),F(-7)),(F(9,4),F(-10))]
def value(x,B):return x[0]*B+x[1]
for j,w in enumerate(words,1):
 path=[rails[j]]
 for op in w:
  a,b=path[-1]
  path.append((2*a,2*b) if op=='0' else (2*a/3,(2*b-1)/3))
 for bit,state in zip(w,path[1:]):
  assert value(state,B0).denominator==1 and int(value(state,B0))%2==int(bit)
  assert value(state,Q).__sub__(state[1]).denominator==1 and int(state[0]*Q)%2==0
  assert state[0]>0 and value(state,B0)>0
 assert path[-1][0]<1 and value(path[-1],B0)<B0-5
 ss=tuple(a+b for a,b in zip(rails[j],path[-1]))
 a,c=value(ss,Q)-ss[1],value(ss,B0)
 if j==1: assert (a,c)==(4*M,4*C)
 else: assert (a,c)==(6*M,6*C-5)
 paths.append(path)
def no_collision(x,y):
 if x==y:return False
 a,b=(u-v for u,v in zip(x,y))
 return not a or -b/a<B0
for j,P in enumerate(paths,1):
 assert all(no_collision(x,y) for i,x in enumerate(P) for y in P[i+1:])
 assert all(no_collision(x,y) for x in P[1:] for y in rails[:j+1])
assert all(no_collision(x,y) for x in paths[0] for y in paths[1])
print('verified both fresh 32-step paths, no earlier shared vertices, and exact square congruence')
```

## Enumerate the complete local pair list

Compile as C++17 and pass 31 or 32. Each line is the two lengths, odd counts, reversed tapes, ternary residues, and numerator constants.
```cpp
#include<bits/stdc++.h>
using namespace std; using I=__int128_t; using U=uint64_t;
I p2[64],p3[64],B0=I(1)<<21; int L;
vector<int> ps; vector<pair<U,int>> ff[64][64]; bool seen[64][64];
I md(I x,I p){x%=p;return x<0?x+p:x;}
U power(U a,U e,U m){U r=1;for(;e;e>>=1,a=I(a)*a%m)if(e&1)r=I(r)*a%m;return r;}
bool prime(U n){if(n<2)return false;for(U p:{2,3,5,7,11,13,17,19,23,29,31,37})if(n%p==0)return n==p;int s=__builtin_ctzll(n-1);U d=(n-1)>>s;for(U a:{2ULL,325ULL,9375ULL,28178ULL,450775ULL,9780504ULL,1795265022ULL}){if(!(a%=n))continue;U x=power(a,d,n);if(x==1||x==n-1)continue;int k=1;for(;k<s;++k){x=I(x)*x%n;if(x==n-1)break;}if(k==s)return false;}return true;}
U rho(U n){if(n%3==0)return 3;for(U c=1;;++c){U a=2,b=2,g=1;auto f=[=](U x){return U((I(x)*x+c)%n);};for(int i=0;i<400000&&g==1;++i){a=f(a);b=f(f(b));g=gcd(a>b?a-b:b-a,n);}if(g>1&&g<n)return g;}}
void factor(U n,vector<U>& out){if(n==1)return;if(prime(n)){out.push_back(n);return;}U f=rho(n);factor(f,out);factor(n/f,out);}
auto& fac(int l,int h){auto &f=ff[l][h];if(seen[l][h])return f;seen[l][h]=1; I z=p2[l]+p3[h];assert(z< (I(1)<<63));U n=z;vector<U> t;factor(n,t);sort(t.begin(),t.end());for(U p:t){if(!f.empty()&&f.back().first==p)f.back().second++;else f.emplace_back(p,1);}return f;}
I inv(I a,I m){I b=m,x=1,y=0;while(b){I q=a/b,t=a-q*b;a=b;b=t;t=x-q*y;x=y;y=t;}assert(a==1);return md(x,m);}
struct W{int l,h,j; U w,R; long long b;};
unordered_map<U,vector<W>> literal[64], ancestors[64]; U cnt[3][3]={}, npair=0; 
string ss(W q){string s;for(int k=q.l-1;k>=0;k--)s+=((q.w>>k)&1)?'1':'0';return s;}
void emit(W a,W b){npair++;cout<<a.l<<" "<<b.l<<" "<<a.h<<" "<<b.h<<" "<<ss(a)<<" "<<ss(b)<<" "<<a.R<<" "<<b.R<<" "<<a.b<<" "<<b.b<<"\n";}
void visit(W w){int d=max(0,w.h-w.j); cnt[w.j][w.R%3]++;
 if(w.j==2){literal[d][w.R].push_back(w);for(int e=0;e<=d;e++)ancestors[e][w.R%p3[e]].push_back(w);}
 else {auto it=ancestors[d].find(w.R);if(it!=ancestors[d].end())for(W b:it->second)emit(w,b);
 for(int e=0;e<d;e++){auto it=literal[e].find(w.R%p3[e]);if(it!=literal[e].end())for(W b:it->second)emit(w,b);}}
}
bool guard(I b,I d,int j,int l,int h,int z){I C=(b-z*d)/p2[j],c=C,D=p3[h];assert(c);int v=0;while(c%2==0){c/=2;v++;}bool good=(v%2==0&&md(c*D,8)==1);
 for(int k=7;3*k-j<v+3&&!good;k++){int t=3*k-j,cap=t+3;I r=md(C+p3[j]*(p2[l]+p3[h])*p2[t],p2[cap]);if(!r){good=true;break;}int u=0;while(r%2==0){r/=2;u++;}if(u%2==0 && md(r*D,p2[min(3,cap-u)])==1)good=true;}
 if(!good)return false;
 for(auto [p,e]:fac(l,h)){int v=0;I c=C;while(v<e&&c%p==0){c/=p;v++;}if(v<e&&(v%2||power(md(c*D,p),(p-1)/2,p)!=1))return false;}return true;}
void dfs(I b,int h,int l,int j,U w){I a=p2[l]*p3[j], d=p2[j]*p3[h];int z=j==1?7:10;I g=p3[min(h,j)];
 if(b%g)return;
 if(a<d){
  assert(a*B0+b<(B0-5)*d);
  if(guard(b,d,j,l,h,z)){I r=p3[max(0,h-j)],R=r==1?0:md(-b/g*inv((a/g)%r,r),r);assert((I)(long long)b==b);visit({l,h,j,w,U(R),(long long)b});}
 }else {
  assert(a*B0+b>=(B0-5)*d);
  int n=L-l;if(n && a*p2[n]>=d*p3[n] && (a*B0+b-d)*p2[n]+d*p3[n]>=(B0-5)*d*p3[n])return;
 }
 if(l<L){dfs(2*b,h,l+1,j,w*2);dfs(2*b-d,h+1,l+1,j,w*2+1);}
}
int main(int argc,char** argv){L=atoi(argv[1]);p2[0]=p3[0]=1;for(int i=1;i<64;i++){p2[i]=2*p2[i-1];p3[i]=3*p3[i-1];}
dfs(-80,0,1,2,0);dfs(-28,0,1,1,0);
cerr<<"L="<<L<<" pairs="<<npair<<" counts:";for(int r=0;r<3;r++)cerr<<" ("<<cnt[1][r]<<","<<cnt[2][r]<<")";cerr<<endl;}
```

Archive mechanisms drawn into the construction: terminal affine Hall cycles eliminate the same hidden variable before search; the fixed-center ternary Witt grid keeps its marked evaluation rather than only a normal form; the fifteen-clock determinant atlas separates a physical transition from a quotient-compatible edge.

## Replay the length-31 obstructions

Supply the length-31 output on standard input.

```python
import math, sys
seen = set()
for row in sys.stdin:
    l1,l2,h1,h2,w1,w2,R1,R2,b1,b2 = row.split()
    l1,l2,h1,h2,R1,R2,b1,b2 = map(int,[l1,l2,h1,h2,R1,R2,b1,b2])
    R,r = max([(R1,3**max(0,h1-1)),(R2,3**max(0,h2-2))],key=lambda x:x[1])
    v = []
    for j,(l,h,b,d) in enumerate([(l1,h1,b1,7),(l2,h2,b2,10)],1):
        lead = 3**j*(2**l+3**h)
        con = b-d*2**j*3**h
        assert lead*r%3**h == (lead*R+con)%3**h == 0
        v += [2**j*lead*r//3**h,2**j*(lead*R+con)//3**h]
    a,c,b,d = v
    aa,bb = a//math.gcd(a,b),b//math.gcd(a,b)
    n = bb*c-aa*d
    key = (l1,l2)
    assert key not in seen
    seen.add(key)
    if key == (29,31):
        q = 729
        squares = {t*t%q for t in range(q)}
        assert not any((a*t+c)%q in squares and (b*t+d)%q in squares for t in range(q))
    else:
        p = {(31,21):41,(31,28):43}[key]
        assert n%p==0 and n%(p*p) and pow(aa*bb%p,(p-1)//2,p)==p-1
assert seen == {(31,21),(31,28),(29,31)}
```
