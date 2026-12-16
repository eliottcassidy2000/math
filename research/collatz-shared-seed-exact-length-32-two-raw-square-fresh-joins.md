# The first shared-seed raw-square pair occurs at horizon 32

There is an **exact surviving pair** among fresh shorter-source joins at the two early plus-Collatz landings, with both inverse tapes of length 32. No such pair exists when both tapes have length at most 31. In particular, the first overlap of ternary cylinders is not the first actual pair.

## Explicit seed and paths

Use the shortcut T(n)=n/2 when n is even and (3n+1)/2 when n is odd. Put
```
E = 1396758314638357
(x,y) = [[5,4],[6,5]]^E (2,1)
B = (6973568802*x^2 + 92064214136) / 14755320499
n = B-5
```
This is one specified integer, not a residue-class existence claim. Repeated squaring certifies its divisibility and residue without expanding its decimal digits. In particular B≡2^21 (mod 2^24), so B=8^7 m with m≡1 (mod 8); B≡2944409909 (mod 3^20). From the first and second landings, respectively, read these inverse tapes:
```
00100011011011011111111111001011
00001011111111101111111100001011
```
Here 0 means 2z and 1 means (2z−1)/3. Each inverse is legal, each source is positive and smaller than n, and each last incoming edge when run forward is different from the reference edge. The paths are specified exactly by their affine labels in B. The replay checks that their only intersections with the reference segment (n,T(n),T²(n)) are the designated landings, and that the two rival paths do not intersect each other before those landings. The two actual raw square sums are x² and y². Indeed the matrix preserves 3x²−2y²=10, and the exact affine sums S₁,S₂ satisfy 3S₁−2S₂=10. The definition of B gives S₁=x², hence S₂=y².

## Why 31 is impossible

Extend the [length-30 finite compiler](https://github.com/eliottcassidy2000/math/blob/d5617e26589a2694771330b2eb8ba3ec40f7690d/research/collatz-shared-seed-two-raw-square-joins-ternary-separation.md) to 31. For each inverse word, track z=(aB+b)/d with a=2^l3^j,d=2^j3^h. A slope <1 and the lower-endpoint height check give an admissible smaller-source bound; for slope ≥1 the lower-endpoint check excludes a smaller source. To prune all completions of an expansive word, apply the maximum allowed number of all-odd inverse steps, the real lower bound since each odd inverse is the smaller map on x>−1 and decreases x+1. Prune only when this resulting affine lower bound is ≥B−5 across the whole ray. The named proof gives the integrality and square-progression tests.

The replay additionally treats large 2-adic valuations without assuming they stay below 17: for a fixed k the raw square condition is a square residue modulo 2^(3k−j+3) in the progression, and beyond 3k−j>v₂(C)+2 the unit decision stabilizes, where C=(b−d_j d)/2^j and d_j is 7 or 10. We take the union across k, which is legitimate for exclusion even before requiring the same k on both sides. Merge all candidates by literal prefix containment in the ternary cylinders; do not keep just the shortest tape at each root. The full length-31 list then contains exactly three potentially joint pairs, all in lane 2. Eliminate the common seed in each to get U x²−V y²=N with the following coefficients:
```
lengths  U             V             N             prime
31,21    15046824627   11268536098   -25632878806   41
31,28    11265659571   11268536098   -14177660118   43
29,31    12607836851   10194794274    23154247204   773
```
For every listed prime p, p divides N exactly once, p does not divide UV, and UV is a nonsquare mod p. Thus both square roots must be multiples of p, contradicting p²∤N. This rules out all three for every admissible k and m without a Pell search.

The witness is for the simultaneous square-marked problem, not a proof of first descent or of the Collatz conjecture. The two components below are the standalone exact witness replay and the exhaustive length-31 census.

### Witness replay (Python 3)
```python
from fractions import Fraction as F
A=14755320499
q=3**20
C=-92064214136
D=2*q
E=1396758314638357
W=['00100011011011011111111111001011','00001011111111101111111100001011']
def mv(M,v,m): return tuple(sum(a*b for a,b in zip(row,v))%m for row in M)
def mm(M,N,m): return tuple(tuple(sum(a*b for a,b in zip(row,col))%m for col in zip(*N)) for row in M)
def powvec(e,m):
 M=((5,4),(6,5));v=(2,1)
 while e:
  if e%2:v=mv(M,v,m)
  M=mm(M,M,m);e//=2
 return v
# The norm equation is preserved exactly by each integer matrix step.
def raw(f,b):return f[0]*b+f[1]
def scale(f,a,b=0):return f[0]*a,f[1]*a+b
def diff(f,g):return f[0]-g[0],f[1]-g[1]
M=A*2**24
x,y=powvec(E,M)
assert (D*x*x-C-A*2**21)%M==0
R=(-C*pow(A,-1,q))%q
assert R==2944409909
Bmod=2**21+2**24*((R-2**21)*pow(2**24,-1,q)%q)
path=[(F(1),F(-5)),(F(3,2),F(-7)),(F(9,4),F(-10))]
ladders=[]
for j,w in enumerate(W,1):
 a=[path[j]]
 for b in w:
  a.append(scale(a[-1],2) if b=='0' else scale(a[-1],F(2,3),F(-1,3)))
  assert raw(a[-1],Bmod).denominator==1
  assert int(raw(a[-1],Bmod))%2==int(b)
 ladders.append(a)
def positive(f):
 return f[0]>=0 and raw(f,2**21)>0
for a in ladders:
 assert positive(a[-1]) and positive(diff(path[0],a[-1]))
 assert all(positive(f) for f in a)
assert tuple(a+b for a,b in zip(path[1],ladders[0][-1]))==(F(A,D),F(C,D))
assert tuple(a+b for a,b in zip(path[2],ladders[1][-1]))==(F(A,4*3**19),F(-115309443476,4*3**19))
# Offset for a possible collision lies below the valid family; exclude ALL other intersections.
def distinct(f,g):
 d=diff(f,g)
 return positive(d) or positive(scale(d,-1))
for j,a in enumerate(ladders,1):
 for i,f in enumerate(a):
  for t,g in enumerate(path):
   if (i,t)!=(0,j):assert distinct(f,g),(i,t,f,g)
 for i,f in enumerate(a):
  for g in a[:i]:assert distinct(f,g)
assert all(distinct(f,g) for f in ladders[0] for g in ladders[1])
# Verification that these forms encode precisely 3*x*x-2*y*y=10.
v1=tuple(a+b for a,b in zip(path[1],ladders[0][-1]))
v2=tuple(a+b for a,b in zip(path[2],ladders[1][-1]))
assert diff(scale(v1,3),scale(v2,2))==(0,10)
# E is positive, and x grows at least 5x each step. Already E=10 yields B>2**21.
assert (D*(2*5**10)**2-C)>A*2**21
print('Verified exact witness',E,'at seed residue',Bmod,'mod',2**24*q)
```

### Census (C++17, run with argument 31)
```cpp
#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using I=__int128_t;using W=__uint128_t;
U P[43],D[43],inv[43][43];int L;const I S=2097152;
U mod(I a,U n){I r=a%n;return r<0?r+n:r;}
U mul(U a,U b,U n){return W(a)*b%n;}
U pw(U a,U d,U n){U r=1;for(;d;d>>=1,a=mul(a,a,n))if(d&1)r=mul(r,a,n);return r;}
bool prime(U n){if(n<2)return false;for(U p:{2,3,5,7,11,13,17,19,23,29,31,37})if(n%p==0)return n==p;
 U d=n-1;int s=__builtin_ctzll(d);d>>=s;
 for(U p:{2,325,9375,28178,450775,9780504,1795265022}){if(p%n==0)continue;U x=pw(p%n,d,n);if(x==1||x==n-1)continue;int j=1;for(;j<s;j++){x=mul(x,x,n);if(x==n-1)break;}if(j==s)return false;}return true;}
U rho(U n){for(U p:{2,3,5,7,11,13,17,19,23,29,31,37})if(n%p==0)return p;
 for(U c=1;;c++){auto f=[&](U x){return (W(x)*x+c)%n;};U x=2,y=2,g=1;while(g==1){x=f(x);y=f(f(y));g=gcd(x>y?x-y:y-x,n);}if(g<n)return g;}}
void fac(U n,map<U,int>& bag){if(n==1)return;if(prime(n)){bag[n]++;return;}U a=rho(n);fac(a,bag);fac(n/a,bag);}
vector<pair<U,int>> fs[43][43];bool ready[43][43];
bool square(I c,int l,int h,int j){if(!c)throw runtime_error("zero constant");I r=c;int v=0;while(r%2==0){r/=2;++v;}bool ok=!(v%2) && mod(r*P[h],8)==1;
 for(int k=7;3*k-j<=v+2&&!ok;k++){
   int E=3*k-j,M=E+3;
   I t=c+(I(P[j])*(D[l]+P[h])<<E);
   if(t% (I(1)<<M)==0){ok=true;break;}
   int u=0;while(t%2==0){t/=2;u++;}
   if(u%2==0&&mod(t*P[h],1U<<min(3,M-u))==1)ok=true;
 }if(!ok)return false;
 if(!ready[l][h]){map<U,int> x;fac(D[l]+P[h],x);fs[l][h].assign(x.begin(),x.end());ready[l][h]=true;}
 for(auto [p,e]:fs[l][h]){r=c;v=0;while(v<e&&r%p==0){r/=p;v++;}if(v<e&&(v%2||pw(mul(mod(r,p),P[h]%p,p),(p-1)/2,p)!=1))return false;}return true;}
struct Tape{U w,R;int l,h;};unordered_map<U,Tape> root[43],anc[43];
unordered_map<U,vector<Tape>> allroot[43],deep[43]; U counts[2][3][43],hit[3][43][43],nodes=0;int front[3][43];
void save(unordered_map<U,Tape>& m,U R,Tape t){auto [i,b]=m.try_emplace(R,t);if(!b&&i->second.l>t.l)i->second=t;}
string bits(Tape t){string s;for(int i=t.l-1;i>=0;i--)s+=((t.w>>i)&1)?'1':'0';return s;}
void emit(int j,int l,int h,I b,U w){
 int e=h-j;if(e<=0)throw runtime_error("bad e");
 U R=mul(mod(-b/P[j],P[e]),inv[e][l],P[e]);int lane=R%3;Tape t{w,R,l,h};counts[j-1][lane][l]++;
 if(j==1){allroot[e][R].push_back(t);for(int q=1;q<e;q++)deep[q][R%P[q]].push_back(t);save(root[e],R,t);for(int q=1;q<=e;q++)save(anc[q],R%P[q],t);return;}
 for(int q=1;q<=L;q++){
  auto f=allroot[q].find(R%P[min(e,q)]);if(q>e)continue;
  if(f!=allroot[q].end())for(auto &a:f->second)cerr<<"PAIR "<<a.l<<" "<<l<<" "<<bits(a)<<" "<<bits(t)<<" "<<a.R<<" "<<R<<" "<<P[q]<<" "<<P[e]<<"\n";
 }
 auto it=deep[e].find(R);if(it!=deep[e].end())for(auto &a:it->second)cerr<<"PAIR "<<a.l<<" "<<l<<" "<<bits(a)<<" "<<bits(t)<<" "<<a.R<<" "<<R<<" "<<P[a.h-1]<<" "<<P[e]<<"\n";
 Tape a{0,0,100,0};auto i=anc[e].find(R);if(i!=anc[e].end())a=i->second;
 for(int q=1;q<e;q++){auto i=root[q].find(R%P[q]);if(i!=root[q].end()&&i->second.l<a.l)a=i->second;}
 if(a.l!=100){hit[lane][l][a.l]++;if(a.l<front[lane][l]){front[lane][l]=a.l;cout<<"ALIAS "<<lane<<" "<<a.l<<" "<<l<<" "<<bits(a)<<" "<<bits(t)<<" "<<a.R<<" "<<R<<" "<<P[a.h-1]<<" "<<P[h-2]<<"\n";}}
}
void dfs(int j,int z,int l,int h,I b,U w){
 ++nodes;I a=I(D[l])*P[j],d=I(D[j])*P[h];U g=P[min(h,j)];if(b%g)return;
 I lo=(a-d)*S+b+5*d;
 if(a<d){if(lo>=0)throw runtime_error("contractor height boundary");if(square((b-z*d)/D[j],l,h,j))emit(j,l,h,b,w);}
 else{if(lo<0)throw runtime_error("exceptional expansive tape");int r=L-l;if(r){I e=a*D[r]-d*P[r];if(e>=0&&e*S+I(D[r])*(b-d)+6*d*P[r]>=0)return;}}
 if(l<L){dfs(j,z,l+1,h,2*b,w*2);dfs(j,z,l+1,h+1,2*b-d,w*2+1);}
}
int main(int argc,char**argv){L=atoi(argv[1]);if(L<2||L>39)return 2;P[0]=D[0]=1;for(int i=1;i<=L+1;i++){P[i]=3*P[i-1];D[i]=2*D[i-1];}
 for(int e=1;e<=L;e++){inv[e][0]=1;for(int l=1;l<=L;l++){U a=inv[e][l-1];inv[e][l]=(a+(a%2?P[e]:0))/2;}}
 for(auto &row:front)fill(begin(row),end(row),100);dfs(1,7,1,0,-28,0);cerr<<"First scan "<<nodes<<" nodes\n";dfs(2,10,1,0,-80,0);cerr<<"Total "<<nodes<<" nodes\n";
 for(int t=30;t<=L;t++)for(int i=0;i<3;i++){U a=0,b=0,c=0;for(int l=1;l<=t;l++){a+=counts[0][i][l];b+=counts[1][i][l];}for(int l=1;l<=t;l++)for(int x=1;x<=t;x++)c+=hit[i][l][x];cout<<"TOTAL "<<t<<" "<<i<<" "<<a<<" "<<b<<" "<<c<<"\n";}
}
```
