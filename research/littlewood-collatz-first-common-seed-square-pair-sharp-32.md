# First common-seed raw-square pair: sharp maximum length 32

**Finite-exact for the stated family and cutoff.** Let the positive shortcut map send even x to x/2 and odd x to (3x+1)/2. Start from n=B−5 with B=8^k m, k≥7, positive m≡1 mod 8. At each of the first two landings ask for a positive smaller source z<n that arrives by a distinct incoming edge and has z+y a square, where y is the landing. The first inverse edge of the rival is even. The minimum possible maximum of the two rival lengths is **32**. Both paths in the surviving pair have length 32; there are infinitely many exact common seeds for those same tapes.

This extends the archive's [all-lane length-30 exclusion](https://github.com/eliottcassidy2000/math/blob/d5617e26589a2694771330b2eb8ba3ec40f7690d/research/collatz-shared-seed-two-raw-square-joins-ternary-separation.md) and applies the [joint Pell test](https://github.com/eliottcassidy2000/math/blob/4ff009760985a35a2d2fb0b63c054d0370088ecf/research/collatz-simultaneous-raw-square-joins-pell-test.md) to a ratio that collapses to the small field Q(√6). The underlying early/late distinction is the [first-spill archive's length test](littlewood-collatz-first-spill-exact-fresh-rival-lengths.md): congruent routes or distinct square witnesses are weaker than a named join on the same seed.

## Exact surviving pair

Take k=7, and put
```
(X + Y√6) = (6 + √6)(5 + 2√6)^1396758314638357
t = ((X/3)^2 - 60586259651158916) / 123776599580475392
B = 28633905319903232 + 58498535041007616*t
n = B - 5
```
The huge exponent is a compact integer certificate, not a numerical approximation. No expansion into decimal digits is needed. In fact add any nonnegative multiple of 15472074946510848 to the exponent and the certificate still works.

Read these tapes *backward* starting at landings one and two; 0 denotes x↦2x and 1 denotes x↦(2x−1)/3:
```
00100011011011011111111111001011
00001011111111101111111100001011
```
The rival roots are the endpoints of these two exact inverse paths. Their raw sums are
```
123776599580475392*t + 60586259651158916
185664899370713088*t + 90879389476738369
```
The first is (X/3)² by construction. The slope ratio is 3/2, and three times the first constant minus twice the second equals 10. Since X²−6Y²=30, the second sum is Y². Modular exponentiation verifies X≡0 mod 3 and X²≡9·60586259651158916 mod (9·123776599580475392); consequently t is integral. The norm and exponential growth make it positive. The period claimed above preserves the seed pair modulo that same modulus.

The **symbolic replay checks every vertex** as an affine function of the same integer t: each is positive and carries the correct fixed parity, the two rival roots are smaller than n, and neither rival meets its named root prefix before its designated landing. The incoming edge on either rival is even; the root's is odd. The replay also verifies the k=7 class and shared ternary residue. This is a pair of actual joins, not a necessary modular candidate. It does not assert first descent of the root or resolve Collatz.

## Why 31 is impossible

Use the archive compiler with the necessary one-tape square guards. Let an inverse intermediate height be (aB+b)/d, and let R be the number of remaining inverse steps. Ignoring divisibility, using (2x−1)/3 at every step gives the smallest rational height attainable from any nonnegative path. Its affine coefficients bound all real positive inverse paths. If its slope is ≥1 and it is already ≥B−5 at B=2²¹, the branch is irrelevant for every allowed seed. Similarly a noncontractive current height can only be smaller than B−5 if it is smaller at that lower endpoint. Keep the common ternary CRT class for every tape that passes the resulting height and residue guards.

At length 31 the banks have 236,731 and 3,638 eligible tapes; the ternary join leaves exactly three ordered pairs:
 
| Lengths | Shared low digits | Joint square obstruction |
|---|---|---|
| 29, 31 | B≡419002277 mod 3¹⁹ | modulo 3 |
| 31, 21 | B≡446827478 mod 3¹⁹ | modulo 41² |
| 31, 28 | B≡446827478 mod 3¹⁹ | modulo 43² |

For each pair parameterize **all** B that satisfy the common ternary residue and B≡0 mod 2²¹, a superset of all k≥7 seeds. The two sums are affine integral forms along this progression. Enumerating a *single common parameter* modulo the indicated modulus shows there is no simultaneous pair of squares. The guard deliberately uses only the two-adic precision actually known from B≡0 mod 2²¹: if a constant vanishes at that precision, do not reject it on the basis of unavailable digits.

### Replay A: exact 32+32 arithmetic certificate (Python, no dependencies)

```python
from fractions import Fraction as Q

B0=28633905319903232
S=58498535041007616
A,C=123776599580475392,60586259651158916
B,D=185664899370713088,90879389476738369
E=1396758314638357
PERIOD=15472074946510848
W=["00100011011011011111111111001011","00001011111111101111111100001011"]

def mul(p,q,m):
    a,b=p;c,d=q
    return ((a*c+6*b*d)%m,(a*d+b*c)%m)

def power(e,m):
    p=(5,2);q=(1,0)
    while e:
        if e&1:q=mul(q,p,m)
        p=mul(p,p,m);e//=2
    return q

M=9*A
assert mul((6,1),(6,-1),10**5)==(30,0)
assert (25-6*4)==1
xmod,ymod=mul((6,1),power(E,M),M)
assert xmod%3==0 and (xmod*xmod-9*C)%M==0
assert mul((6,1),power(PERIOD,M),M)==(6,1)
assert 3*A==2*B and 3*C-2*D==10
# Thus X=3x, Y=y solve 3x^2-2y^2=10 and x^2 is C mod A.
# X >= 6*5^E implies x^2 >= 4*25^E > C, so t=(x^2-C)/A is positive.
assert E>20 and 4*25**20>C

n=Q(B0-5),Q(S)
def f_odd(x):
    a,b=x;return (3*a+1)/2,3*b/2
parent=[n,f_odd(n), f_odd(f_odd(n))]
assert all(a.denominator==b.denominator==1 for a,b in parent)
assert all(a%2==1 and b%2==0 for a,b in parent[:2])
assert B0%8**8==8**7 and S%8**8==0
assert B0%3**20==2944409909 and S%3**20==0

for j,word,(f,g) in zip((1,2),W,((A,C),(B,D))):
    y=parent[j]; trail=[y]
    for branch in word:
        u,v=trail[-1]
        z=(2*u,2*v) if branch=="0" else ((2*u-1)/3,2*v/3)
        assert z[0].denominator==z[1].denominator==1
        assert z[0]>0 and z[1]>0
        assert z[0]%2==int(branch) and z[1]%2==0
        trail.append(z)
    assert len(word)==32 and word[0]=="0"
    z=trail[-1]
    assert z[0]<n[0] and z[1]<n[1]
    assert (z[0]+y[0],z[1]+y[1])==(g,f)
    # For all integer t>=0 the only contact with the specified root prefix is its terminal landing.
    for other in parent[:j+1]:
        for vv in trail[1:]:
            diff,slope=other[0]-vv[0],other[1]-vv[1]
            assert (diff!=0 if slope==0 else -diff/slope<0 or (-diff/slope).denominator!=1)
print("exact 32+32 witness; all affine path entries, parity, freshness and square guards verified")
```

### Replay B: compile the length-31 candidate list (C++17)

Save the block as `scan.cpp` and run `g++ -O3 -std=c++17 scan.cpp -o scan && ./scan 31 > pairs.txt`. The small deterministic primality/factor routine is used only on the one-tape increments. The finite test at horizon 30 also reproduces the prior zero-pair baseline (54,506 and 1,261 tapes).

```cpp
#include <bits/stdc++.h>
using namespace std;
using I=__int128_t; using U=uint64_t; using UU=__uint128_t;
I P[50],D[50],iv[50][50];
U mul(U a,U b,U p){return (UU)a*b%p;}
U mpow(U a,U b,U p){U r=1;for(;b;b/=2,a=mul(a,a,p))if(b&1)r=mul(a,r,p);return r;}
bool prime(U n){
 if(n<2)return false; for(U p:{2,3,5,7,11,13,17,19,23,29,31,37})if(n%p==0)return n==p;
 U d=n-1,k=0;while(d%2==0)d/=2,k++;
 for(U a:{2,325,9375,28178,450775,9780504,1795265022}){
  a%=n;if(!a)continue;U x=mpow(a,d,n);if(x==1||x==n-1)continue;
  bool ok=false;for(U i=1;i<k;i++){x=mul(x,x,n);if(x==n-1){ok=true;break;}}if(!ok)return false;
 }return true;
}
void split(U n,map<U,int>& f){
 if(n==1)return;if(prime(n)){f[n]++;return;}
 for(U p:{2,3,5,7,11,13,17,19,23,29,31})if(n%p==0){f[p]++;split(n/p,f);return;}
 for(U c=1;;c++){
  U x=2,y=2,d=1;auto t=[&](U x){return (UU(mul(x,x,n))+c)%n;};
  while(d==1){x=t(x);y=t(t(y));d=gcd(x>y?x-y:y-x,n);}
  if(d!=n){split(d,f);split(n/d,f);return;}
 }
}
map<pair<int,int>,map<U,int>> F;
I mod(I x,I m){return (x%m+m)%m;}
bool guard(I b,int z,int j,int l,int h){
 I c=(b-z*D[j]*P[h])/D[j],t=c;int v=0;
 const int K=21-j;
 while(v<K&&t%2==0)t/=2,v++;
 if(v<K&&(v%2||mod(t*P[h],D[min(3,K-v)])!=1))return false;
 auto key=make_pair(l,h);
 if(!F.count(key))split((U)(D[l]+P[h]),F[key]);
 for(auto [q,e]:F[key]){
  I t=c;int v=0;while(v<e&&t%q==0)t/=q,v++;
  if(v<e&&(v%2||mpow(mod(t*P[h],q),(q-1)/2,q)!=1))return false;
 }
 return true;
}
struct Tape{U w,r;int l,h;};
using Bank=vector<Tape>; const I B0=1<<21;
void scan(Bank& out,int j,int L,int l=1,int h=0,I b=0,U w=0){
 int z=j==1?7:10;if(l==1)b=-2*z*D[j];
 I g=P[min(h,j)];if(b%g)return;
 I a=P[j]*D[l],d=D[j]*P[h];
 if(a<d||a*B0+b<(B0-5)*d){
  if(guard(b,z,j,l,h)){
   int dep=h-j;if(dep<1)throw runtime_error("low exponent");
   I r=mod((-b/g)*iv[l][dep],P[dep]);
   out.push_back({w,(U)r,l,dep});
  }
 }else{

  int R=L-l;
  if(R>0){I aa=a*D[R],bb=D[R]*(b-d)+d*P[R],dd=d*P[R];if(aa>=dd&&aa*B0+bb>=(B0-5)*dd)return;}
 }
 if(l<L){scan(out,j,L,l+1,h,2*b,2*w);scan(out,j,L,l+1,h+1,2*b-d,2*w+1);}
}
string word(Tape t){string s(t.l,'0');for(int i=0;i<t.l;i++)s[t.l-1-i]='0'+((t.w>>i)&1);return s;}
int main(int argc,char**argv){
 int L=atoi(argv[1]);if(L>39)return 2;
 P[0]=D[0]=1;
 for(int i=1;i<45;i++)P[i]=3*P[i-1],D[i]=2*D[i-1];
 for(int h=1;h<=L;h++){iv[0][h]=1;for(int l=1;l<=L;l++)iv[l][h]=(iv[l-1][h]+(iv[l-1][h]%2)*P[h])/2;}
 Bank A,B;scan(A,1,L);cerr<<"A="<<A.size()<<endl;scan(B,2,L);cerr<<"B="<<B.size()<<endl;
 map<int,U> cnt;U total=0;
 auto key=[](int h,U r){return U(P[h])+r;};
 unordered_map<U,vector<int>> lit;
 for(int i=0;i<(int)A.size();i++)lit[key(A[i].h,A[i].r)].push_back(i);
 auto match=[&](const Tape&a,const Tape&b){
  cnt[100*a.l+b.l]++;total++;
  cout<<a.l<<" "<<b.l<<" "<<word(a)<<" "<<word(b)<<" "<<a.h<<" "<<a.r<<" "<<b.h<<" "<<b.r<<"\n";
 };
 for(auto b:B)for(int h=1;h<=b.h;h++){auto it=lit.find(key(h,b.r%U(P[h])));if(it!=lit.end())for(int i:it->second)match(A[i],b);}
 lit.clear();for(int i=0;i<(int)B.size();i++)lit[key(B[i].h,B[i].r)].push_back(i);
 for(auto a:A)for(int h=1;h<a.h;h++){auto it=lit.find(key(h,a.r%U(P[h])));if(it!=lit.end())for(int i:it->second)match(a,B[i]);}
 cerr<<"pairs="<<total<<endl;for(auto [k,v]:cnt)cerr<<k/100<<":"<<k%100<<"="<<v<<endl;
}
```

### Replay C: kill the three common cylinders (Python)

Run with `python exclude.py pairs.txt`.
```python
import sys
def inv_tape(w,j):
    a,d,b=3**j,2**j,-(7 if j==1 else 10)*2**j
    for bit in w:
        a*=2
        b=2*b-(d if bit=='1' else 0)
        if bit=='1':d*=3
    return a,b,d

killer={(29,31):3,(31,21):41**2,(31,28):43**2}
rows=open(sys.argv[1]).read().splitlines()
assert len(rows)==3
for row in rows:
    u,v,w,z,h,r,i,s=row.split()
    u,v,h,r,i,s=map(int,(u,v,h,r,i,s))
    dep,res=(h,r) if h>=i else (i,s)
    three=3**dep
    q=killer.pop((u,v))
    # Superset of all admissible k>=7 seeds with the retained ternary prefix.
    t2=2**21; step=t2*three; root=t2*(res*pow(t2,-1,three)%three)
    F=[]
    for j,w0 in enumerate((w,z),1):
        a,b,d=inv_tape(w0,j)
        a+=3**j*(d//2**j)
        b-=(7 if j==1 else 10)*d
        assert a*step%d==(a*root+b)%d==0
        F.append((a*step//d,(a*root+b)//d))
    QR={x*x%q for x in range(q)}
    assert not any(all((a*t+c)%q in QR for a,c in F) for t in range(q))
    print((u,v), "excluded modulo",q)
assert not killer
```
