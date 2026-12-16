# Two fresh square joins: exclusion through 31, exact integer family at 32

This settles the joint horizon posed by the [length-30 calculation](https://github.com/eliottcassidy2000/math/blob/d5617e26589a2694771330b2eb8ba3ec40f7690d/research/collatz-shared-seed-two-raw-square-joins-ternary-separation.md) for the positive shortcut map. Use its notation: seed (n=B-5) with (B=8^k m, k\ge 7, m\equiv1\pmod 8); the first landings are (y_1=3B/2-7, y_2=9B/4-10). At each landing a rival must be positive, less than (n), and fresh (different incoming edge from the seed's orbit); the square mark is the sum of that actual rival and its actual landing. Both tapes must use the same seed. Read the digits below **backwards from the named landing**, with 0 denoting (z\mapsto2z), 1 denoting (z\mapsto(2z-1)/3).

## Exclusion at 31

I used the preceding compiler and its ternary prefix intersection, and conservatively retained any tape whose square test needed more dyadic precision. In the source notation (Q_j=2^j), ((aB+b)/d) is the inverse tape, (D=d/Q_j), and (C=(b-d_jd)/Q_j) is the constant numerator of the raw square sum over (D). The moving numerator has 2-adic valuation at least (21-j), so the usual check on the odd part modulo 8 is applied only if (v_2(C)+3\le21-j); otherwise the tape is not rejected by that check. The full scan admits 236,731 first tapes and 3,638 second tapes across all lanes before the shared-seed test. Exactly three ordered pairs pass the ternary prefix intersection:

| first tape | second tape | common equation (b x^2-a y^2=e): ((a,b,e)) | obstruction |
|---|---|---|---|
| `0010001101101101101111111101011` | `000000111111111111011` | `(11268536098,15046824627,-25632878806)` | 41 |
| `0010001101101101101111111101011` | `0000001111111111110111111011` | `(11268536098,11265659571,-14177660118)` | 43 |
| `00100011011011011111111101011` | `0000101111111110111111101001110` | `(10194794274,12607836851,23154247204)` | 773 |

Each displayed prime divides (e) exactly once and ((ab/p)=-1). Thus modulo (p) both roots must vanish, which would force (p^2\mid e). These vetoes are uniform in the admissible (B). This is the joint check advocated in the [marked Pell test](https://github.com/eliottcassidy2000/math/blob/4ff009760985a35a2d2fb0b63c054d0370088ecf/research/collatz-simultaneous-raw-square-joins-pell-test.md), not another one-tape square test.

## Actual integer family at 32

The two reverse tapes are:
```text
00100011011011011111111111001011
00001011111111101111111100001011
```
Fix (k=7), and put
```text
B = 28633905319903232 + 58498535041007616 u
A = 123776599580475392
C = 60586259651158916
D = 90879389476738369.
```
For every integer (u\ge0), the tape paths are integral and positive; their sources are distinct and both are less than (B-5). In each case the first intersection with the corresponding seed prefix is the specified landing, not just an equality of residues. The two marked sums are exactly (Au+C) and ((3A/2)u+D). Since (3C-2D=10), the shared square test is (3x^2-2y^2=10, x^2\equiv C\pmod A).

Here is an exact compressed integer witness, not a local-solvability assertion. Use
```text
E = 1396758314638357
[x,y]^T = [[5,4],[6,5]]^E [2,1]^T
u = (x^2-C)/A
n = 28633905319903232 + 58498535041007616 u - 5.
```
The matrix preserves (3x^2-2y^2); binary modular powering gives (x\equiv42399769442306078\pmod A), whose square is (C\pmod A). Its entries are positive and (x^2>C) already at the twentieth power, so (u) is a nonnegative **integer**. The same norm identity gives (y^2=(3A/2)u+D) identically. Adding any nonnegative multiple of (15472074946510848) to (E) gives further witnesses: the matrix to that power fixes ((2,1)\bmod A), checkable by the same finite binary powering. The exponent is a compact representation. The addendum classifies exponents for these specific tapes at k=7, not across other length-32 tape pairs. The maximum of the two lengths is therefore optimally 32. Ordinary joins, unbounded stopping times and the Collatz conjecture are not addressed by this result.

## Independent affine-path and modular witness replay (Python 3)

```python
from fractions import Fraction as F

E=1396758314638357
S,Q=28633905319903232,58498535041007616
A,C=123776599580475392,60586259651158916
D=90879389476738369
words=("00100011011011011111111111001011","00001011111111101111111100001011")

# In these pairs the first entry is the slope in u, the second the constant.
def scale(v,a,b=0): return (v[0]*a,v[1]*a+b)
def walk(j,w):
    v=(F(3**j*Q,2**j),F(3**j*S,2**j)-(7,10)[j-1])
    y=v
    seen=[v]
    for c in w:
        nxt=scale(v,2) if c=="0" else scale(v,F(2,3),-F(1,3))
        assert all(t.denominator==1 for t in nxt)
        assert nxt[0]>0 and nxt[1]>0
        assert (int(nxt[0])%2,int(nxt[1])%2)==(0,int(c))
        assert (scale(nxt,F(1,2)) if c=="0" else scale(nxt,F(3,2),F(1,2))) == v
        v=nxt
        seen.append(v)
    assert 0<v[0]<Q and 0<v[1]<S-5
    assert w[0]=="0" and len(w)==32
    main=[(Q,S-5)] + ([(3*Q//2,3*S//2-7)] if j==2 else [])
    def never(s,t):
        a,b=s[0]-t[0],s[1]-t[1]
        return b!=0 if a==0 else (-b/a<0 or (-b/a).denominator!=1)
    assert all(never(s,t) for i,s in enumerate(seen) for t in seen[:i]+main)
    return tuple(sum(t) for t in zip(y,v)),v

assert (S%(8**8),Q%(8**8))==(8**7,0)
(x,z1),(y,z2)=walk(1,words[0]),walk(2,words[1])
assert x==(A,C) and y==(3*A//2,D)
assert 3*C-2*D==10
assert z1[0]<z2[0] and z1[1]<z2[1]

def mul(M,N,p):
    return tuple(tuple(sum(M[i][k]*N[k][j] for k in range(2))%p for j in range(2)) for i in range(2))
def matpow(e,p):
    U=((5,4),(6,5)); V=((1,0),(0,1))
    while e:
        if e&1: V=mul(V,U,p)
        U=mul(U,U,p); e//=2
    return V
V=matpow(E,A)
xx,yy=[(2*i+j)%A for i,j in V]
assert (xx*xx-C)%A==0
# Independent check of the second square residue at its own modulus.
V=matpow(E,3*A//2)
yx,yy=[(2*i+j)%(3*A//2) for i,j in V]
assert (yy*yy-D)%(3*A//2)==0
assert xx==42399769442306078
T=15472074946510848
Z=matpow(T,A)
assert [(2*i+j)%A for i,j in Z]==[2,1]
smallX,smallY=2,1
for _ in range(20): smallX,smallY=5*smallX+4*smallY,6*smallX+5*smallY
assert smallX**2>C
for a,b,e,p in [(11268536098,15046824627,-25632878806,41),
                (11268536098,11265659571,-14177660118,43),
                (10194794274,12607836851,23154247204,773)]:
    assert all(p%d for d in range(2,int(p**.5)+1))
    assert e%p==0 and e%(p*p)!=0 and pow(a*b,(p-1)//2,p)==p-1
print("exact integer family verified")


```

## Complete length-31 bank replay (C++17)

The all-odd inverse lower envelope is iterated only as a pruning test: if it finishes above the seed throughout (B\ge2^{21}), then it was positive throughout, hence every other branch is at least as large. Final reverse integrality requires the displayed ternary cylinder; dispensing with intermediate positivity or any other guard during the scan only enlarges the excluded bank. The square guards use prime factorization of (2^\ell+3^h); (h\le30) here, so the sieve reaches beyond the square-root bound. Compile with `g++ -O3 -std=c++17`. Output must have bank sizes above and the three pairs shown.

```cpp
#include <bits/stdc++.h>
using namespace std;
using I=__int128_t; using U=uint64_t;
I pp[48],tt[48], B0=I(1)<<21;
I M(I a,I p){a%=p;return a<0?a+p:a;}
I iv(I a,I p){I x=a,y=p,c=1,d=0;while(y){I q=x/y;I z=x%y;x=y;y=z;z=c-q*d;c=d;d=z;}return M(c,p);}
U pw(U a,U n,U p){U r=1;for(;n;n>>=1,a=I(a)*a%p)if(n&1)r=I(r)*a%p;return r;}
map<pair<int,int>,vector<pair<U,int>>> fs;
vector<int> primes;
const vector<pair<U,int>>& factors(int l,int h){auto [it,inserted]=fs.try_emplace({l,h});if(inserted){U m=tt[l]+pp[h];for(U p:primes){if(p*p>m)break;if(m%p==0){int e=0;do{m/=p;e++;}while(m%p==0);it->second.push_back({p,e});}}if(m>1)it->second.push_back({m,1});}return it->second;}
struct W{U bits;int l,h;I R,r;};
vector<W> bank[3];
int L,j,z;
bool guard(int l,int h,I b,I d){I C=(b-z*d)/tt[j],D=d/tt[j];if(!C)return true;
 I c=C;int v=0;while(c%2==0){c/=2;v++;}
 if(v+3<=21-j&&(v%2||M(c*D,8)!=1))return false;
 for(auto [p,e]:factors(l,h)){int v=0;I c=C;while(v<e&&c%p==0){v++;c/=p;}if(v!=e&&(v%2||pw(M(c*D,p),(p-1)/2,p)!=1))return false;}
 return true;
}
void dfs(I a,I b,I d,int h,int l,U w){
 I g=pp[min(h,j)];if(b%g)return;
 if(a<d){if(a*B0+b>=(B0-5)*d)throw 7;
  if(guard(l,h,b,d)){I r=pp[max(0,h-j)],R=r==1?0:M((-b/g)*iv(M(a/g,r),r),r);bank[j].push_back({w,l,h,R,r});}}
 else{if(a*B0+b<(B0-5)*d)throw 8;
  if(l<L){I D=tt[L-l],Q=pp[L-l],pa=a*D,pb=D*(b-d)+d*Q,pd=d*Q;if(pa>=pd&&pa*B0+pb>=(B0-5)*pd)return;}}
 if(l<L){dfs(2*a,2*b,d,h,l+1,w);dfs(2*a,2*b-d,3*d,h+1,l+1,w|(U(1)<<l));}
}
string word(W a){string out;for(int l=0;l<a.l;l++)out+=char('0'+((a.bits>>l)&1));return out;}
int main(int argc,char**argv){
 L=31;
 vector<bool> sieve(15000000,true);for(int i=3;i<(int)sieve.size();i+=2)if(sieve[i]){primes.push_back(i);if((long long)i*i<(int)sieve.size())for(int k=i*i;k<(int)sieve.size();k+=2*i)sieve[k]=false;}
 pp[0]=tt[0]=1;for(int i=1;i<48;i++){pp[i]=3*pp[i-1];tt[i]=2*tt[i-1];}
 for(j=1;j<=2;j++){z=j==1?7:10;dfs(2*pp[j],-2*z*tt[j],tt[j],0,1,0);
  map<pair<int,int>,int> out;for(auto a:bank[j])out[{a.r==1?3:(int)(a.R%3),a.l}]++;
  cerr<<"BANK "<<j<<' '<<bank[j].size();for(auto [k,n]:out)cerr<<' '<<k.first<<':'<<k.second<<':'<<n;cerr<<endl;}
 // Only keeping first indices on exact residues with at least one compatible Y
 unordered_map<U,vector<int>> roots,anc;auto key=[](I r,I R){return U(r+R);};
 for(int i=0;i<(int)bank[2].size();i++){auto b=bank[2][i];roots[key(b.r,b.R)].push_back(i);
  for(I r=b.r;r>=1;r/=3)anc[key(r,b.R%r)].push_back(i);}
 map<int,U> hist;
 for(auto a:bank[1]){
  auto hit=[&](auto &m,U k){auto it=m.find(k);if(it!=m.end())for(auto i:it->second){auto b=bank[2][i];hist[max(a.l,b.l)]++;cout<<word(a)<<' '<<(U)a.R<<' '<<(U)a.r<<' '<<word(b)<<' '<<(U)b.R<<' '<<(U)b.r<<'\n';}};
  hit(anc,key(a.r,a.R));for(I r=a.r/3;r>=1;r/=3)hit(roots,key(r,a.R%r));
 }
 cerr<<"PAIRS ";for(auto [k,n]:hist)cerr<<k<<':'<<n<<' ';cerr<<endl;
}

```

## Addendum: the full exponent bank for these two tapes at k=7

Both tapes have length 32 and 21 odd inverse moves. In general the matching pair of length and odd count forces the raw sum slopes to be in ratio 3:2, independent of the order of inverse moves: a landing's slope and its rival's slope sum to (3/2)^j (1+2^length/3^oddcount). The intercepts carry the tape order. This gives a way to look for small discriminants before trying general Pell machinery.

There are exactly two positive-root Pell orbits, represented by (2,1) and (6,7). Indeed 3x+y√6 has norm 30. Reduce it by powers of 5+2√6 into [√30,(5+2√6)√30). The new x,y are integral, with 1≤x≤9 and 0≤y≤10. Direct substitution gives exactly those two representatives. Positive x,y in each orbit use nonnegative exponents.

For each representative, **16 exponent classes modulo 15472074946510848** are marked, exactly. The least exponents are 1396758314638357 and 1641073702077031 respectively, so the displayed witness is the least seed for these two tapes at k=7. This does not claim it is the least seed among all tape pairs. To check completeness, factor A as 2^23 times p=14755320499. Over the odd prime the two square-root choices for each coordinate give at most four solutions of the fixed-norm condition. On a split norm torus one coordinate 3x+√6 y recovers both, and the checked multiplier has order p−1, so the four verified phases exhaust the odd possibilities. The dyadic orbit closes after 2^21 steps and has eight marked phases. Exactly 16 pairs of phases agree on the parity needed to glue them. The norm and original affine replay then give genuine integer witnesses, not just a count of local tests.

```python
from math import gcd, lcm

p=14755320499
C=60586259651158916
A=123776599580475392
T2=2097152
P=p-1
Q=lcm(T2,P)
s=3423591948
U=(5+2*s)%p
assert all(p%i for i in range(2,121472))
assert s*s%p==6
assert P==2*3*1523*1614721
assert all(all(q%d for d in range(2,int(q**.5)+1)) for q in (2,3,1523,1614721))
assert all(pow(U,P//q,p)!=1 for q in (2,3,1523,1614721))
assert [(x,y) for x in range(1,10) for y in range(11) if 3*x*x-2*y*y==10]==[(2,1),(6,7)]
for (x,y),odd,expect in [
 ((2,1),[5666050279,4920977179,12298637428,13043710528],1396758314638357),
 ((6,7),[9834343318,9089270218,1711609969,2456683069],1641073702077031)]:
    # 3x+sqrt(6)y determines the other coordinate on this norm-30 conic.
    t0=(3*x+s*y)%p
    for e in odd:
        t=t0*pow(U,e,p)%p
        X=(t+30*pow(t,-1,p))*pow(6,-1,p)%p
        assert (X*X-C)%p==0
    assert len(set(odd))==4 # exactly 2 choices of x, 2 of y
    z,w=x,y
    ev=[]
    for e in range(T2):
        if (z*z-C)%(2**23)==0: ev.append(e)
        z,w=(5*z+4*w)%2**23,(6*z+5*w)%2**23
    assert (z,w)==(x,y)
    assert len(ev)==8
    classes=set()
    g=gcd(P,T2)
    for e in odd:
        for r in ev:
            if (e-r)%g==0:
                classes.add((r+T2*((e-r)//g*pow(T2//g,-1,P//g)%(P//g)))%Q)
    assert len(classes)==16 and min(classes)==expect
    print(Q, len(classes), min(classes))

```
