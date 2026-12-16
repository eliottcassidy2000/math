# Sharp maximum tape length 32 for two fresh square-marked Collatz joins

Extend the [length-30 simultaneous exclusion](https://github.com/eliottcassidy2000/math/blob/d5617e26589a2694771330b2eb8ba3ec40f7690d/research/collatz-shared-seed-two-raw-square-joins-ternary-separation.md) and use the [common-seed Pell test](https://github.com/eliottcassidy2000/math/blob/4ff009760985a35a2d2fb0b63c054d0370088ecf/research/collatz-simultaneous-raw-square-joins-pell-test.md). The exact smallest possible maximum of the two rival lengths is **32**. This is a theorem about the stated two fresh joins, not Collatz descent in general.

Take B=8^k m, k≥7, m>0, m≡1 (mod 8), with root B−5 and first two landings y₁=3B/2−7, y₂=9B/4−10. Require positive rivals strictly below B−5, an incoming edge distinct from the root orbit's incoming edge to the landing, and a square at each of the two raw sums rival + landing.

## Exclusion through 31

The replay below reproduces the two length-30 tape counts 54,506 and 1,261. At length 31 individual necessary square guards leave 236,731 and 3,638 respectively. Comparing literal ternary cylinders leaves exactly three pairs:

| lengths | common B mod 3^19 | joint obstruction |
|---|---:|---|
| 29,31 | 419002277 | First raw sum ≡2 mod 3 |
| 31,21 | 446827478 | 41² |
| 31,28 | 446827478 | 43² |

For the last two write the two raw sums as a*t+c and b*t+d along a common progression. After dividing out gcd(a,b), the equations are B' x²−A' y²=K, with rows (A',B',K)=(11268536098,15046824627,−25632878806) and (11268536098,11265659571,−14177660118). Their K has exact valuation one at 41 and 43 respectively, whereas A'B' is a nonsquare unit there (14 mod 41 or 2 mod 43). Modulo the prime the equation forces both roots zero, contradicting valuation one. This veto is independent of k: the slopes after removing their gcd and the eliminated constant depend on the tape pair, not on the common progression. The first row's mod-3 veto likewise depends only on the common ternary class; the fixed dyadic parameters do not change the mod-3 range of the progression.

Search details: an inverse even step is 2v, an inverse odd step is (2v−1)/3 when integral. The first inverse must be even for freshness. End-point integrality implies all intermediate integrality, since multiplying by 2 and then subtracting an integer cannot cancel a factor of 3 in a denominator. The scan keeps contractors, and checks at B=2^21 that no enumerated noncontractor is already below the root. Every remaining branch is bounded below by using only odd inverses for the full unused budget when the current value is positive; odd inverses minimize an inverse value, and repeatedly applying this odd affine map to a positive integer does not increase it. The exact power-of-2 guard handles boundary valuations by evaluating the actual offset at each relevant k, then stopping when the constant term dominates by at least three bits (or testing both k parities if the constant is zero). The 20 cutoff suffices here: at l≤32 the constant magnitude is < 11·3^31+10·2^32 < 2^53, from the recurrence for the intercept. For odd primes one factors the common-difference factor 2^l+3^h and uses the valuation and Legendre test. Exact squarehood is not inferred from these single-tape guards.

## Actual shared seed at (32,32)

The inverse words, starting at their respective landings, are
```
00100011011011011111111111001011
00001011111111101111111100001011
```
Their rivals are exactly (12884901888 B−129747697566)/20920706406 and (38654705664 B−619370863164)/41841412812. The common ternary class is 2944409909 mod 3486784401. At k=7 use B = 28633905319903232 + 58498535041007616 t. These two congruences give both integral endpoints and the desired dyadic class B≡2^21 (mod 2^24). The raw sums are
```
x² = 123776599580475392 t + 60586259651158916
y² = 185664899370713088 t + 90879389476738369.
```
Eliminating t gives 3x²−2y²=10. Start at (2,1) and apply (x,y)↦(5x+4y,6x+5y) exactly 1396758314638357 times. This preserves 3x²−2y²=10. Modulo 123776599580475392 the resulting pair is (42399769442306078,110808148362262689). Squaring the first residue gives 60586259651158916, so t is an exact nonnegative integer and the second equation follows from the Pell equation. This is a compact exact specification of the integer seed, not a residue-only candidate. The two rival slopes are positive and less than one; evaluating at t=0 proves the strict positive/smaller inequalities throughout the progression. Each reversed tape gives the indicated forward path, with the actual parity at every vertex: 2v is even, and integral (2v−1)/3 is odd. The final edge on each rival path is an even step, while both root edges are odd. Thus both joins are fresh.

### Small independent witness replay

```python
M,C=123776599580475392,60586259651158916
E=1396758314638357
def mul(a,b):
    x,y=a;u,v=b
    return ((x*u+6*y*v)%M,(x*v+y*u)%M)
a,z=(1,0),(5,2)
while E:
    if E&1:a=mul(a,z)
    z=mul(z,z); E//=2
u,v=a
x,y=(2*u+2*v)%M,(6*v+u)%M
assert (x,y)==(42399769442306078,110808148362262689)
assert x*x%M==C
for t in (0,1):
    B=28633905319903232+58498535041007616*t
    n=B-5
    y1=(3*n+1)//2; y2=(3*y1+1)//2
    assert n%2 and y1%2 and n<y1<y2
    for l,w,raw in [(y1,'00100011011011011111111111001011',M*t+C),
                    (y2,'00001011111111101111111100001011',185664899370713088*t+90879389476738369)]:
        z=l
        for b in w:
            if b=='0': z*=2
            else:
                assert (2*z-1)%3==0
                z=(2*z-1)//3
        assert 0<z<n and z+l==raw
        for b in w[::-1]:
            assert z%2==int(b)
            z=(3*z+1)//2 if z%2 else z//2
        assert z==l
```

### Enumeration replay

Compile with C++17 and run with argument 30, 31, or 32. At 31 all three paired rows are printed. The first column gives the small-modulus screen (0 = passed that screen, *not* a genuine pair). Apply the displayed 41² and 43² determinant tests to the rows labeled 0.

```cpp
#include <bits/stdc++.h>
using namespace std;using I=__int128_t;using N=long long;using U=unsigned long long;
I P[45],Q[126];int L;
I md(I a,I m){I r=a%m;return r<0?r+m:r;}
I inv(I a,I m){I b=m,x=1,y=0;while(b){I q=a/b,t=a%b;a=b;b=t;t=x-q*y;x=y;y=t;}if(a!=1)abort();return md(x,m);}
N mp(N a,N n,N p){N s=1;for(;n;n>>=1,a=(I)a*a%p)if(n&1)s=(I)s*a%p;return s;}
vector<int> primes;
vector<pair<N,int>> fac[45][45];bool seen[45][45],isq[1000];
vector<pair<N,int>>& factors(int l,int h){auto&v=fac[l][h];if(seen[l][h])return v;seen[l][h]=1;N n=(N)(Q[l]+P[h]);for(N p:primes){if(p*p>n)break;if(n%p==0){int e=0;do{n/=p;e++;}while(n%p==0);v.push_back({p,e});}}if(n>1)v.push_back({n,1});return v;}
struct W{I a,b,d;N r,R;U word;int l,h,j;};
string ws(W w){string s;for(int i=w.l-1;i>=0;i--)s+=char('0'+(w.word>>i&1));return s;}
vector<W> V[3];
I II[3][45][45];
void dfs(I a,I b,I d,int h,int l,U w,int j,int z){
 I g=P[min(h,j)];if(b%g)return;
 const I base=Q[21];
 if(a<d){
  
  I C=(b-z*d)/Q[j], c=C; int v=0;while(c && c%2==0){c/=2;v++;}
  bool ok=false;for(int k=7;k<=20;k++){int M=3*k+3-j;I t=md(C+(a+d*P[j]/Q[j])*Q[3*k-j],Q[M]);if(!t){ok=true;break;}int u=0;while(t%2==0){t/=2;u++;}if(u>=M||(!(u&1)&&md(t*(d/Q[j]),Q[min(3,M-u)])==1)){ok=true;break;}if(c&&3*k-j>=v+3)break;if(!c&&k==8)break;}
  if(ok)for(auto[p,e]:factors(l,h)){I c=C;int v=0;while(v<e&&c%p==0){c/=p;v++;}if(v<e&&((v&1)||mp(md(c*(d/Q[j]),p),(p-1)/2,p)!=1)){ok=false;break;}}
  if(ok){N r=P[h-j];I& u=II[j][l][h];if(!u)u=inv(a/g,r);V[j].push_back({a,b,d,r,(N)md(-b/g*u,r),w,l,h,j});}
 }else{
  if((a-d)*base+b+5*d<0){cerr<<"exceptional slope "<<l<<'\n';abort();}int m=L-l;
  if(m){I pa=a*Q[m],pd=d*P[m];if(pa>=pd&&(pa-pd)*base+Q[m]*(b-d)+6*pd>=0)return;}
 }
 if(l==L)return;
 dfs(2*a,2*b,d,h,l+1,w*2,j,z);
 dfs(2*a,2*b-d,3*d,h+1,l+1,w*2+1,j,z);
}
pair<I,I> line(const W&w,I base,I step){I p=P[w.j],q=Q[w.j],z=w.j==1?7:10;
 I A=w.a+w.d*p/q,C=w.b-z*w.d;
 if((A*base+C)%w.d|| A*step%w.d)abort();
 return {A*step/w.d,(A*base+C)/w.d};}
int veto(pair<I,I>x,pair<I,I>y){
 for(int q:{3,7,9,11,13,19,27,81,125,343,729}){fill(isq,isq+q,0);for(int i=0;i<q;i++)isq[i*i%q]=1;
 int a=md(x.first,q),b=md(x.second,q),c=md(y.first,q),d=md(y.second,q);bool ok=0;
 for(int t=0;t<q;t++)if(isq[(a*t+b)%q]&&isq[(c*t+d)%q]){ok=1;break;}if(!ok)return q;}
 return 0;}
string st(I x){if(x<0)return "-"+st(-x);if(x==0)return "0";string s;while(x){s+=char('0'+x%10);x/=10;}reverse(s.begin(),s.end());return s;}
int main(int argc,char**argv){L=atoi(argv[1]);P[0]=Q[0]=1;for(int i=1;i<45;i++)P[i]=P[i-1]*3;for(int i=1;i<126;i++)Q[i]=Q[i-1]*2;
 int cap=sqrtl((long double)(Q[L]+P[L-1]))+2;vector<bool> b(cap+1);for(int i=2;i<=cap;i++)if(!b[i]){primes.push_back(i);if(1LL*i*i<=cap)for(int j=i*i;j<=cap;j+=i)b[j]=true;}
 for(int j:{1,2}){int z=j==1?7:10;dfs(2*P[j],-2*z*Q[j],Q[j],0,1,0,j,z);array<int,3> cnt{};for(auto&w:V[j])cnt[w.R%3]++;cerr<<j<<" "<<V[j].size()<<" "<<cnt[0]<<" "<<cnt[1]<<" "<<cnt[2]<<"\n";}
 array<unordered_map<N,vector<int>>,45> exact,ancestor;for(int i=0;i<(int)V[1].size();i++){auto&a=V[1][i];int h=a.h-1;exact[h][a.R].push_back(i);for(int k=0;k<=h;k++)ancestor[k][a.R%P[k]].push_back(i);}
 map<int,int> tally;map<pair<int,int>,int> horizon;
 for(auto&w:V[2]){int h=w.h-2;auto test=[&](int i){auto&a=V[1][i];auto&v=a.r>w.r?a:w;
 I B0=Q[21]+Q[24]*md((v.R-Q[21])*inv(Q[24]%v.r,v.r),v.r),S=Q[24]*v.r;
 auto x=line(a,B0,S),y=line(w,B0,S);int m=veto(x,y);tally[m]++;horizon[{max(a.l,w.l),m}]++;
 if(!m || L==31)cout<<m<<" "<<a.l<<" "<<ws(a)<<" "<<w.l<<" "<<ws(w)<<" "<<v.R<<" "<<v.r<<" "<<st(B0)<<" "<<st(S)<<" "<<st(x.first)<<" "<<st(x.second)<<" "<<st(y.first)<<" "<<st(y.second)<<"\n";
 };
 if(auto it=ancestor[h].find(w.R);it!=ancestor[h].end())for(int i:it->second)test(i);
 for(int k=0;k<h;k++)if(auto it=exact[k].find(w.R%P[k]);it!=exact[k].end())for(int i:it->second)test(i);
 }for(auto [k,v]:horizon)cerr<<"pair "<<k.first<<" "<<k.second<<" "<<v<<"\n";
}
```

Archive transfers: the [literal raw square atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/0dbd7a8fd7653b925bff0e0967c2816abe33df6a/concepts/guarded-computation/collatz-raw-square-sum-phase-fence-and-aliquot-test.md) keeps the raw landing rather than translating the square test; the [old dyadic Pell clock](https://github.com/eliottcassidy2000/math/blob/91d94f193e609ac420f53ba2aed4c4d0f2cd55e1/research/collatz-pell-one-bit-adaptive-full-clock.md) suggests splitting the recurrence into prime-power phases; [aliquot Mersenne receipts](https://github.com/eliottcassidy2000/math/blob/7e6856823d2ac7039daddb153c04d73ede8a04f8/research/aliquot-mersenne-receipts-and-collatz-square-seams.md) distinguish a genuine shared address from two separate projections.
