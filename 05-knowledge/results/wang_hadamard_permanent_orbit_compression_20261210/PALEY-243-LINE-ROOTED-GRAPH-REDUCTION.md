# Three more coefficients vanish in the order-244 line quotient

Write B for the 81-row skew line quotient over W=F₂₄₃/F₃. The [rank screen](PALEY-243-LINE-RANK-SCREEN.md) reduced the order-244 fifth digit to degrees 8,10,12,14,16,18,20 of per(I+zB). This note proves that **degrees 8, 10 and 12 contribute zero modulo 243**. Only 14,16,18,20 now remain. Neither the digit itself nor Wang's conjecture is resolved.

## Root first, then spend only the needed denominator precision

For a directed graph G with at least one vertex let R(G) be its unrestricted signed homomorphism sum with one specified vertex fixed at 0. Since B is translation invariant, the unrestricted sum is 81R(G), regardless of which vertex was fixed. The same holds with all vertex images required distinct.

For an even cycle profile λ of total degree k, let G_λ be the disjoint cycles, and z_λ=∏_s s^(m_s)m_s! for its cycle counts m_s. Odd cycles cancel in the injective sum by reversing one such cycle; the surviving cycle types contribute

    C_k = (81/L) F_k,
    F_k = Σ_λ (L/z_λ) Σ_π μ(π) R(G_λ/π),
    L = lcm_λ z_λ.

Here π identifies vertices as in [the skew-conference graph expansion](SKEW-CONFERENCE-OCTAHEDRAL-COEFFICIENT.md). It recovers injectivity by μ(π)=∏_(A∈π)(−1)^(|A|−1)(|A|−1)!. The factor L can contain 3; keep F_k modulo 3^(1+v₃(L)) to obtain C_k mod 243 after division. For k=8,10,12, L is respectively 384,3840,46080, so the needed moduli are **9,9,27**, not 243 times the entire integer denominator.

If the quotient graph has a loop it is zero. If disconnected its rooted sum is divisible by 81, hence is zero at these three working moduli. For a degree-two vertex choose the root in the remaining graph. Since B²=−243I+3J, removing the two-edge path contributes 3 with the appropriate orientation sign, without identifying the neighbors at the working modulus. A degree-one vertex gives zero by the row sum B1=0. The same tests can be repeated on the remaining graph. Finally merge identical multiplicity patterns under vertex permutations, tracking edge orientation signs; a pattern whose automorphism reverses its sign gives zero. This computes a small graph ledger before doing any 81-point summation.

## The reduced ledger and its exact cancellations

Each key is the upper-triangle list of edge multiplicities, encoded a=0,b=1,c=2,d=3. The reference orientation is from the smaller to the larger vertex label. The listed weights are in F_k, at its working modulus.

| Degree | Vertices | Key | Weight |
|---|---:|---|---:|
| 8 | 4 | abddba | 3 |
| 10 | | no terms | |
| 12 | 4 | adddda | 18 |
| 12 | 6 | aaabdabdadabaaa | 3 |
| 12 | 6 | aaaccacacccaaaa | 18 |
| 12 | 6 | aabbcabcbcbbaaa | 18 |
| 12 | 6 | aabbcbacbcabbaa | 18 |
| 12 | 6 | abbbbbbbbabbbba | 9 |

* The four-vertex graphs become ordinary four-cycles modulo 3, since B_(ab)^3≡B_(ab). Their rooted sums are (B⁴)_(00), up to sign, hence zero modulo 3. Their ledger weights make this sufficient.
* The lone six-vertex weight-3 term is a six-cycle alternating single and triple edges. Let T be B cubed **entry by entry**. Its rooted hom sum is, up to sign, (BTBTBT)_(00). Both matrices are circulant on the abelian group W, hence commute. Also B³≡3JB=0 mod 9, so this rooted sum vanishes modulo 9, exactly the required precision.
* Every remaining six-vertex term has weight divisible by 9, and needs only its rooted sum mod 3. The [line symbol](PALEY-243-LINE-RANK-SCREEN.md) is a polynomial of degree at most three over F₃ in the four coordinates. The rooted product with twelve edge copies thus has total polynomial degree ≤36 in the five unrestricted vertex labels. A monomial can have a nonzero sum over the twenty independent F₃ coordinates only when each exponent is positive and even. That needs degree at least 40. All these rooted sums are therefore zero mod 3.

This proves all three coefficient cancellations. The same denominator accounting applies to degrees 14,16,18,20; at moduli where 81 does not vanish, disconnected cores must no longer be discarded wholesale. The [seminar's move from approximate phase recovery to exact smaller tests](https://app.slack.com/archives/C0CR5PHT4LR/p1796898927914539) suggested matching each graph contribution to the actual precision its coefficient requires.

## Exact ledger replay

Compile as C++20 and run with argument 8, 10 or 12. The graph reduction and denominator identities above explain the code; it does not evaluate a large permanent. The degree-8 and degree-10 ledgers also match a separate JavaScript partition enumeration that canonicalized every graph immediately rather than first collecting by labeled key.

```cpp
#include <algorithm>
#include <bit>
#include <array>
#include <cstdint>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <unordered_map>
#include <vector>
using namespace std;
int mod=27,k, labels[20],mu[20],e1[20],e2[20]; unsigned avoid[20],has[20];
long long L=1, seen=0; vector<vector<int>> types;vector<long long> den;
unordered_map<uint64_t,int> raw,can;
int m(int a){return (a%mod+mod)%mod;}
void consume(int n,int w){
 int D[16]{},A[16][16]{};for(int z=0;z<k;z++){int a=labels[e1[z]],b=labels[e2[z]];if(a==b)return;A[a][b]++;A[b][a]++;D[a]++;D[b]++;if(a>b)w=-w;}
 unsigned mask=(1u<<n)-1;
 while(popcount(mask)>1){
  int x=-1;unsigned reach=mask&-mask,last=0;
  for(unsigned u=mask;u;u&=u-1){int i=countr_zero(u);if(D[i]<=1)return;if(D[i]==2)x=i;}
  while(reach!=last){unsigned Q=reach^last;last=reach;for(;Q;Q&=Q-1){int i=countr_zero(Q);for(unsigned u=(mask^reach);u;u&=u-1){int j=countr_zero(u);if(A[i][j])reach|=1u<<j;}}}
  if(reach!=mask)return;
  if(x<0)break;
  int h[2],t=0;for(unsigned q=mask;q;q&=q-1){int y=countr_zero(q);for(int z=0;z<A[x][y];z++)h[t++]=y;}
  w=m(w*3*(h[0]<x?1:-1)*(x<h[1]?1:-1));if(!w)return;
  for(int y:h){D[y]--;A[x][y]--;A[y][x]--;}
  mask^=1u<<x;
 }
 uint64_t key=0;for(unsigned u=mask;u;u&=u-1){int i=countr_zero(u);for(unsigned q=u&(u-1);q;q&=q-1){int j=countr_zero(q);key=(key<<4)|A[i][j];}}
 key|=uint64_t(popcount(mask))<<60;
 raw[key]=m(raw[key]+w);seen++;
}
void go(int i,int n,int w){
 if(i==k){consume(n,w);return;}
 for(int j=0;j<=n;j++){if(has[j]&avoid[i])continue;int f=j<n?-mu[j]:1,v=m(f*w);if(!v)continue;
  labels[i]=j;mu[j]++;has[j]|=1u<<i;go(i+1,max(n,j+1),v);has[j]^=1u<<i;mu[j]--;}
}
int main(int argc,char**argv){
 k=argc>1?atoi(argv[1]):12;if(k!=8&&k!=10&&k!=12)return 1;mod=k==12?27:9;
 vector<int> t;function<void(int,int)> part=[&](int n,int b){if(!n){types.push_back(t);return;}for(int j=b;j<=n;j+=2){t.push_back(j);part(n-j,j);t.pop_back();}};part(k,2);
 for(auto&t:types){long long z=1;int f[20]{};for(int j:t){z*=j;z*=++f[j];}den.push_back(z);L=lcm(L,z);}
 for(size_t h=0;h<types.size();h++){int i=0,j=0;fill(avoid,avoid+20,0);for(int a:types[h]){for(int r=0;r<a;r++){
  int u=i+r,v=i+(r+1)%a;e1[j]=u;e2[j++]=v;avoid[max(u,v)]|=1u<<min(u,v);
 }i+=a;}
 mu[0]=1;has[0]=1;go(1,1,m(L/den[h]));
 }
 for(auto [key,w]:raw)if(w){int n=key>>60;int A[7][7]{};uint64_t u=key&((1ULL<<60)-1);for(int i=n-2;i>=0;i--)for(int j=n-1;j>i;j--){A[i][j]=A[j][i]=u&15;u>>=4;}
  array<int,7> p; iota(p.begin(),p.end(),0);uint64_t best=-1;int sign=0;
  do{uint64_t val=0;int s=1;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){int z=A[p[i]][p[j]];val=(val<<4)|z;if(p[i]>p[j]&&(z&1))s=-s;}
  if(val<best){best=val;sign=s;}else if(val==best&&sign!=s)sign=0;
  }while(next_permutation(p.begin(),p.begin()+n));
  if(sign){best|=uint64_t(n)<<60;can[best]=m(can[best]+sign*w);}
 }
 cerr<<"k "<<k<<" mod "<<mod<<" L "<<L<<" seen "<<seen<<" raw "<<raw.size()<<"\n";
 map<uint64_t,int> out(can.begin(),can.end());for(auto [key,w]:out)if(w){int n=key>>60;string s;for(int i=0;i<n*(n-1)/2;i++)s+='a'+((key>>(4*i))&15);reverse(s.begin(),s.end());cout<<n<<" "<<s<<" "<<w<<"\n";}
}
```
