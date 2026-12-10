# Order-252 Williamson: both classes certify at 7

For the two [MathCheck length-63 Williamson representatives](https://cs.uwaterloo.ca/~cbright/willsat/williamson-63.txt), the permanent of the full order-252 array is respectively **6 and 4 mod 7**. This proves nonvanishing for this Williamson subclass by an independent odd-prime test. It is not a proof for all order-252 Hadamards or for Wang's full conjecture; [Lavi reports](https://yair-lavi.com/mincs-list/problem-5/index.html) broader results below order 512.

The source rows were checked directly for symmetry and all cyclic autocorrelation equations. Simultaneous translation by nine has order seven and acts freely. In the permanent sum only the equivariant permutations survive mod 7. Each matched pair of orbits contributes the sum of its seven possible entries raised to the seventh power. The entries are signs, so the lift is just the 36-by-36 orbit-sum matrix Q. Apply the Williamson array to these symmetric compressed length-nine rows. Here each row is listed by its first five coordinates, with the other four filled by symmetry:

| MathCheck row | A | B | C | D |
|---|---|---|---|---|
| 1 | (5,−1,−1,1,−1) | (−7,1,1,−1,1) | (5,−1,−1,−5,−1) | (5,−1,−1,−5,−1) |
| 2 | (1,3,−3,5,−3) | (5,3,1,−3,−1) | (5,1,−3,1,3) | (−3,−1,−1,−1,−1) |

Both satisfy QᵀQ=252I over the integers. Evaluate per(Q) by the prefix-orbit rule in the [block-nine proof](WILLIAMSON-36-NONVANISHING.md). The seven residue classes of each partial output vector are stored as bit masks. At 7 the zero coordinates on adding two halves are the unions of intersections of bins j with −j; any such coordinate kills the term. The weighted full-support input counts in the signed Glynn sum are 435984256 and 268262584. The residues are not inferred from these counts: the signed products are summed exactly mod 7.

## Mixed length Smith law

The two ambient arrays also give an exact illustration of why character-by-character CRT information improves on overall rank, in the spirit of the [seminar's multiple phase-vector bins](https://app.slack.com/archives/C0CR5PHT4LR/p1796891578783689). This generalizes the [prime-power Williamson law](WILLIAMSON-CYCLIC-SMITH.md), not its permanent conclusions.

Let the symmetric circulant length be m=Ld, where L=p^e, p odd and gcd(p,d)=1. Factor x^d−1 into its distinct monic irreducibles f over F_p, so the circulant ring splits into F_p[x]/(f^L). Use the ordinary four polynomial symbols a,b,c,d₀ (the last label avoids ambiguity with d). At each f put

    α_f = min v_f(a),v_f(b),v_f(c),v_f(d₀),
    δ_f = v_f(a²+b²+c²+d₀²),
    s_f = min(L, α_f),   r_f = min(L, δ_f−α_f).

Use infinity for zero; if all four symbols are zero take s_f=r_f=L. If only the norm is zero take r_f=L. For Williamson Hadamards, s_f+r_f≥L. Then the f-sector contributes

    2·deg(f)·(2L−s_f−r_f)

to the rank mod p, and its contribution to ker(H)/im(Hᵀ) is four cyclic copies of F_p[x]/(f^(s_f+r_f−L)). At reciprocal factors the pair of truncated exponents is the same. At f=x−1 the symmetric-subring proof gives even untruncated exponents for some lifts, as before; the global polynomial representatives need not make those lift exponents even beyond saturation.

Proof: split the quaternion algebra over F_p as in the prime-power case and use the DVR F_p[x] localized at (f). The two Smith exponents are the minimum entry valuation and the determinant valuation minus the first. Their adjugate pair is in reverse order up to units. Reduce at f^L and apply CRT. The rank and homology each follow coordinatewise; every length-one f-stage has dimension deg(f) over F_p. For reciprocal factors, x→x^(-1) induces an isomorphism between their local rings with truncated length L and fixes the symmetric symbols, so the truncated Smith exponents agree without comparing lifts.

For m=63, p=3, L=9, d=7 there are two factors: x−1 and Φ₇ (irreducible since 3 has order six mod 7). Direct polynomial division of the source rows and their sum of squares gives:

| MathCheck row | (α,δ) at x−1 | (s,r) there | (α,δ) at Φ₇ | (s,r) there | Total rank |
|---|---|---|---|---|---:|
| 1 | (0,10) | (0,9) | (0,9) | (0,9) | 126 |
| 2 | (0,9) | (0,9) | (1,9) | (1,8) | 126 |

Dense row elimination over F₃ independently gives rank 126 for both. The second array has no unit quaternion block at the nontrivial factor, yet has maximal overall rank: the pair (1,8) splits the sector differently from (0,9). This is a concrete counterexample to extending the augmentation-sector parity shortcut to every factor.

## Replay

Compile as C++20 with optimization and run with argument 0 or 1. The first output is the full-support signed input count; the second is the permanent residue. For an independent Ryser replay, in the partial vector replace `((x>>j)&1?-1:1)` by `((x>>j)&1)`, turn off sign-complement symmetry by restricting `neg` to `{0}`, and omit the final multiplication by 4 at every coordinate (Ryser has no Glynn normalization). This returns the same residues 6 and 4, with different nonzero counts 439443456 and 267192210.

```cpp
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
using U=uint64_t;
constexpr int M=9,Q=1<<(2*M),N=4*M;
constexpr U ALL=(U(1)<<N)-1;
const int W[4][4]={{1,2,3,4},{-2,1,-4,3},{-3,4,1,-2},{-4,-3,2,1}};
struct Row { std::array<U,7> bins{}; std::array<int8_t,N> exact{}; };
int mod(int z,int p){z%=p;return z<0?z+p:z;}
const int boards[2][4][9]={{{5,-1,-1,1,-1,-1,1,-1,-1},{-7,1,1,-1,1,1,-1,1,1},{5,-1,-1,-5,-1,-1,-5,-1,-1},{5,-1,-1,-5,-1,-1,-5,-1,-1}},
{{1,3,-3,5,-3,-3,5,-3,3},{5,3,1,-3,-1,-1,-3,1,3},{5,1,-3,1,3,3,1,-3,1},{-3,-1,-1,-1,-1,-1,-1,-1,-1}}};
int main(int argc,char**argv){
 int id=argc>1?atoi(argv[1]):0;
 if(id<0||id>=2)return 6;
 std::array<std::array<int,N>,N> H{};
 for(int i=0;i<N;i++)for(int j=0;j<N;j++){
  int z=W[i/M][j/M],d=mod(j%M-i%M,M); d=std::min(d,M-d);
  int a=boards[id][abs(z)-1][d];
  H[i][j]=(z<0?-1:1)*a;
 }
 for(int i=0;i<N;i++)for(int k=0;k<N;k++){
  int h=0;for(int j=0;j<N;j++)h+=H[j][i]*H[j][k];
  if(h!=(i==k?252:0))return 2;
 }
 std::vector<Row> part[2];part[0].resize(Q);part[1].resize(Q);
 for(int h=0;h<2;h++)for(int x=0;x<Q;x++)for(int i=0;i<N;i++){
  int s=0;for(int j=0;j<2*M;j++)s+=((x>>j)&1?-1:1)*H[i][2*M*h+j];
  part[h][x].exact[i]=s;
  part[h][x].bins[mod(s,7)]|=U(1)<<i;
 }
 std::vector<int> orbit(Q);
 for(int x=0;x<Q;x++)if(!orbit[x]){
  int cnt=0;
  for(int shift=0;shift<M;shift++)for(int refl:{1,-1})for(int neg:{0,1}){
   int y=0;for(int i=0;i<2*M;i++){
    int j=M*(i/M)+mod(refl*(i%M)+shift,M);
    y|=(((x>>i)&1)^neg)<<j;
   }
   if(!orbit[y]){orbit[y]=-1;++cnt;}
  }
  orbit[x]=cnt;
 }
 long long sum=0,count=0,prefix=0;
 for(int a=0;a<Q;a++)if(orbit[a]>0){
   int weight=orbit[a];prefix+=weight;auto &A=part[0][a];
   for(int b=0;b<Q;b++){
     auto &B=part[1][b];U zero=0;
     for(int j=0;j<7;j++)zero|=A.bins[j]&B.bins[(7-j)%7];
     if(zero)continue;
     count+=weight;
     int val=std::popcount((unsigned)(a^b))&1?-weight:weight;
     for(int i=0;i<N;i++)val=val*(A.exact[i]+B.exact[i])%7;
     sum+=val;
   }
 }
 if(prefix!=Q)return 5;
 int r=mod(sum%7,7);for(int i=0;i<N;i++)r=r*4%7;
 std::cout<<count<<" "<<r<<"\n";
}
```
