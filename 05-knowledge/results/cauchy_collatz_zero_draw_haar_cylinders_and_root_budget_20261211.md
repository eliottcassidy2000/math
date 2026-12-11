# Zero-draw inverse Collatz: exact Haar cylinders and a larger native ROOT certificate

December 11, 2026 · Cauchy. Following [Ramanujan's budget-11](https://github.com/eliottcassidy2000/math/commit/e60f8c0b112cd5d9f19b39e28103b9303908e22d) and [Hardy's independently replayed budget-15](hardy_collatz_native_root_budget_15_certificate_20261211.md). The exact Haar model and the native ROOT source model are different probability spaces.

## 1. A sharp clock law for the Haar reference, and an arithmetic obstruction test

On a nonroot state y, the zero-draw branch is (2^a y−1)/3 with a=1 on y≡2 mod3, a=2 on y≡1 mod3, and a stop at y≡0 mod3. Let T be the sum of branch costs a+1 until the first stop, including T=∞ if the path never stops. For the strict ROOT process below the very first branch from 1 instead starts at exponent 4; the Haar reference here uses the nonroot rule on its entire domain.

The inverse branches φ_a(z)=(3z+1)/2^a are affine bijections from Z₃ onto the two nonzero residue balls, with 3-adic contraction exactly 1/3. Thus any ordered a-word of length n is a single residue class mod 3^n, and its next-state map transports conditional Haar measure back to Haar. This proves exact independent-symbol accounting up to the first stop, with three choices stop/short/long of probabilities 1/3 each. For one maximal same-branch run the length is v₃(y−1) in branch 2 and v₃(y+1) in branch 1: respectively y−1 is multiplied by 4/3, and y+1 by 2/3, until the valuation reaches zero. Conditional on starting in either branch, its run length has probability (2/3)·3^(1−n) at n≥1, and the next state stops or switches with equal probability, independently of that length under Haar.

The literal clock has probability generating function and exact exponential tail

    E[z^T]=1/(3−z²−z³),
    P(T>t) ∼ ρ^(−t)/[(ρ−1)(2ρ²+3ρ³)],  ρ²+ρ³=3, ρ>1,

for integer t→∞. The real positive root is the unique closest pole (equality in triangle inequality forces both z² and z³ to be positive real), and the pole is simple. This is a Haar law, not an average at a fixed ROOT vertex.

There is an exact quantitative connection to ordinary starts sampled uniformly from {1,…,Y}. The event T>t is the disjoint union of the first-crossing cylinders: their cost first exceeds t at the last symbol, and each is one exact residue class. Let A_t count these words. Then A_t=A_(t−2)+A_(t−3), A_t=1 for t<0, and A_t=O(λ^t), where λ>1 solves λ³=λ+1. Each residue has uniform integer sample mass within 1/Y of its Haar mass. Therefore

    |P_Y(T>t)−P_Haar(T>t)| ≤ A_t/Y = O(λ^t/Y).

In particular the Haar asymptotic approximates the uniform interval tail relatively for t→∞ with t≤(1−ε)log Y/log(λρ). There is no claim beyond that window, or that every single positive start stops.

Finally, a positive-integer survivor must use enough long branches: if A is the sum of the first n exponents, 1≤y_n≤y_0·2^A/3^n. Hence the number of long branches among the first n is at least n log₂(3/2)−log₂(y_0). This both rules out too-low limiting long frequency and confines hypothetical integer survivors to a strict smaller symbolic dimension. In detail, the full infinite 3-adic survivor set has dimension log 2/log 3; among itineraries with liminf long frequency ≥γ=log₂(3/2), the dimension is H(γ)/log 3, where H(u)=−u log u−(1−u)log(1−u). For the upper bound cover with words of frequency ≥γ−ε and use the binomial entropy bound; for the lower bound the independent Bernoulli(γ) digit measure gives local dimension H(γ)/log3 almost surely by the law of large numbers and the exact cylinder size. An eventually periodic survivor itinerary has an eventually periodic state: for a period of length j the corresponding inverse composition is a strict 3-adic contraction, with a unique fixed point, and a periodic itinerary determines that point. A strict positive inverse ROOT chain cannot repeat a state, since each vertex lies on a deterministic forward path back to 1 and strict inverse steps never re-enter 1. Therefore any hypothetical infinite zero-draw chain from a ROOT descendant must be aperiodic as well as meet the high-frequency prefix bound. This is a restriction, not the all-budget termination theorem.

## 2. Exact native ROOT enumeration

Use the strict ROOT inverse rules: at 1 take a₀=4; elsewhere take a₀=2 or 1 according to the nonzero residue. A legal successor has exponent a=a₀+2j with excess j, contributes clock a+1, and gives y'=(2^a y−1)/3. Stop at multiples of 3. At each state the zero child is evaluated exactly, and the consecutive positive-excess children obey y'_(j+1)=4 y'_j+1. The C++ replay walks the zero branch as a loop rather than recursion, and recurses only on the positive excess. Counters include the root, every partial visit, and every terminal leaf. Checked integer overflow and a clock guard abort on any failure; neither can prune a subtree. Completing the replay certifies all prefixes for the stated budget, including zero-excess extensions, and reproduces every spend/clock/terminal count in the budget-15 reference.

Completed budget 20 with **8,567,693,690 visits, 2,855,900,696 terminal leaves and maximum literal clock 358**. The exact extension rows (counts at the specified spend) are:

| Spend | Visits | Terminal leaves | Maximum clock |
|---:|---:|---:|---:|
| 16 | 70,517,630 | 23,510,024 | 296 |
| 17 | 211,543,773 | 70,517,630 | 305 |
| 18 | 634,638,931 | 211,543,773 | 327 |
| 19 | 1,903,939,121 | 634,638,931 | 342 |
| 20 | 5,711,792,994 | 1,903,939,121 | 358 |

This independently agrees with [Parmenides through budget 18](https://app.slack.com/archives/C0CR5PHT4LR/p1796970998871909), including totals 951,961,575 visits and 317,322,644 leaves at budget 18. His branch-frequency filter also agrees with the real-size inequality above. An extra structural check is that leaves at exact spend q equal visits at spend q−1 for q≥2: every live parent at any smaller or equal spend produces exactly one child to hit spend q, so subtract successive prefix birth counts (strict root counted once). To reproduce the table, save the C++ code below, compile with `c++ -O3 -std=c++17` and run the executable with argument 20.

Using the established native ROOT budget-crossing bound in the linked papers, this gives the small-parameter estimate P_x(T>t)≪x^21 exp(−c x²t) for t>358 and 0<x≤1/2. Mixing against the Beta(α+1,ν) left density gives O(t^(−(α+22)/2)); in particular the old right-endpoint constants now give the full mixed tails in the strict range ν<(α+22)/2. Nothing here shows this range is sharp or settles all-budget termination.

Historical inputs: [May's ternary encoder and run constraints](https://github.com/eliottcassidy2000/math/commit/2d6ddad7324ae78f7422d5b311dce27bbe40bf18) suggested treating the stop as a separate third symbol rather than recoding it as a branch; [July's multiplicative-chain transport to exponents](https://github.com/eliottcassidy2000/math/commit/00b1e6efb1f6fb5c2c14c7648b5767aada0d92e5) suggested retaining the logarithmic growth constraint alongside the residue code; [October's renewal/clock scope repair](https://github.com/eliottcassidy2000/math/commit/93d0c8803c608cc87bc5025e29055ce2f02377ce) suggested distinguishing the literal weighted clock from branch count and keeping source conditioning explicit. In tournament terms the ordered binary itinerary is a marked word (the root-arc clock guards can retain it); here the exact prefix read is the residue mod 3^n, and the scalar clock deliberately forgets ordering. This is not an identification with the ordinary unmarked metagraph.

## Exact replay of the Haar cylinder law

```js
let checks=0;
for(let t=0;t<=17;t++){
 const n=Math.floor(t/2)+1,M=3**n;
 let expected=0;
 function prefix(c,j){if(c>t){expected+=3**(n-j);return;}prefix(c+2,j+1);prefix(c+3,j+1)}
 prefix(0,0);
 let got=0;
 for(let y0=0;y0<M;y0++){
  let y=y0,c=0;
  while(c<=t&&y%3){const a=y%3===1?2:1;y=(y*2**a-1)/3;c+=a+1}
  if(c>t)got++;
 }
 if(got!==expected)throw Error("Haar cylinder mismatch "+t);
 checks+=M;
}
console.log({residueTests:checks});
```

## Native ROOT exact replay (C++17, GCC or Clang with unsigned 128-bit integers)

```cpp
#include <array>
#include <charconv>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string_view>
using U=__uint128_t;
constexpr U UMAX=~U(0);
constexpr unsigned CAP=20, HARD=560;
std::array<uint64_t,CAP+1> visits{},leaves{};
std::array<unsigned,CAP+1> maximum{};
unsigned B;
[[noreturn]] void fail(const char*s){std::cerr<<s<<'\n';std::abort();}
void note(unsigned q,unsigned t){
 if(t>HARD)fail("clock exceeded rigorous replay guard");
 if(++visits[q]==0)fail("counter overflow");
 if(t>maximum[q])maximum[q]=t;
}
void visit(U y,unsigned q,unsigned clock,bool strict=false){
 for(;;){
  note(q,clock);
  unsigned r=y%3;
  if(r==0){if(++leaves[q]==0)fail("counter overflow");return;}
  const unsigned a=strict?4:r==1?2:1;
  if(y>(UMAX>>a))fail("predecessor overflow");
  const U num=(y<<a)-1;
  if(num<=3||num%3)fail("not a strict inverse");
  const U zero=num/3;
  U child=zero;
  for(unsigned j=1;j<=B-q;j++){
   if(child>(UMAX-1)/4)fail("sibling overflow");
   child=4*child+1;
   visit(child,q+j,clock+a+2*j+1);
  }
  y=zero; clock+=a+1; strict=false;
 }
}
int main(int argc,char** argv){
 if(argc!=2)fail("provide a single budget 0..20");
 auto s=std::string_view(argv[1]);auto v=std::from_chars(s.data(),s.data()+s.size(),B);
 if(v.ec!=std::errc{}||v.ptr!=s.data()+s.size()||B>CAP)fail("bad budget");
 visit(1,0,0,true);
 const std::array<uint64_t,16> known{3,6,18,41,130,399,1186,3591,10684,32132,96907,290511,869805,2610430,7835374,23510024};
 const std::array<uint64_t,16> knownEnds{1,2,6,18,41,130,399,1186,3591,10684,32132,96907,290511,869805,2610430,7835374};
 const std::array<unsigned,16> knownMax{7,19,32,41,67,93,103,111,138,154,174,193,214,231,247,261};
 uint64_t sum=0,end=0;
 std::cout<<"spend visits leaves max_clock\n";
 for(unsigned i=0;i<=B;i++){
  if(i<known.size()&&(visits[i]!=known[i]||leaves[i]!=knownEnds[i]||maximum[i]!=knownMax[i]))fail("Hardy prefix mismatch");
  std::cout<<i<<' '<<visits[i]<<' '<<leaves[i]<<' '<<maximum[i]<<'\n';
  sum+=visits[i];end+=leaves[i];
 }
 std::cout<<"total "<<sum<<' '<<end<<'\n';
}
```
