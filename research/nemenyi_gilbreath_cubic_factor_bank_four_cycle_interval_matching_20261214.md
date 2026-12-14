# Four-cycle interval matching improves the universal offline factor bank

This improves [the small-center three-quarters construction](https://github.com/eliottcassidy2000/math/blob/26cc10faa9627b7c43eb9b92ad57c9c4b3d824c4/research/gilbreath_offline_anchor_bank_small_centers_three_quarters_cubic_saving_20261214.md). Write m for the number of eligible primes below or equal to √X and h for the number below or equal to X^(1/3), with a fixed lower wheel cutoff. For every fixed α<(10/23)^(1/3), a bank with at most ceil(2(m−s)/3) rows exists for all sufficiently large X, with s=200 floor(αh/200). Thus the certified liminf of the savings, divided by h, is at least

    (2/3)(10/23)^(1/3) > 0.505,

up from 1/2. This is an upper construction for the universal offline proper-GCD certificate, not an optimality claim or an inference that a live fold chooses a composite. The stated α is about 0.75757.

## The four-row template does not prescribe centers

Use the first 4s eligible primes. Split their first 2s into 200 contiguous blocks of length L=s/100, numbered 0..199. Split their last 2s into 100 leaf blocks of length 2L. The certificate below pairs each of the 200 repeated-prime blocks with exactly one other block. The j-th matched pair (a,b) uses the j-th leaf block.

Take consecutive pairs in block a, and consecutive pairs read in reverse in block b. For each pair of pairs, take all four products between its two a-primes and two b-primes, attaching a different leaf to each; take the leaves in reverse rank order in their block, four at a time. The four rows are the edges of K_(2,2). Each repeated prime has a distinct two-row incidence word, since the four vertices of a simple four-cycle have distinct incident-edge pairs. Each leaf has its own one-row word. The same is true across gadgets since their row sets are disjoint. There are 2s rows for the first 4s primes. For the rest, use ordinary three-prime two-row blocks {uv,vw}, with lonely primes in singleton rows. This costs 2s+ceil(2(m−4s)/3)=ceil(2(m−s)/3). Squarefree rows with nonzero distinct incidence signatures give a proper gcd for every wheel-surviving composite ≤X: a repeated prime power is separated by squarefreeness, and distinct prime factors ≤√X can be separated by their distinct signatures (if there is a factor above √X, no row contains it).

## Exact cap by interval lift

Put T=X^(1/3). Uniformly for eligible ranks i≤C h for fixed C, p_i/T=i/h+o(1) by the prime number theorem and a finite mesh plus monotonicity. So in the j-th gadget the normalized product is α³ times the following profile up to o(1), uniformly over all rows and all blocks:

    (a+t)(b+1−t)(202+2j−2t)/100³ ,   0≤t≤1.

The two-prime/two-prime cross and consumption of four leaves change rank by O(1) only, and thus do not affect the uniform limit. On each of 256 equal closed subintervals of t, bound the first factor at the right endpoint and the other two at the left endpoint. The embedded 25,600 integer inequalities show that every product profile is bounded above by 38543606677504/16777216000000 < 23/10. This is a certified interval bound, not a sample of gridpoint values or an assumption that rank interpolation preserves a midpoint optimum. The strict inequality leaves room for the prime-rank error. Untouched rows use only products of two primes ≤√X or a single prime.

```js
const pairs=[
  [123,91],[97,114],[136,81],[115,94],[106,101],[100,107],[82,129],[90,116],[74,140],[98,105],
  [85,120],[92,110],[143,70],[83,119],[87,112],[77,126],[95,102],[109,88],[72,132],[118,80],
  [75,124],[93,99],[78,117],[84,108],[66,137],[86,104],[121,73],[60,147],[67,130],[135,64],
  [76,113],[96,89],[125,68],[69,122],[63,133],[65,127],[141,58],[79,103],[131,62],[56,142],
  [59,134],[71,111],[57,138],[61,128],[54,144],[53,146],[55,139],[51,149],[52,145],[50,148],
  [49,150],[48,152],[47,151],[46,153],[45,155],[44,156],[42,162],[41,164],[43,154],[39,165],
  [40,160],[34,184],[35,178],[37,168],[167,36],[38,158],[30,190],[28,192],[33,161],[29,182],
  [31,163],[32,157],[27,185],[25,199],[26,186],[23,195],[191,22],[24,175],[20,180],[171,21],
  [18,197],[19,170],[17,187],[16,174],[14,196],[15,179],[13,177],[11,189],[12,172],[9,194],
  [166,10],[198,8],[7,193],[6,173],[5,183],[4,169],[3,159],[2,188],[1,176],[0,181]
];
const n=100,D=256,Z=(n*D)**3;
if(pairs.length!==n ||
   pairs.flat().slice().sort((a,b)=>a-b).some((v,i)=>v!==i)) throw Error('not a matching');
let M=0;
pairs.forEach(([a,b],j)=>{
  for(let k=0;k<D;k++){
    const x=(a*D+k+1)*((b+1)*D-k)*((2*n+2*j+2)*D-2*k);
    M=Math.max(M,x);
  }
});
if(M!==38543606677504 || 10*M>=23*Z) throw Error('product cap');
```

## Why change the block order?

The earlier scheme gives its two repeated roles separate contiguous rank ranges and aligns their products monotonically with leaf rank. The four-cycle keeps the incidence code but allows the repeated ranks to be matched arbitrarily before assigning the leaves. The matching tends to equalize the heaviest products rather than merely moving one repeated role lower. In the archive this is the [marked matrix half-twist distinction](https://github.com/eliottcassidy2000/math/blob/db7e20ee143ad97e27af8d4a44af014957e62800/01-canon/theorems/THM-3421-prime-half-twist-rank-seven-classification.md) in a different carrier: twisting the two rank lists changes cost even while the incidence type is preserved. The reusable step is separating a combinatorial code certificate from a uniform interval certificate. It prices an offline verification method; it does not make the Rule 90 report encode factor tags or decide Gilbreath, Chan–Pak, or global descent.
