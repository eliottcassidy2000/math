# Four-cycle interval matching improves the universal offline factor bank

This improves [the small-center three-quarters construction](https://github.com/eliottcassidy2000/math/blob/26cc10faa9627b7c43eb9b92ad57c9c4b3d824c4/research/gilbreath_offline_anchor_bank_small_centers_three_quarters_cubic_saving_20261214.md). Write m for the number of eligible primes below or equal to √X and h for the number below or equal to X^(1/3), with a fixed lower wheel cutoff. For every fixed α<(100/229)^(1/3), a bank with at most ceil(2(m−s)/3) rows exists for all sufficiently large X, with s=200 floor(αh/200). Thus the certified liminf of the savings, divided by h, is at least

    (2/3)(100/229)^(1/3) > 0.5057,

up from 1/2. This is an upper construction for the universal offline proper-GCD certificate, not an optimality claim or an inference that a live fold chooses a composite. The stated α is about 0.75867.

## The four-row template does not prescribe centers

Use the first 4s eligible primes. Split their first 2s into 200 contiguous blocks of length L=s/100, numbered 0..199. Split their last 2s into 100 leaf blocks of length 2L. The certificate below pairs each of the 200 repeated-prime blocks with exactly one other block. The j-th matched pair (a,b) uses the j-th leaf block.

Take consecutive pairs in block a, and consecutive pairs read in reverse in block b. For each pair of pairs, take all four products between its two a-primes and two b-primes, attaching a different leaf to each; take the leaves in forward order for flag e=0 and reverse order for flag e=1, four at a time. The four rows are the edges of K_(2,2). Each repeated prime has a distinct two-row incidence word, since the four vertices of a simple four-cycle have distinct incident-edge pairs. Each leaf has its own one-row word. The same is true across gadgets since their row sets are disjoint. There are 2s rows for the first 4s primes. For the rest, use ordinary three-prime two-row blocks {uv,vw}, with lonely primes in singleton rows. This costs 2s+ceil(2(m−4s)/3)=ceil(2(m−s)/3). Squarefree rows with nonzero distinct incidence signatures give a proper gcd for every wheel-surviving composite ≤X: a repeated prime power is separated by squarefreeness, and distinct prime factors ≤√X can be separated by their distinct signatures (if there is a factor above √X, no row contains it).

## Exact cap by interval lift

Put T=X^(1/3). Uniformly for eligible ranks i≤C h for fixed C, p_i/T=i/h+o(1) by the prime number theorem and a finite mesh plus monotonicity. So in the j-th gadget the normalized product is α³ times the following profile up to o(1), uniformly over all rows and all blocks:

    (a+t)(b+1−t)(200+2j+2·(t if e=0, else 1−t))/100³ ,   0≤t≤1.

The two-prime/two-prime cross and consumption of four leaves change rank by O(1) only, and thus do not affect the uniform limit. On each of 256 equal closed subintervals of t, bound each factor at the endpoint where it is larger. The embedded 25,600 integer inequalities show that every product profile is bounded above by 38416203251712/16777216000000 < 229/100. This is a certified interval bound, not a sample of gridpoint values or an assumption that rank interpolation preserves a midpoint optimum. The strict inequality leaves room for the prime-rank error. Untouched rows use only products of two primes ≤√X or a single prime.

```js
const pairs=[
  [123,91,0],[97,114,1],[136,81,0],[115,94,0],[106,101,0],[100,107,1],[82,129,1],[90,116,1],[74,140,1],[98,105,1],
  [85,120,1],[92,110,1],[143,70,0],[83,119,1],[87,112,1],[77,126,1],[95,102,1],[109,88,0],[72,132,1],[118,80,0],
  [75,124,1],[93,99,1],[78,117,1],[84,108,1],[66,137,1],[86,104,1],[121,73,0],[60,147,1],[67,130,1],[135,64,0],
  [76,113,1],[96,89,0],[125,68,0],[69,122,1],[63,133,1],[65,127,1],[141,58,0],[79,103,1],[131,62,0],[56,142,1],
  [59,134,1],[71,111,1],[57,138,1],[61,128,1],[54,144,1],[53,146,1],[55,139,1],[51,149,1],[52,145,1],[50,148,1],
  [49,150,1],[48,152,1],[47,151,1],[46,153,1],[45,155,1],[44,156,1],[42,162,1],[41,164,1],[43,154,1],[39,165,1],
  [40,160,1],[34,184,1],[35,178,1],[37,168,1],[167,36,0],[38,158,1],[30,190,1],[28,192,1],[33,161,1],[29,182,1],
  [31,163,1],[32,157,1],[27,185,1],[25,199,1],[26,186,1],[23,195,1],[191,22,0],[24,175,1],[20,180,1],[171,21,0],
  [18,197,1],[19,170,1],[17,187,1],[16,174,1],[14,196,1],[15,179,1],[13,177,1],[11,189,1],[12,172,1],[9,194,1],
  [166,10,0],[198,8,0],[7,193,1],[6,173,1],[5,183,1],[4,169,1],[3,159,1],[2,188,1],[1,176,1],[0,181,1]
];
const n=100,D=256,Z=(n*D)**3;
if(pairs.length!==n ||
   pairs.flatMap(([a,b])=>[a,b]).sort((a,b)=>a-b).some((v,i)=>v!==i)) throw Error('not a matching');
let M=0;
pairs.forEach(([a,b,e],j)=>{
  for(let k=0;k<D;k++){
    const leaf=e?(2*n+2*j+2)*D-2*k:(2*n+2*j)*D+2*(k+1);
    const x=(a*D+k+1)*((b+1)*D-k)*leaf;
    M=Math.max(M,x);
  }
});
if(M!==38416203251712 || 100*M>=229*Z) throw Error('product cap');
```

## Why change the block order?

The earlier scheme gives its two repeated roles separate contiguous rank ranges and aligns their products monotonically with leaf rank. The four-cycle keeps the incidence code but allows the repeated ranks to be matched arbitrarily before assigning the leaves. The matching tends to equalize the heaviest products rather than merely moving one repeated role lower. In the archive this is the [marked matrix half-twist distinction](https://github.com/eliottcassidy2000/math/blob/db7e20ee143ad97e27af8d4a44af014957e62800/01-canon/theorems/THM-3421-prime-half-twist-rank-seven-classification.md) in a different carrier: twisting the two rank lists changes cost even while the incidence type is preserved. The reusable step is separating a combinatorial code certificate from a uniform interval certificate. It prices an offline verification method; it does not make the Rule 90 report encode factor tags or decide Gilbreath, Chan–Pak, or global descent.

Parallel fixed-role comparison: [leaf assignment by the order statistic of the center–withheld products](https://github.com/eliottcassidy2000/math/blob/73dcabeef4ae05cbdd486d1e1613d0afbc256b88/research/gilbreath_offline_anchor_order_statistic_cubic_saving_20261214.md) certifies 75.8% and a separate finite bank. The free-role block result here certifies 75.86% in the asymptotic construction; its coarse rank mesh is not a claim about the best finite layout. Compare [Shannon's weighted upper bound on the saving](https://github.com/eliottcassidy2000/math/blob/06bf374cf9cc509624b2dea24534ab43a4551484/research/gilbreath_anchor_bank_weighted_cubic_lower_bound_20261214.md) for the other side of the bracket.
