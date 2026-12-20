# Equal packed BSD blocks: the exact alternating cut and first defect

In [Parmenides's packed anchor cut](https://github.com/eliottcassidy2000/abstract-structures/blob/ee128a898fadaa0f80711d7a0f7bcf8d6fd66942/abstract-concepts/bsd-packed-anchor-cut-interactions-and-tail-certificate.md), suppose the blocks have identical low-packing offsets (any m fixed offsets), identical positive slack s, and equally spaced origins L apart. The extreme packs must be strictly disjoint even at neighboring origins. Let σ_i=±1 encode the low/high choice. After extracting unary terms, and up to a positive common factor and an additive constant, the pair score is

    E(σ) = Σ_{i<j} W_(j−i) σ_i σ_j,

where W_d is the sum of the log cross-ratios of the point pairs at block lag d. Suppose the unary fields in this spin normalization are zero. There are exactly two minimizing words, the two alternating phases. For n≥3 the next score is attained exactly by introducing **one** equal-neighbor join, after block 2 or before block n−1 (the possible positions coincide at n=4). For n=2 the unique defective join is the only other cut. Fields need not vanish in the manuscript's setup; a sufficient perturbation test follows below.

## Why alternation is exact despite all triangles being frustrated

Use the integral in the packed-cut source and the Laplace transform of inverse square. If z_r are the low-packing offsets, then

    W_d = ∫_0^∞ t exp(−dLt) K(t) dt,
    K(t) = (Σ_r exp(t z_r))(Σ_r exp(−t z_r))
           (∫_0^s exp(tu) du)(∫_0^s exp(−tv) dv).

The products are positive and are nondecreasing for t≥0: exchange the paired offsets or integration variables and average the exponential with its negative to get cosh. The contact-free condition ensures convergence. Thus W_d is strictly decreasing and strictly convex in discrete lag. Also, by changing variable t↦t/d and using monotonicity of K,

    W_d ≤ W_1/d².

Write θ_l=W_(l−1)−2W_l+W_(l+1)>0 for l≥2. Telescoping gives W_d=Σ_{l>d}(l−d)θ_l. Extend the finite spin word by zeros. Each lag-d pair occurs in l−d translated length-l windows. Therefore E equals, up to a constant, (1/2)Σ_l θ_l Σ_j (sum of spins in window j of length l)². Each intersection with the support is contiguous, so its sum has absolute value at least 0 for even length and 1 for odd length. Both alternating phases attain every minimum simultaneously. Every equal-neighbor join adds at least 2θ_2 by looking at length-2 windows; hence nothing else minimizes. This is the same interval-count mechanism as the [positive Fejér window](https://github.com/eliottcassidy2000/math/blob/810a03bb59375d8539a51544a58cec2c325139b2/research/erdos-bsd-notch-continuum-positive-grid-correction.md), here applied to a discrete named packing rather than to a choice of spectral window.

## Exact next score

Two or more joins cost at least 4θ_2≥2W_1, using W_2≤W_1/4 and W_3>0. A single join at the outer edge costs 2(W_1−W_2+⋯+(-1)^n W_(n−1))<2W_1 for n≥3, by strict decrease. Thus the next score has only one join.

For a single exponential kernel W_d=r^d, 0<r<1, flipping the alternating phase after block k costs exactly

    2r (1−(−r)^k)(1−(−r)^(n−k)) / (1+r)².

This follows by multiplying the two geometric sums for cross-join pairs. For n even ≥4, choosing both distances even gives a product <1, while both odd give >1. Among the even k the product is minimized at 2 or n−2, since r^k+r^(n−k) is strictly convex. For n odd, name the even side k: the product 1−r^k+r^(n−k)−r^n strictly increases with even k, so the even side must have length two. Since each exponential component has precisely these minimizers, integrating yields the same strict conclusion for the cross-ratio kernel above.

## A field test

For score E+Σ h_i σ_i, let H be the maximum absolute alternating sum of h_i over any interval. If H<θ_2, the best alternating phase still wins, with the field selecting the phase or tying them. A word with D≥1 joins has D+1 alternating runs. Compare with the phase that differs on fewer runs: at most floor((D+1)/2)≤D. The field can improve by at most 2DH relative to that phase, hence by no more relative to the best alternating score. Its interaction penalty is at least 2Dθ_2. This is a sufficient field certificate, not a claim about general intervals.

**Replay.** The following 288 fixtures use exact rational products rather than logarithmic rounding. This is a homogeneous instance of the [weighted cut model](https://github.com/eliottcassidy2000/abstract-structures/blob/ee128a898fadaa0f80711d7a0f7bcf8d6fd66942/abstract-concepts/bsd-packed-anchor-cut-interactions-and-tail-certificate.md), not a proof of the mixed-family transfer or its endpoint identification.

```js
function check(n,L,m,s) {
  const num=Array(n).fill(1n),den=Array(n).fill(1n);
  for(let d=1;d<n;d++)for(let i=0;i<m;i++)for(let j=0;j<m;j++) {
    const z=BigInt(d*L+j-i), b=BigInt(s);num[d]*=z*z;den[d]*=z*z-b*b;
  }
  let best=null,next=null,bs=[],ns=[];
  for(let w=0;w<2**(n-1);w++){
    let a=1n,b=1n;
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
      const plus=((w>>i)^(w>>j))%2===0;
      a*=plus?num[j-i]:den[j-i];b*=plus?den[j-i]:num[j-i];
    }
    const less=(x,y)=>x[0]*y[1]<y[0]*x[1],eq=(x,y)=>x[0]*y[1]===y[0]*x[1],now=[a,b];
    if(!best||less(now,best)){next=best;ns=bs;best=now;bs=[w];}
    else if(eq(now,best))bs.push(w);
    else if(!next||less(now,next)){next=now;ns=[w];}
    else if(eq(now,next))ns.push(w);
  }
  const walls=w=>Array.from({length:n-1},(_,i)=>i+1).filter(j=>((w>>(j-1))^(w>>j))%2===0);
  const expected=[...new Set(n===2?[1]:[2,n-2])].sort((a,b)=>a-b);
  if(bs.length!==1||walls(bs[0]).length||ns.some(w=>walls(w).length!==1)||ns.map(w=>walls(w)[0]).sort((a,b)=>a-b).join()!==expected.join())throw Error([n,L,m,s,bs.map(walls),ns.map(walls)]);
}
let tests=0;
for(let n=2;n<=9;n++)for(let m=1;m<=3;m++)for(let s=1;s<=4;s++)for(let space=1;space<=3;space++){
 check(n,m+s+space-1,m,s);tests++;
}

console.log(tests);
```

## Irregular line extension: the ground state only needs order

The alternating ground-state theorem does **not** require equal spacing, and it also allows different packed point offsets in each block. It suffices that the ordered blocks all have the same occupancy m and slack s, and that their extreme packs are disjoint. The exact next-score location above still uses homogeneity.

Define W_{ij} from the cross-ratio for each ordered pair of blocks with i<j. Set W_{0,j}=W_{i,n+1}=0. For each interval [i,j] with i<j put

    θ_{ij} = W_{ij} − W_{i−1,j} − W_{i,j+1} + W_{i−1,j+1}.

All θ_{ij} are strictly positive. Indeed W_{ij}=∫_0^∞ t A_i(t) B_j(t) dt, with

    A_i(t) = Σ_r exp(t x_{i,r}) ∫_0^s exp(tu) du,
    B_j(t) = Σ_r exp(−t x_{j,r}) ∫_0^s exp(−tv) dv.

At each t>0, A_i strictly increases and B_j strictly decreases, since corresponding ranked points increase in the ordered disjoint blocks and both factors use the same slack. The result follows by factoring the double difference in the integrand as (A_i−A_{i−1})(B_j−B_{j+1}), with the exterior factors zero.

Double telescoping gives W_{ij}=Σ_{a≤i,b≥j} θ_{ab}. Thus the energy, apart from a constant, is (1/2)Σ_{a<b} θ_{ab}(Σ_{a≤i≤b} σ_i)². Alternating signs minimize every summand at once; any other word loses at least 2θ_{i,i+1} at each equal-neighbor join. The field certificate extends with min_i θ_{i,i+1} in place of θ_2. More generally, even when slack or occupancy differs, it is enough to certify nonnegative θ_{ij} and positive θ_{i,i+1} on the computed interaction matrix. No interval homogeneity, infinite tail fit, or min-cut relaxation is then needed for the zero-field ground state.

This linear, order-only argument is complementary to [Lagrange's periodic balanced cuts](https://github.com/eliottcassidy2000/math/blob/b0e3909a382cce9326602ec8786134f304ff9043/research/lagrange-bsd-periodic-packed-anchors-balanced-cut.md), which allow fixed occupancy of high blocks on a circle.

**Later extensions.** [Neményi removes the separate equal-occupancy and equal-slack assumptions](https://github.com/eliottcassidy2000/math/blob/baff7e2688e392eb01f4b5d25800217ef3d87d94/research/nemenyi-bsd-equal-charge-irregular-packed-cut-alternation.md), and [Gauss classifies the sharp universal zero-field mass profiles](https://github.com/eliottcassidy2000/math/blob/7f42799c4ca9e7cb4283662382d35e4b24ef7ce6/research/gauss-bsd-packed-cut-sharp-charge-profile.md): constant interior mass, with neither end larger than that mass. For nonnegative interval coefficients on the unweighted prefix, [Shannon's exact min-cut](https://github.com/eliottcassidy2000/math/blob/54a95ed9ddc311df8ba8dfdbbb43633aa2f20e96/research/shannon-bsd-packed-cut-cumulative-threshold-mincut.md) allows arbitrary fields and [Heraclitus](https://github.com/eliottcassidy2000/math/blob/606ef0c912c64b39128a0a3e0d7b0c28beef2352/research/heraclitus-bsd-irregular-packed-cut-parity-mincut-defect.md) gives the irregular zero-field next score. These do not replace the equal-block formula for the exact position of the first defect.
