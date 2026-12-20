# Exact Perron constant and limiting address for the least raw seam defect

[Heraclitus](https://github.com/eliottcassidy2000/math/blob/35cdaf172e4beaf375d71b848b1a1fb0df8ae308/research/heraclitus-erdos-omission-sharp-nonzero-dyadic-seam-gap.md) proved that the smallest positive *unnormalized* signed numerator R_L satisfies R_L=C λ^L+O((16/λ)^(L/2)), with λ the positive root of λ³−4λ−16 and L=m−2. That proof localizes every minimizing repeat to bounded distance from one of the ends. The constant and the spatial limit are

```
C = 64/(2λ³+16) = 0.8846857064…,
every minimizing seam tends to 4/3.
```

In particular the limit is at distance exactly 7/192 from the closure of the balanced seams. This differs from the [minimum of the relative left–right mass bias](https://github.com/eliottcassidy2000/math/blob/0cc1e8b42e33dfdb7847605e44c6f56e3f44c453/research/cauchy-erdos-dyadic-seam-sharp-nonzero-defect.md), which occurs near 1/2. We use the original starting rows, with factor four included, and the compressed signed read g=(2,−3,2).

## Bound the two ends separately

Let q=(λ,1,4/λ) transpose, ℓ=(1/λ,1,4/λ²). For B:(u,v,w)→(v,4(u+w),4u), these are right and left Perron vectors. The limiting projection of (B/λ)^n is qℓ/(ℓq). For localized templates P B^n W, absorb the lengths of the bounded prefix P and suffix W by replacing their letter matrices by A/λ, B/λ throughout. The limiting |row·g|/λ^L is then (start·Pq)|ℓWg|/(ℓq), where P,W now denote these normalized products.

**Prefix.** The q-read is preserved by B/λ and strictly increased by A/λ on the reachable nonzero states, by the inequality in Heraclitus's proof (and directly on the pure-u and pure-v rays). Among the three starts its unique minimum 4 is on the pure-v row (0,4,0), which marks integer part 1 and first bit 0. A normalized prefix attains 4 exactly when it has that start and has no A.

**Suffix.** Starting at ℓ, the normalized maps preserve the following three simultaneous inequalities:
```
u ≥ 1/λ,   v ≥ 1,   u+w ≥ λ/4.
```
The first two are immediate for each map from the indicated lower bounds. For the third, both maps give (4u+v)/λ in the u+w read, at least 4/λ²+1/λ=λ/4. This lower bound is separate from the old upper region t=u/v≤3/2, 0≤s=w/v≤1, t+s≥1/6, also invariant and containing ℓ.

A suffix ending in AB has magnitude 16u/λ² measured from the normalized row before those two letters. It is at least 16/λ³ and the word AB from ℓ attains it. All other terminal types have magnitude greater than 1:
- A alone at the end: |8u−16v|/λ≥4/λ.
- AB^j for j=2,3,4,5: by the exact signed rows of the raw-gap proof lower bounds are (160/λ+16)/λ³, 160/λ⁴, (896/λ+64)/λ⁵ and (2304/λ+1280)/λ⁶.
- At least six terminal B's: the coefficients on the preceding row are −(640,576,896)/λ⁶, giving a lower bound (160λ+576)/λ⁶.
- An all-B suffix, including empty: its normalized row is ℓ and the magnitude is 3−2/λ−8/λ².

All those bounds exceed 1 by 3<λ<31/10, whereas 16/λ³<1. Thus 16/λ³ is the exact global suffix minimum for every length allowed to vary.

Taking the product gives C=(4·16/λ³)/(ℓq)=64/(2λ³+16). The upper bound is witnessed by the pure-v start and B^(L−2)AB, irrespective of whether that particular template wins all finite-depth ties. For the lower bound use the finite template set from the localization theorem. Asymptotic minimizers must use the uniquely cheapest marked start and cannot have an A in the fixed initial prefix. Any bounded prefix that failed this condition would have a strictly larger limiting constant. Thus actual minimizers start with 1|010101… through L−O(1) letters and tend to 1+0.010101… in base two, namely 4/3.

[Euler's exact seam locations](https://github.com/eliottcassidy2000/math/blob/ee21199e8621f6363234d42542f142fc53e5c50c/research/euler-omission-balanced-seam-accumulation.md) put the closest closure point below 4/3 at 5/4+3·2^(−6)=83/64: it is the top rung of the upper family with i=0. The closure points above 4/3 start at 11/8, the first limit of i=1. Their distances are respectively 7/192 and 1/24. In contrast with the best relative near-miss, a raw minimizer therefore does not approach the exact-balance closure.

## Historical lenses and scope

- [March simplicial Rédei and tribonacci modes](https://github.com/eliottcassidy2000/math/commit/4f7305781218386182a680f7e11c0bd2b45408a9): the dominant mode gives a scalar envelope while complex modes encode residual oscillation. Here the Perron projection factors the two ends, but the complex correction can still choose among equal-leading finite templates.
- [July eroded-diamond Perron coordinate](https://github.com/eliottcassidy2000/math/commit/8f194272d1ed433b9a85d2e7d6ef80fd6807eb06): keeping a marked coordinate makes the leading test computable. Here one q-read prices the prefix, and the three simultaneous lower constraints price the suffix.
- [Autumn norm-seven sharp continuation depths](https://github.com/eliottcassidy2000/math/commit/59723ca6e50a791efc16256d55c49cd82c1f7e00): a rational gate can separate addresses that look close under the other observable. Here a positive raw gap and positive relative gap have different spatial limits.
- [Atlas: exact versus noisy trace](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md): the minimum is the sharp absolute detection scale. Using it for Gilbreath would still require identifying a corresponding signed read of actual integer prime-gap differences; this does not do that.

Checked against the published L=19 exact census: R_19/λ^19≈0.89631, consistent with the stated Perron asymptotic, not asserted equal at finite depth. This closes the constant in the reference digit model only.
