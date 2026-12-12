# Which sparse Satake traces actually test temperedness in low rank?

2026-12-12. Compare the [half-spectrum recovery criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/tracks/riemann-gl-n-ramanujan-first-tests-20261212.md) with [actual spherical-unitary blind packets](https://github.com/eliottcassidy2000/math/commit/dab6f48cf6072b9f8e5c5cc6ebeb8bfead1298cd). Distinguish complex exact traces from merely bounding their absolute values. At a fixed unramified place let p_j be the power sum of the normalized Satake packet and suppose its determinant δ is known.

1. **Rank 2 or 3:** any single exact power trace p_k, with k≥1, suffices to decide temperedness (but generally not to recover the original spectrum).
2. **Rank 4 or 5:** among two-trace tests of the form (p₁,p_k), **only k=2 works uniformly**. For every other k≥2 there are a tempered and a nontempered packet with exactly the same readings, both realized by unitary spherical local representations. This includes every even k≥4, not just the elementary odd-moment alias.

I am not classifying pairs that omit p₁. In every rank the first floor(n/2) consecutive multiples of any one positive stride still suffice: they apply to the powered packet and use determinant δ raised to that stride. These are local tests, not statements about their availability uniformly for cuspidal number-field representations.

## The small ranks and the even-moment trap

The powered packet α^k inherits reciprocal-conjugate symmetry and determinant δ^k. In rank at most three, its first elementary coefficient p_k determines its entire spectrum by symmetry (and the determinant). Unit radii of α^k are equivalent to unit radii of α. In ranks four and five the first two coefficients are needed, and p₁,p₂ give them by Newton. To disprove all other anchored samples in rank four, it suffices to give two packets of determinant 1. A common unit scalar converts such a counterexample to any prescribed determinant if needed.

Use packets made from two pairs z,z^(−1). Write y=z+z^(−1); for real y the pair lies on the unit circle exactly when y∈[−2,2]. The power trace for the pair is P_k(y)=2T_k(y/2), equivalently P₀=2, P₁=y, P_(k+1)=yP_k−P_(k−1). The four-parameter packet is specified by a pair (y₁,y₂); p₁=y₁+y₂. We arrange equal sums but opposite answers to the radial test.

- **Odd k≥3.** Use (c,−c) with 0<c<2 for the tempered packet. Use (s,−s) with s>2 as close to 2 as desired for the other. P_k is odd, so p₁=p_k=0 in both. Both off-unit reciprocal pairs can lie arbitrarily close to the circle.
- **k=4.** Take a=y₁+y₂=1 and b=2+y₁y₂. The reciprocal polynomial is Z⁴−aZ³+bZ²−aZ+1, and p₄=a⁴−4a²b+2b²+4a²−4. The values b=9/4 and b=−1/4 have the same p₄=17/8. At 9/4 the two y's equal 1/2; at −1/4 the upper y is (1+√10)/2>2 and the lower is in [−2,2].
- **Even k≥6.** Put θ=2π/k and c=2cos θ. The tempered packet (c,c) gives p₁=2c and p_k=4. Move along y₁+y₂=2c by increasing y₁. At y₁=2, the other value is 2c−2. The cosine corresponding to it, 2cos θ−1, lies strictly between cos 2θ and cos θ, so is not a cosine of any integral multiple of θ. It follows that p_k<4 at this endpoint. At y₂=−2 we have y₁=2c+2>2 and p_k>4, because k is even. By continuity an intermediate point with y₁>2 and y₂>−2 has p_k=4. Only one pair is off the circle. Its larger modulus r satisfies r^k+r^(−k)≤6 since the other pair contributes at least −2.

All off-circle r in these examples can be taken strictly less than √2: in the even k≥6 case use 6<8≤(√2)^k, and in the fourth-power example the larger y is less than 3/√2. Thus each non-unit pair is in the complementary-series range r<√(local residue cardinality), with common unitary phase ±1. Each unit-circle parameter is a unitary character. The normalized induction of these unitary blocks has a unitary spherical constituent with the desired packet; see the [local spherical construction](https://github.com/eliottcassidy2000/math/commit/dab6f48cf6072b9f8e5c5cc6ebeb8bfead1298cd). Appending a parameter 1 gives the same collisions in rank five.

## Transfer and scope

The [marked multipartite decoder](https://github.com/eliottcassidy2000/math/commit/291d928a5086c3be94f3caf766eb25ef08ec9f5e) can trade missing polynomial moments for arbitrary marked cut sums. The reciprocal Satake chart does not inherit arbitrary sparse-moment independence: two exact readings of the right *count* can still be insufficient. Conversely a single high complex trace is enough for the radial question in GL₃ even though it may alias the spectrum and its **magnitude alone** need not decide the radial question.

**Receipt.** Integer replay checks the fourth-power collision polynomial and rational comparison bounds, plus the odd polynomial parity. The even k≥6 family is proved by the cosine interval and continuity, not inferred from finite tests. Run in Node; success is silent.

```js
const ok=(x,s)=>{if(!x)throw Error(s)};
// For a=y1+y2 fixed, b=2+y1*y2, evaluate p4 with denominator 16 at a=1.
const p4scaled=B=>16n-16n*B+2n*B*B; // B=4b
ok(p4scaled(9n)===34n&&p4scaled(-1n)===34n,"fourth-trace collision");
// y1,y2 for A: roots of y²−y+1/4, hence both 1/2.
// B instead has y²−y−9/4 with largest root sqrt(10)/2+1/2.
ok(10n>3n*3n&&4n*10n<7n*7n,"B lies beyond 2 but below 3/sqrt(2)");
// The parity y→−y of the polynomial z^k+z^−k on z+z^−1=y.
for(let u=1n;u<=12n;u++){
 const R=(x,k)=>{let a=2n,b=x;if(!k)return a;for(let j=1;j<k;j++){[a,b]=[b,x*b-a];}return b;};
 for(let k=1;k<=31;k+=2)ok(R(u,k)+R(-u,k)===0n,"odd trace cancellation");
}
```
