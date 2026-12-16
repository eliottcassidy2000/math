# Shared-conic rigidity on the original two Collatz rails

The [synchronized fourteen-owner construction](https://github.com/eliottcassidy2000/math/blob/67261cf11037f9fd20da767ceb590b399cbd948f/research/collatz-quarter-phase-synchronized-fourteen-original-rails-shared-conic.md) avoids fixing the square classes of the two wrapped products. It fixes one auxiliary conic and writes each normalized product as an affine square minus that conic. This makes infinitely many common parameters possible. There is a sharp local restriction: **this conic supports exactly one normalized positive-seed product shape per rail**, regardless of how large an offset is allowed. Changing only the seed divisor does not change this restriction.

## General positive-ray lemma

Fix a rail with N(v)=ℓv²+kv and a common seed v₀ with U=2ℓv₀+k>0. All rows have P(v)=(yN(v)+δ)/4 with phase y>0. Require P(v₀)>0. Writing x=v−v₀,
`P(v)/P(v₀)=1+u x+w x²`, where u=U/(N(v₀)+δ/y)>0 and w=(ℓ/U)u.
Hence the point (u,u²−4w) lies on the positive-parameter half of a fixed parabola for that rail. Two rows with the same u are proportional and have the same δ/y.

For a common conic z²=αx²+βx, the affine square representing a normalized product must have intercept ±1. Negate the affine square root if needed to use +1. Its slope c=(u+β)/2 is forced. The coefficient identity is
```
u² + (2β−4ℓ/U)u + β²−4α = 0 .
```
Therefore if β²<4α there is exactly one positive root for **every** rail with U>0. Even if the inequality fails, there are at most two positive shapes on a rail, so three genuinely different normalized shapes on one rail cannot use a common conic of this form. In the β²<4α case this also proves that no third independent shape from either of two already represented rails can be added; adding a rail or proportional rows is not excluded.

## Strict sign for the synchronized witness

Keep ℓ=2124, v₀=6145, y=5546, with (k,δ)=(2791,−222) and (−895,−650). Define u,w by the previous formulas, A=(u₊−u₋)/2, B=(w₊−w₋)/A and c₊=(A+B)/2. Then β=2c₊−u₊ and α=c₊²−w₊. Exact rational arithmetic gives 11/10⁹<β<13/10⁹ and α>1/(800000²). Consequently β²−4α<0. The two admitted shapes have δ/y=−111/2773 and −325/2773, respectively. Their other roots have negative u (about −2.36·10⁻⁸ on both rails), meaning negative seed value, not an unsearched positive wrap.

Verification from the linked witness's rational primitives: replace the first positivity test with
```js
if(!gt(beta,F(11n,10n**9n)) || !gt(F(13n,10n**9n),beta)
   || !gt(alpha,F(1n,800000n**2n))
   || !gt(mul(F(4n),alpha),mul(beta,beta))) throw Error("sign");
```

For a stronger synchronized bank needing a genuinely different positive normalized wrap on the same rail, either choose a different auxiliary conic admitting two positive roots for that rail, make the extra row a proportional copy with separately checked divisibility and quotient word, or change the norm construction. None of these routes is ruled out, and the theorem does not concern global Collatz or all parametrizations of balanced factors.

## Stronger obstruction: changing the conic cannot help for nearby wraps

Put κ=ℓ/U. If a common normalized affine-square conic represents **two distinct** shapes on the same rail, their positive coordinates u₁,u₂ are the roots of the displayed equation, so Vieta forces
```
β = 2κ − (u₁+u₂)/2,
α = κ² − κ(u₁+u₂)/2 + (u₁−u₂)²/16.
```
In particular if both coordinates belong to [3κ,5κ], the last formula gives α≤−7κ²/4<0. The conic has no real points for arbitrarily large positive x, let alone a Pell lift. This bound uses **no** special slope or conic from the published synchronized witness.

On either original rail, even the generous rational range |δ/y|≤1000 lies inside the stated coordinate interval. The exact two endpoint checks are
`3ℓ(N(v₀)+1000) < U² < 5ℓ(N(v₀)−1000)`
with the parameters above. Thus within that range, any additional nonproportional same-rail wrap requires a method beyond a single shared conic with normalized affine-square factors. The obstruction is not about proportional rows, separate conics, a non-affine square term, or other norm models.
