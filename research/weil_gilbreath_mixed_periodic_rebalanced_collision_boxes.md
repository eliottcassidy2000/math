# Rebalanced determinant boxes for the mixed-periodic bound

In the **strict mixed q-periodic sign, flat nonzero residue** model of [the seam bound](https://github.com/eliottcassidy2000/math/blob/135c47ca48c64dd85b3656011bb11f706ab5c615/research/gilbreath-zero-drift-seam-periodic-sign-bound.md), the [seam plus finite-field collision proof](https://github.com/eliottcassidy2000/math/blob/5a0d861e43caf8652a313998ac03cbe3076798d4/research/ramanujan_gilbreath_seam_and_finite_field_ray_collisions.md) can use a larger common debit:
```
q ≤ (393/(8π²) − 5/2 − 0.020 + o(1)) n².
```
This gives a leading input-length saving of 0.63791350… q^(3/2). No unrestricted prime-packet conclusion follows.

Use W=n+1, d=D/W, Q=q/W² and the same seam cap d≤1.5. As in the cited argument, Q≤2.41 is already better and Q≥2.49 is eventually excluded; very small D≤sqrt(W) is also already better. Thus the new calculation only needs Q∈[2.41,2.49].

### Boxes for d at least 1.42

Choose normalized intervals
```
x/W ∈ [0.95,1.42],  X/W ∈ [1.545,1.80],  y/W ∈ [2.08,2.41].
```
Impose Xy≡q mod x and set Y=(Xy−q)/x. The interval bounds give 0.50957<Y/W<2.02948. Both vector coordinates now lie in [0.5,2.42], and both sums lie in [2,3.84]: the first maximum is 3.83 and the second is less than 3.82948. These intervals fit the translated turn hexagon for every d∈[1.42,1.5]: it requires coordinates between d−1 and d+1 and sums between 2d−1 and 2d+1. The determinant is −q. Both vectors are primitive since a common divisor would divide q but each first coordinate is strictly between 0 and q at large W.

The collisions are disjoint as pairs of integer primitive rays. Fixing the first vector determines X in a single residue class modulo x, and the X interval is shorter than x. Fixing the second similarly determines x in one residue class modulo X, and the x interval is shorter than X. The x and X intervals are disjoint, so no vector can be used on both sides. Each chosen pair merges two distinct primitive representatives at one finite-field projective point.

By [Shparlinski's modular-hyperbola box estimate, Theorem 13](https://arxiv.org/pdf/1103.2879), the summed main term over x is
```
 (0.255)(0.33) W² Σ_(0.95W≤x≤1.42W) φ(x)/x².
```
All moduli x are coprime to q. The individual box errors O(x^(1/2+o(1))) sum to o(W²). The exact limiting weighted totient sum is (6/π²) log(1.42/0.95), by partial summation of Σ_(x≤z)φ(x)=3z²/π²+O(z log z). Thus the collision saving is 0.02056259… W², without replacing 1/x² by its minimum.

### Smaller translates

The monotone section argument of the cited collision proof applies on the wider interval 1.42≤d≤1.5: for |u|≤1/3 the first three shell intervals of half widths 1,1/2,1/3 and centers 2d,d,2d/3 still overlap (or touch). The joined component grows with derivative at least 4/3; the Jacobian and width give area growth at least (4/9)·0.08. Primitivity converts this to an integer-ray debit at least (8/(3π²))·0.08 = 0.02161518… at d=1.42, hence at every smaller d by monotonicity. Truncating the shells and bounding their union tail proceeds as in the cited proof. For D>sqrt(W), residual straight stretches only contribute o(W²) there.

Both cases pay the smaller safe debit 0.020. The result uses two independent ingredients: the seam determines the translate range, while the determinant count identifies distinct integer rays inside a single translate. It does not require arranging the turns in their forced temporal order.
