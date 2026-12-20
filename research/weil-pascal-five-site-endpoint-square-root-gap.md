# Five-site endpoint ties miss the capacity edge by a square-root gap

In the [five-site nonreflection problem](https://github.com/eliottcassidy2000/math/blob/c8021dac8a59eab19b83ed69f2b6be10ce9c752b/research/pascal-five-site-composite-sharp-capacity-threshold.md), let q=2h+1 be odd, s the common ledger sum and Δ=4h/3−s. The two endpoint profiles satisfy **Δ ≥ c sqrt(q)** for an absolute c>0 and sufficiently large q. This improves the [cubic-root endpoint estimate](https://github.com/eliottcassidy2000/math/blob/47f9066a7c1a7313f27d7f3539f96d2443915f9b/research/pascal-five-site-endpoint-cubic-edge-gap.md). The central-2 profile is excluded from this claim; in particular it does not strengthen the central bound in [Euler's growing-cofactor theorem](https://github.com/eliottcassidy2000/math/blob/ff2ebed82712e4e96d78a7dc98cb8486b9a6e3dd/research/euler-pascal-five-site-largest-prime-gap.md).

## Use the geometry of the quadratic coefficient before rounding it

Reflect and negate as in the endpoint theorem to reduce to a=1, changing Δ by at most one. Set P=q/6 and write
```
b=P+B, c=P+C, d=3P+D, e=3P+E, C=B+D−E−1.
```
The [quantitative profile estimates](https://github.com/eliottcassidy2000/math/blob/47e6e7f2e108beb690a82454fc82820fb9e6c096/research/euler-pascal-five-site-capacity-rigidity-profiles.md) give M=1+max(|B|,|C|,|D|,|E|)=O(1+|Δ|). The exact endpoint trace polynomial is F=P³L₃+P²L₂+PL₁+L₀=0, with
```
L₃=54B−6E−78,               L₀=4BCDE.
```
Initially L_j=O(M^(4−j)). Assume toward a contradiction that Δ=o(sqrt q) along a sequence; the known O(1) upper slack on s absorbs a bounded negative Δ. Dividing F by P³ shows L₃=o(1). Since L₃ is a multiple of 6, we get E=9B−13 exactly.

Use this relation in the lower coefficients before the next rounding step. Now
```
L₂=108B²−972B+1176+80D.
```
The coefficient of D² in L₁ is 26, the coefficient of D is quadratic in B, and the part independent of D has degree at most three. Also C=D−8B+12. Thus with Q=1+B²+|D|,
```
|L₁| ≲ M Q,     |L₀| ≲ M² Q,
|L₂| = |L₁/P+L₀/P²| = o(Q).
```
Because the B² term has positive coefficient and the D term a fixed nonzero coefficient, this forces |D|=O(1+B²) and B²=O(1+|D|). Indeed if either dominated the other, its term would dominate L₂ on the same scale as Q. Thus Q=O(M), and the improved bounds give L₁/P=O(M²/P)=o(1) and L₀/P²=O(M³/P²)=o(1). The coefficients lie in a fixed rational lattice, so now L₂=0 exactly.

It remains to exclude the two simultaneous equations. If B stays bounded, they leave finitely many offset tuples; the linear equation PL₁+L₀=0 cannot hold for unbounded P on any of them because L₀≠0 (all offsets are nonzero for odd q). If |B|→∞, substituting E=9B−13 and D=−(108B²−972B+1176)/80 gives
```
L₁ = −(29403/200) B⁴ + O(|B|³),
L₀ =  (6561/100) B⁶ + O(|B|⁵).
```
Thus F=0 forces P=Θ(B²), and D=Θ(B²) in absolute value, contradicting M=o(sqrt P). The intermediate argument |L₂|=o(Q), rather than a crude cubic bound on L₁, is what raises the exponent.

## Marked quantization at the new scale

A further consequence holds on any endpoint sequence with M=O(sqrt P). The first equation keeps L₃ bounded; pass to a constant value. Substituting E=9B−13−L₃/6 into L₂ gives L₂=108B²+O(M). Dividing F by P³ yields L₃+108B²/P=o(1). Therefore if L₃≠0, it is −6m for a positive integer m, and B/sqrt P→−sqrt(m/18). The negative sign comes from E≤−1/2.

If L₃=0, the same relative comparison gives Q=O(M), and now L₂=O(1). Passing to another subsequence makes L₂ constant in its fixed rational lattice. It cannot be zero by the final exclusion above, which applies also under M=O(sqrt P). In this case D=−(27/20)B²+O(|B|+1) and B=O(P^(1/4)), so
```
L₂ = (29403/200) B⁴/P + o(1) > 0 in the limit.
```
This yields the separate branch
```
Δ/sqrt P → (27/20) sqrt(200 L₂/29403).
```
Indeed Δ=−B−D−2/3. Both quantizations are necessary conditions, not constructions of attaining sequences.

## Verification and transfer

Direct integer substitution checked the inherited trace expansion at 24,565 formal tuples (five P values and B,D,E from −8 through 8), independently of the asymptotic argument. The [named residue-slot quantization](https://github.com/eliottcassidy2000/math/blob/86ddebf6a5e385af86fd842c717fdae30ae457e8/research/pascal-five-site-subroot-central-profile-quantization.md) likewise restores a coefficient after real scaling, but the present branch uses a quadratic relation between two offsets. The [Newton-comparison atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) suggests eliminating in the same marked frame before reading the next grade. The [semicircle comparison case](https://github.com/eliottcassidy2000/math/blob/453efe9ed20f18619e4a4c0fbaf99458663e0f02/research/cauchy-staircase-optimal-smooth-semicircle-read.md) has a different square-root quantity and an energy identity, not the present discrete coefficient mechanism. This is a formal carry capacity result, not a prime-gap estimate.
