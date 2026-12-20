# A weighted Frobenius staircase for the BSD auxiliary-form step

[Shannon's simplex cut](https://github.com/eliottcassidy2000/math/blob/bb02162352b758675b06f3401c620f87f5ca02d9/research/shannon-bsd-prime-field-simplex-jet-index-and-auxiliary-height.md) replaces a rectangular coefficient condition with a total-degree ideal. The [actual block argument in Chapter 15, Lemmas 15.7–15.9 and (15.12)](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L61300-L61500) imposes very unequal thresholds in the two coordinates. One can use a *weighted* staircase and price those thresholds directly.

## Exact lattice and the optimal linear cut

Write D=q+1, Φ=Φ_q. In degree h use the integral basis by Φ-pages (Shannon's monic division). Give q weight 1 and Φ weight λ>0. The congruence asks each term q^a Φ^j to have a+λj≥t. On page j the coefficient modulus is q^{max(0,ceil(t−λj))}. As long as h≥D ceil(t/λ), each active page has D coefficients. Therefore the exact base-q log index is
```
        D Σ_{j≥0} max(0,ceil(t−λj))
        = D[t²/(2λ)+O_λ(t+1)].
```
This is still an integral Ferrers staircase, now with the economically relevant slope. These ideals multiply additively in the threshold: the monomial generators satisfy the weight inequality under products.

The block power in (15.12) needs only that terms with q-exponent a<B=ceil(ρK) have Φ-exponent at least C=0.05 nK (rounding C by a bounded amount is immaterial). For an asymptotically tight linear cut, the required threshold on a+λj is B+λC. The resulting normalized area (B+λC)²/(2λ) is minimized **uniquely at λ=B/C**, with value 2BC. This is just (B²/λ+2BC+λC²)/2; a slope-1 cut is optimal only for equal required depths. The optimum is among positive *linear* cuts, not a lower bound for all auxiliary constructions.

## Insert the manuscript's unequal thresholds

Fix n,ρ,b as in the manuscript and choose any fixed small η>0. For each selected good prime impose the weighted congruence with
```
        λ = 20ρ/n,
        t_q = (1+η)·4hρ/(bnq).
```
The block has power K'=bnqK/(2h). Every product term then has weight at least (1+η)2ρK. A term surviving mod q^B has a<ρK+1, hence λj>(1+2η)ρK−1. For large K this ensures j≥0.05nK. The block therefore pays exactly the local kernel test used in the manuscript, *provided* the same later comparison and transfer hypotheses apply. For finite chosen primes and h large, the active Φ-page cutoff is about (1+η)h/(5bq), so h≥D ceil(t_q/λ) holds, for example for b≥2 and η≤1.

CRT and the same coefficient-box argument now give leading height budget
```
 limsup_h log||F||∞ / h
   ≤ (1+η)² · (2ρ/(5 b² n)) Σ_q (1+1/q) log q/q.
```
Shannon's slope-1 simplex with the manuscript's original r_q=h/(bq) has leading coefficient 1/(2b²) against the same prime sum. The weighted budget is smaller by the factor (1+η)²·4ρ/(5n), before any archimedean cost for substituting the pencil. The reciprocal-prime weight does not change. If one compares instead to a slope-1 cut tightened to the *same* two thresholds, the area ratio is 4BC/(B+C)²; both optimizations can thus be separated.

The index and local block inclusion are unconditional. This calculation does not produce a generic kernel or rational point without the manuscript's global arithmetic machinery. The archive connection is the named Ferrers cut: keep the two local loss coordinates, then price the orientation the argument actually consumes.

## Jointly optimizing the shortened block

[Riemann's shorter-block calculation](https://github.com/eliottcassidy2000/math/blob/b4a4ef481f385ae71d0db38716f5e44f5c342b88/research/riemann-bsd-shorten-block-prime-credit.md) gives a second knob. Use ceil(βq) instead of bnq steps, write γ=0.05n and c=0.98, and choose t_q=(1+η)·4hρ/(βq), λ=ρ/γ. The limiting coefficient height divided by h is (1+η)²·8ργ/β² times Σ log(q)/q to leading order. The manuscript divides that contribution by a further 2 for the per-step archimedean loss. The per-step finite-place credit contributes cρ/β. Ceiling and q+1 versus q errors are summable in q, and the curve constant is budgeted separately. Sending the margin η to zero, the net coefficient is
```
       ρ[c/β − 4γ/β²],
```
maximized at β=8γ/c with value ρc²/(16γ). At this choice the top used Φ-page lies near (c/2)h/q, strictly below the degree cap for all sufficiently large selected primes. A small fixed margin still gives a positive coefficient. This is an optimization of the manuscript's specified block budget, conditional on the existing transfer and slope comparisons.
