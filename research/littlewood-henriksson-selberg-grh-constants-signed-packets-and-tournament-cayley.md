# Henriksson's Selberg GRH constants: signed packets, squares, and the tournament Cayley read

**Source and status.** [Hexagon v1](https://hexagonmath.org/2612.03876v1), [main.tex](https://hexagonmath.org/api/v1/works/2612.03876v1/source?path=main.tex), Adam Henriksson, *A counterexample to the generalized Riemann hypothesis for the full Selberg class*. The matching arXiv identifier is a different paper. The author reports a Lean-checked main theorem and publishes [the formalization record](https://zenodo.org/records/25378276); I read the TeX statements and estimates, not an independent kernel replay. The claimed scope is the full Selberg class, not the Riemann hypothesis for zeta or GRH for automorphic L-functions. The case split is important: if zeta has an off-line zero then its 25th power inherits it; otherwise the stated short-interval input plus the construction supplies the separate family.

## Equation ledger: what the numbers do

| Constants | Role in the displayed argument |
| --- | --- |
| 25, 24 | Degree 25 for the radial transform and local Euler denominator; its reciprocal symmetry has degree 25, its high linear marking term is degree 24. |
| 11, 12 | Spherical-coordinate amplitude is (1−u²)^11, with Bessel decay v^−12 after integration by parts including the endpoint term. Not an arithmetic mod-11 mark. |
| 15, 30, 3/5 | The radial weight r^−15 becomes N^30 n^−3/5 when r_n=n^(1/25)/N². The two rescaled kernel integrands have powers 9 and 10 paired with decay 12. |
| 1, 2, 25, 4/5 | The cutoff r=N^−1 is n=N^25, and the radius scale is N^−2. Prime windows of length x^(4/5) give relative displacement O(x^−1/5); 25 times this saving exponent is 5, producing the N^−5 Fourier norm at the boundary. |
| 9, 16, 64/5 | Plant N^9 primes near N^16, with window exponent 16·(4/5). The weight bill is N^(9−16·3/5)=N^−3/5. Two planted prime factors are beyond N^32>N^25, so their cross terms do not enter the truncated packet. |
| 11/20, 9/16, 23/40, 1/80 | These are 44/80, 45/80, 46/80: two guard lines and their central model line. The real exponent 9−16σ is ±1/5 at the guards. The imaginary cap is 3; the Rouché centers are chosen with ordinates at most 2 in absolute value. |
| 1/16, 2π, 3−e | Scale by w=16 log(N)(s−s_j): the model is 1−e^−w, the centers are 2π apart in w, and a first-order estimate on the unit circle gives positive gap 3−e. |
| 5/2 | Uniform error exponent on the stated box, with the Fourier term N^(25−50σ) tightest at σ=11/20. This is not an observed displacement of the zeros. |
| 1/8, 1/10, 1/40, 1/63, 64/63, 64/189 | Norm-ball and contraction bookkeeping. Small marked mass and the Fourier correction keep the prime parameter within [−1,1]; these rational choices are not necessary equalities. |
| 24, 25, 1/2 | P_t(X)=(1−tX)−X^24(X−t) is anti-reciprocal. The disk inequality is (1−t²)(1−|X|²)≥0; root unitarity is local. The critical real part 1/2 is a different global requirement. |

Here 9+16=25 is a genuine Pythagorean square identity but the analytic checks use **inequalities**, not that identity. In particular the proof uses 9/16>1/2, 9<16·3/5, and 2·16>25. Those three checks do not force 3,4,5.

## A robustness result: the packet's bias, not the entire sign tape

Conditional on the stated analytic construction, allow any assignment t_p∈[−1,1] on at most N^9 marked primes in the same interval and let M=−Σ t_p>0. The sequence v of marked coefficients obeys the same weighted norm bound by absolute values. The local factor is already defined for every such t_p. Below the truncation, each marked prime can occur only once, and its coefficient in the Euler series is t_p. Therefore the proof of the approximation goes through with main term
```
ζ(25s)(1−M N^(-16s)).
```
Indeed all discarded marked terms can be bounded in absolute value by the original all-minus packet, including the Taylor error from replacing p/N^16 by 1. Fix 0<δ<1/5 and take N^(44/5+δ)≤M≤N^9. The new model line is (log M)/(16 log N), uniformly separated from both guards. The Rouché argument applies there with the same imaginary spacing. On a circle |w|=K N^(-5/2) the model factor has modulus ≥|w|/2 for large N; choose fixed K larger than the uniform error constant divided by the uniform nonvanishing zeta bound. Thus each modeled simple zero is located to O(N^(-5/2)/log N), not just O(1/log N). The construction and its analytic inputs are still assumptions of this extension.

For ±1 coefficients this allows nearly half the marked signs to change: for N^9 marks it suffices that the excess of negatives over positives is at least N^(44/5+δ). The zero model reads **net bias**, not a tournament adjacency table placed on those same addresses. A tournament with balanced marginals is therefore not automatically a source of an off-line zero in this construction.

## Exact bridge to the archived tournament pencil

Apply the [marked Cayley pole decoder](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/research/grh-cayley-tournament-multiradius-pencil-and-multiplicity.md) at A=2+iτ_j, aligned with the model ordinate τ_j. Its coordinate is z=(s−A)/(s−A+3). At the all-minus model center 9/16+iτ_j the image is −23/25. For the true zero the image differs by O(N^(-5/2)/log N). So this pole's individual high-lag geometric rate tends to **25/23**. The functional-equation reflected model center 7/16+iτ_j maps to −25/23, outside the unit disk, exactly reciprocal. This calculation gives a concrete conditional input to the finite pencil; it does not say that this one pole is nearest, that all contributions add without cancellation, or that the ordinary zeta function has it.

## Square and aliquot references, not new analytic premises

The [square-sigma archive](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/05-knowledge/results/session82_decimal_aliquot_square_sum_20261028/check_square_sigma.py) already distinguishes a square sum from an unmarked aliquot edge. On the requested support {2,3,11}, n=66 has σ(n)=(2+1)(3+1)(11+1)=144=12² and s(n)=78. Both 11 and 12 also appear in the spherical calculation, but the divisor product and the Fourier endpoint integration are distinct mechanisms. Small independent checks: s(9)=4, s(16)=15, s(25)=6, and s(24)=36; the three square inputs do not turn into a matching three-square relation under iteration.
