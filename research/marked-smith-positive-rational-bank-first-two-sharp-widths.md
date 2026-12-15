# The first extra width has an exact rank price for a rational Smith probe bank

The [moment-conditioned rational threshold](https://github.com/eliottcassidy2000/math/blob/e4e767a75d9b201edd42c4eee2410cb07b49ef9b/research/marked-smith-rational-probe-with-known-moments-sharp-rank.md) asks for the least collision rank with no width cap. With a width cap, there is an exact answer at the first two admissible widths, even for several probes.

Fix distinct positive reduced rational probes a_i/b_i≠1 and matching ordinary moments through h−1, with the zeroth meaning rank, with h≥1. Exponents are integers in a shared interval of width W (difference of its endpoint exponents). Put
```
P0(x)=(x−1)^h ∏_i(b_i x−a_i),        D=h+#probes,
c_j=[x^j](1+x)^h ∏_i(a_i+b_i x),    S=Σ c_j.
```
There is no collision for W<D at any rank. At W=D the smallest rank is S/2. At W=D+1 the smallest rank is **max_j c_j**, attained by P0(x)(x+1). The same statement works for positive algebraic probes when the combined primitive minimal-polynomial factor has only positive real roots, using c_j=|[x^j]P0|.

**Proof.** Subtract the spectra and shift by a common monomial. The difference P is an integer polynomial and its positive and negative masses coincide; either mass is the smallest rank capable of realizing that difference by two spectra. The moment constraints are equivalent to (x−1)^h dividing P, by the triangular change to falling factorials, and the probe constraints supply the primitive rational factors. Therefore P=P0 Q with integer Q by Gauss's lemma. This gives the minimum width D and the answer there.

At width D+1 write Q=u+vx with integers u,v. If u≠v then
```
||P||₁ ≥ |P(−1)| = S |u−v| ≥ S.
```
The only remaining choice is a multiple of x+1. The magnitudes of P0's coefficients form the sequence c_j, whose signs before taking magnitudes alternate. Consequently the norm of P0(x)(x+1) is the total variation of (0,c₀,…,c_D,0). The sequence is unimodal, since its generating polynomial is a product of positive linear factors (equivalently, its coefficients are log-concave). The variation is exactly 2 max c_j. And max c_j≤S/2: there is at least one factor (1+x), so each coefficient is the sum of two adjacent coefficients of a positive series of total mass S/2. Thus x+1 is optimal. Evaluating at −1 is an exact obstruction to any other primitive linear quotient beating it.

For one probe a/b with a≥b, the sharper rank at width h+2 is
```
a binom(h,floor((h+1)/2)) + b binom(h,floor((h+1)/2)−1).
```
This coefficient is maximal by the adjacent binomial ratios. For z=2 and h=6 (matching through the fifth moment), width 7 needs rank 96 and width 8 already drops to rank 55. The width-free sign-run bound is only 13 here and concerns a different optimization. At z=2,h=2 the width-3 threshold is 6 and width 4 achieves the width-free optimum 5. Agreement of centered moments is equivalent to agreement of ordinary moments here since the first moment is common when h≥2.

This prices the numerical Smith-spectrum observer in a bounded exponent register, not its realization in the particular Project 11 quotient. The [period/cokernel atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) is a reminder to keep the exponent phase, the width, and the read parameter as separate constraints.
