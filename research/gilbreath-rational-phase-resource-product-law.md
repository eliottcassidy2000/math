# The rational-phase least-drift multiplier has an exact product law

[Euler’s all-mask lift theorem](https://github.com/eliottcassidy2000/math/blob/eb2e4f644ea5ac51d65a61f6b9be1244302df2a7/research/gilbreath-all64-rational-phase-lift-minimum-drift.md) gives a deterministic least scale. It also gives a limiting *law* across rational phases, and a distinct law when the population is selected by physical drift rather than by denominator.

Fix one legal mask. Sample reduced nonzero fractions a/b, |a|≤A, 1≤b≤B, with A,B→∞. For a prime p≥7 let n_p be the number of finite residues d∈F_p with an empty quadratic wheel; include d=0 in this count. Let I_p mark whether p divides the least multiplier J=h_min/b. The limiting indicators are independent, and J=6∏_(p≥5) p^I_p. The exact Bernoulli probabilities are:
```
p=5:  q=1 if the mask saturates the flat 5-wheel, else q=5/6.
p=7:  q=(n_7 + indicator(flat 7-wheel saturation))/8.
p≥11: q=n_p/(p+1).
```
Only finitely many q are nonzero by the uniform Weil tail. All masks saturate the flat 3-wheel, so 3 always divides J; 2 always divides J from parity. At 5, the prime must divide h, and if the mask also saturates it then either the denominator misses 5 or the numerator is a unit, in both cases forcing 5|J. At 7, a finite bad projective residue forces 7|J, as does the infinite residue exactly when the mask saturates there. Beyond 7, only finite bad residues force the prime into J. This accounts separately for the denominator-zero chart rather than folding it into the ordinary zero.

**Counting proof.** For any fixed squarefree M, reduced lattice points equidistribute among pairs (a,b) modulo M which are not jointly zero at any prime of M. One elementary proof inserts Σ_(d|gcd(a,b)) μ(d); only coprime d matter after fixing a primitive residue class; count each resulting lattice rectangle by area plus boundary, then sum up to min(A,B). The boundary error is O_M((A+B)log(2 min(A,B))) and the truncated Euler-product tail is O_M(AB/min(A,B)). CRT makes the finite projective coordinates independent and uniform on their p+1 possibilities. Apply this with the primes in the finite wheel bank. In particular E[J^s]=6^s∏(1+q_p(p^s−1)) for any real s in the limiting denominator-box model.

**Physical-drift selection.** Count reduced phases with |a|≤A and h_min≤X. Within each prime pattern J=j the denominator cutoff is X/j. Equidistribution and the finite bank give
```
number of phases ~ (2 A X / ζ(2)) · E[1/J].
```
Thus the physical-drift sample tilts each phase by 1/J. It still has independent indicators, but with probabilities (q_p/p)/(1−q_p+q_p/p). This is an exact product tilt, not a model of consecutive primes.

**Mask 23 numbers.** In increasing prime order from the [31-prime bank](https://github.com/eliottcassidy2000/math/blob/572182fe2ac12eb611305b61dd380e9575fba742/research/gilbreath-rational-phase-always-lifts-and-intermediate-frontier.md), the n_p are
```
6,9,12,12,12,14,16,15,16,16,12,10,12,8,6,8,8,5,6,6,1,3,4,5,1,1,3,1,1,1,1.
```
These use all p residues (including zero), exactly as in that finite replay. Flat saturation occurs at neither 5 nor 7. For the denominator-box sample the geometric mean J is about 4.5943×10^11, its arithmetic mean about 1.8924×10^26, and P(J=30)≈6.6899×10^−6. Under the physical-drift cutoff the geometric mean drops to about **291.40**, and the arithmetic mean becomes 1/E[1/J]≈577140.72. The physical expression's coefficient divided by AX is approximately 2.10669×10^−6. These numerical displays are evaluations of the exact finite products, not empirical fits.
