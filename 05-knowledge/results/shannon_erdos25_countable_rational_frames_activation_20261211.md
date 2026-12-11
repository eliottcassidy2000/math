# Erdős #25: countably many rational phase frames with a summable denominator bill

The harmonic first-hit estimate for a single residue fiber distinguishes a local distortion from the actual Haar width. For countably many rational alignments there is a complementary global result: **activation removes the logarithm of the denominator** from a sufficient Haar budget.

## Statement

Partition a bank of rules into countably many frames i. In frame i, fix a rational 0≤u_i/v_i<1 in reduced form. Each modulus m in that frame is coprime to v_i and its residue is determined by v_i n≡u_i (mod m). Let V_i be the unactivated union of these classes in the profinite integers, and let V=∪_i V_i. Suppose
```
Σ_i v_i μ(V_i) < ∞.
```
Each rule becomes active at any finite threshold not below its modulus. Then the activated union has logarithmic density μ(V), with the same convergence after restriction to any fixed residue cylinder. The result allows arbitrary overlaps across frames and does not require the sum of reciprocal row moduli to converge. It is a sufficient criterion, not a general solution of Erdős #25.

## A centered union, with a localized logarithmic limit

Let D be any system of divisors and M=∪_(d∈D) d Zhat. For each X,
```
Σ_(1≤n≤X, n∈M) 1/n ≤ H_X μ(M).
```
Here only divisors ≤X can contribute to the sum. For that finite bank, sample independent geometric valuations at all primes ≤X with the Haar valuation law. Its product integer has weights proportional to 1/n; conditioning on product ≤X gives the harmonic law up to X. Being a multiple of a bank member is increasing in the exponents, while being ≤X is decreasing. Product association gives the inequality. A finite bank already has ordinary density given by Haar (it is periodic), and increasing finite banks yield a matching asymptotic lower bound by continuity from below. Thus logarithmic density exists and equals μ(M).

The same limit holds in every fixed residue cylinder C, with value μ(M∩C) in the ambient normalization. Each cylinder has a lower limit at least that value, by finite-bank approximation. Subtract the lower bounds for the other cylinders of the same modulus from the known total limit to get the matching upper bound. This also holds for an affine progression, including its further restriction by any fixed congruence.

## Passing to rational frames

For a fixed frame put y=v_i n−u_i>0. It identifies the frame's unactivated hits with the centered multiple union on y restricted to a single residue mod v_i. The harmonic weights differ from v_i/y by an absolutely summable error for this fixed frame, and the upper endpoint becomes v_i X−u_i. For every modulus in the frame, multiplication by v_i is invertible mod that modulus, so affine transfer of Haar holds after conditioning the y coordinate on its progression. To see this even with a further fixed congruence n≡r mod Q, the affine map n↦v_i n−u_i sends this progression to one of modulus v_i Q. Its Haar index is multiplied by v_i and a finite union may be checked by counting complete periods; the general assertion follows by increasing finite banks. Consequently unactivated hits in the frame, restricted to any fixed residue cylinder C, have logarithmic density μ(V_i∩C). Activated hits have the same limit: a finite subbank can lose only finitely many hits, and the unactivated frame supplies the upper bound.

Finite collections of frames have the limit μ of their union. Indeed approximate every V_i from inside by finite rule unions. Outside the finite approximation, a frame contributes upper frequency at most the difference of its two known logarithmic frequencies. The sum of these tails can be made arbitrarily small for finitely many frames. This proof works unchanged with a fixed cylinder restriction.

## Uniform control of infinitely many frames

For an individual frame use 1/n≤v_i/(v_i n−u_i), and discard the progression condition on y. The centered harmonic bound gives
```
Σ_(n≤X, frame i activates n) 1/n ≤ v_i H_(v_i X) μ(V_i).
```
The naive sum of these estimates would demand an extra logarithm in v_i. But if frame i contributes any hit through X, some row m≤X is active. Its Haar width is 1/m, so μ(V_i)≥1/X. In the summable tail we may assume all v_i μ(V_i)<1, hence each frame active through X must have v_i<X. For those frames H_(v_i X)≤1+2log X. Their total mass divided by log X is therefore at most (2+1/log X) times the tail sum of v_i μ(V_i). This tends uniformly to zero as the fixed finite head grows. The ambient bound also suffices inside any fixed cylinder. The Haar tail tends to zero since v_i≥1. This proves the criterion.

The condition accommodates a genuinely infinite set of alignments with divergent reciprocal row sum. Take v_i=2^i, u_i=1, and distinct odd primes q_i≥4^i. For each frame use all m=q_i p where p ranges over odd primes outside {q_j}. The moduli are distinct and reciprocals in each frame already sum to infinity. In the center-aligned copy, independent divisibility by p and the divergent reciprocal sum give Haar width exactly 1/q_i. Hence the weighted frame sum is finite even though no finite family of phase parameters was assumed.
