# Antiperiodic wheels obstruct every exact binary histogram, even rare ones

The concurrent repunit arguments [Erdős](https://github.com/eliottcassidy2000/math/commit/13f619c772f75e22d21c4127271648546246b512), [Littlewood](https://github.com/eliottcassidy2000/math/commit/82007a8087fb8340b858afec9a8e23ac02395ae1), and [Gauss](https://github.com/eliottcassidy2000/math/commit/58255c3c176528f869dc98bbf10f2a12a2ddeb7e) identify the scale k/log k for balanced histograms. Here the modulus is instead b^L+1; opposite-sign positions make the lower bound deterministic for **every** prescribed binary histogram, including ones with a rare digit.

**Theorem.** Fix b≥5, L≥2 and k=2RL. Write m=b^L+1 and g=gcd(m,b−1)≤2. Take any exact histogram on digits {0,1}, let s be its smaller count, and fix an arbitrary digit suffix. On its digit-sum coset modulo m, the relative RMS error from uniform is at least

    sqrt(L) exp(−C_b s/L).

In particular it is at least L^(1/4) if s ≤ (L log L)/(4C_b), irrespective of the total length k. Taking s on the order of L log L yields log m on the order of s/log s. This is a matching-order lower obstruction to the [rare-digit upper range](https://github.com/eliottcassidy2000/abstract-structures/commit/5c1472e6fd200dfeb6771ba68ecfd395f8be521b), not just the balanced k/log k range. For even b these bad moduli are coprime to b(b−1), so discarding the forced digit-sum torsion does not remove them. In base 7 the forced coset has index at most two.

## Proof: opposite pairs, then Jensen

Work first with the unshifted upper block. In every length-2L period pair position j with j+L, for j=0,...,L−1. Their two weights are opposite modulo m, because b^L=−1. Given unordered digit assignments in all pairs, their orientations are independent uniform choices, even under the fixed histogram. Equal digits contribute 1 at h=1; a mixed pair contributes

    cos(2π b^j/m).

All these cosines are positive and uniformly bounded away from zero, since b^j/m<1/b≤1/5. Let W_j=−log cos(2π b^j/m). Then Σ_j W_j≤C'_b: each W_j is bounded by a constant times (b^j/m)^2, and those squares form a bounded geometric progression. The Fourier coefficient at 1 is E[exp(−T)], where T is the sum of W_j over mixed pairs. A specified pair is mixed with exact probability 2s(k−s)/(k(k−1))≤2s/(k−1), irrespective of its location. Hence E[T]≤C'_b R·2s/(k−1)≤C_b s/L. Jensen proves a *pointwise-in-histogram* lower bound exp(−C_b s/L). This also works if the minority digit count stays tiny while k grows.

Multiplying the upper block by b rotates all the positions modulo k without changing its ensemble, because b^k=1. So the L characters h=1,b,...,b^(L−1) have equal magnitudes. They are distinct and nontrivial on the forced coset because b^(L−1)<m/g. A fixed suffix only shifts the orbit of h and adds a unit-modulus phase. Parseval now gives the claimed relative RMS bound.

More generally, the same reasoning works on any fixed digit alphabet of diameter d<b/4. In a pair with digits a,c use −log cos(2π(a−c)b^j/m), bounded by C_{b,d}(a−c)^2(b^j/m)^2. The expected squared difference under two distinct sampled positions is 2k times the empirical variance divided by k−1. This gives a Fourier lower bound exp(−C_{b,d} R Var(digits)) before accounting for the forced coset. If that coset index is G=gcd(m,(b−1)gcd of digit differences), the L character count still applies whenever b^(L−1)<m/G.

No transfer to prime-weighted fibers is claimed. The new distinction is between rare-digit count and total length: fixing more digits of the majority type cannot defeat the obstruction.

## Total variation: an exponentially good separator, uniformly over the histogram

The same all-histogram theorem separates the laws in total variation, without any approximations by independent digits on the conditioned side. Undo the fixed suffix by its affine bijection. On residues define the statistic F(x)=sum over j=0,...,L−1 of cos(2π b^j x/m). Under the exact histogram its mean μ is at least L exp(−C_b s/L) by the positive coefficient and the rotation. Under uniform on the allowed coset the mean is zero.

Changing one input digit by Δ changes F by at most 2π|Δ|/(b−1): in the list of rotations the absolute values of representatives of b^(j+i) are b^0,...,b^(L−1) in some order, and their sum divided by m is less than 1/(b−1). Hence swapping two binary sites changes F by at most 4π/(b−1). Generate the conditioned histogram by sampling the s minority positions without replacement. At any reveal, two candidate next positions couple their completions by exchanging those positions, changing the terminal statistic by at most this same bound. The s-step martingale bounded-difference inequality gives lower-tail probability exp(−c_b μ²/s) at μ/2 (the case s=0 is deterministic).

On the uniform side, first sample an integer from [0,b^L−1] by independent ordinary base-b digits. Each digit has bounded influence at most 2π by the same geometric calculation. Its expectation differs from the zero mean on the complete residue set by at most 2L/m, since just one extra endpoint was removed. Bounded differences now give upper-tail probability exp(−c'_b μ²/L) at μ/2 for large L. Add the endpoint and restrict to the forced coset: the probability increases by at most a factor g≤2, plus O(1/m). The event F≥μ/2 therefore proves
```
TV ≥ 1 − O_b(exp(−c''_b μ²/(L+s)) + 1/m).
```
For s ≤ (L log L)/(4C_b), the error is O_b(exp(−c_b sqrt(L)/log L)+1/m). Thus the exact rare-digit fiber and uniform distribution are nearly disjoint in mass at the supposedly problematic scale, even though this argument does not identify their supports. The proof refines the independent [repunit total-variation barrier](https://github.com/eliottcassidy2000/math/commit/2cca453059eacc31587425de1172bfb54543d123) by using the antiperiodic positivity and concentration in the **minority count**, not in the entire digit length.
