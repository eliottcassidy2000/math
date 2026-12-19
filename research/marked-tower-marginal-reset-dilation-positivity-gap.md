# A one-phase positivity penalty can be amplified without bound

Use [Gauss's finite marginal-reset polynomial model](https://github.com/eliottcassidy2000/math/blob/543b1e948cb8e9aee989ccd1efacb4e7699df8b9/research/marked-tower-two-modulus-optimal-phase-reset.md#five-simultaneous-marginals-positivity-can-cost-an-extra-interval). For a nonempty finite set M of positive integer moduli, let d_+(M) be the least degree of a nonzero polynomial with nonnegative real coefficients whose weighted residue sums are equal for every modulus in M. The shortest phase span is d_+(M)+1 by slicing at fractional phase. Let d_0(M) be the corresponding degree with real coefficients of either sign and nonzero total mass (the number of distinct nontrivial root constraints).

For every positive integer k,
```
d_+(kM)+1 = k(d_+(M)+1),
d_0(kM)+1 = k(d_0(M)+1).
```
In particular the positivity penalty in phase units can grow arbitrarily large. The five marginals 6k,10k,14k,15k,21k have root-count bound 46k but true shortest span 47k, versus 210k for the joint read. This uses only one dilation parameter; there is no compounding approximation.

**Proof.** Suppose P(z)=Σ a_j z^j is admissible at kM and has been shifted so its least supported index is zero. For every residue 0≤r<k define a fiber polynomial Q_r(x)=Σ_j a_(r+kj)x^j, j≥0. Residues mod km are exactly (r, j mod m). Therefore each Q_r resets all the original m in M, and the fiber totals are equal and nonzero. Each Q_r has degree at least d_+(M); in particular the last fiber r=k−1 forces deg P≥k d_+(M)+k−1. Conversely the product (1+z+⋯+z^(k−1))Q(z^k) repeats an optimal base profile identically in each fiber and attains the bound. With signed coefficients and nonzero total, the fiber totals are again identical and nonzero, proving the signed version. Equivalently the minimal signed polynomial transforms as (1+z+⋯+z^(k−1))Q_0(z^k).

**Marked extension.** The constraints actually classify *all* optimal profiles. After their leftmost index is normalized to zero, a degree-optimal P is exactly any interleaving of k base optimal profiles with common total weight. Each fiber must have degree precisely the base minimum (a leading zero in any fiber would allow its own degree to be lowered by shifting). Thus the coarse weights do not force all the low-digit fibers to choose the same shape, only their total mass. In the signed case the minimal base polynomial is unique up to scale, hence all the fibers agree. This supplies a concrete split of the positivity cost from the freedom in the optimal read banks.

Archive parallels: [guarded Zeckendorf registers](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209) preserve a low digit while changing the outer address; the [Petersen port studies](https://github.com/eliottcassidy2000/math/tree/main/research) separate existence from the choice of a named read; [the exact Stern padding quotient](https://github.com/eliottcassidy2000/math/blob/867795ac771af018383ae3ea8b098fcb2fa22cfe/research/heraclitus-marked-tower-stern-padding-quotient.md) likewise keeps the erased digit explicitly. These are analogies, not needed in the argument.
