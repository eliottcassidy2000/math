# Sharp shared-knot count for two positive exact cluster readings

This combines [the one-new-atom retuning](grh_paired_exact_filters_common_zero_and_sharp_window_20261210.md) with [Euler's common-support exact guard](https://app.slack.com/archives/C0CR5PHT4LR/p1796908431757409). Within an arbitrarily small enlargement of the shortest real-knot window for frequencies close to 1,…,m, the exact minimum number of shared knots for **two distinct positive packets** annihilating the prescribed m frequencies is **2m+2**. They can be chosen so that their only common Mellin zeros are the 2m prescribed points. This is a real-knot Fourier result, not a claim about actual zero clusters or unconditional prime signs.

## Upper bound: mix two packets, keeping their common anchored knot

Let P be the shortest (m+1)-atom packet. The one-new-atom retuning fixes P's leftmost knot. It produces Q with at most m+2 atoms in the common short window and whose only zeros in common with P are the prescribed ones. Their two supports overlap at the fixed anchor, so together use at most (m+1)+(m+2)−1=2m+2 knots.

Choose distinct real λ,μ in (0,1). The two packets (1−λ)P+λQ and (1−μ)P+μQ now give positive mass to **every** knot in their shared union, and retain the exact moments. Their 2×2 mixing matrix is invertible, so their common zero set is exactly the common zero set of P,Q. No root-location claim for each separate mixed packet is needed. Width is unchanged by taking the union and can be made arbitrarily close to the single-packet optimum.

## Lower bound: a short moment bank has independent columns

Fix a compact interval of width strictly between the harmonic optimum and 2π. For all frequency vectors sufficiently near (1,…,m), evaluation of
`1, cos(ω₁ t), sin(ω₁ t), …, cos(ω_m t), sin(ω_m t)`
at any 2m+1 distinct points of the interval is an invertible square matrix. If this failed along a sequence approaching the harmonic vector, choose nonzero annihilating real linear combinations with normalized coefficient vectors. Their limit is a nonzero trigonometric polynomial of degree at most m, with at least 2m+1 zeros counted with multiplicity. For coalescing knots, repeated Rolle and convergence of all derivatives give the required multiplicities. The interval is shorter than 2π, so multiplying by e^(imt) contradicts the degree 2m bound. This compact argument permits arbitrary knot spacing, even multiple almost-coincidences. By padding, columns are also independent for every smaller knot set. Any interval of that width can be translated to the chosen one, since translation preserves each sine-cosine plane and the constant.

If two normalized packets use identical knots and kill the same m frequencies, their mass difference annihilates this entire moment bank. On at most 2m+1 knots independence forces all mass differences to vanish. Hence distinct packets need at least 2m+2 knots, which matches the construction. For small enough width enlargement the same compact interval applies to the optimization comparison. At the exact shortest width two distinct packets are impossible for the stronger reason that the shortest packet is unique up to translation.
