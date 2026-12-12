# Rational sharp-rank power spectra: only orders 2 and 3, witnessed by elliptic curves

**Result.** Let D be a finite nonempty set of positive integers, and let τ be the smallest number of primes meeting the prime factors of every degree (assume τ finite). At degree/rank 2^(τ−1), the sharp complex ambiguity from the [degree-transversal theorem](https://github.com/eliottcassidy2000/math/commit/8dcf2f9591f1387976f1d76ebe90ce920918661e) occurs over Q only as follows:

- For τ=1: D consists of even degrees, and the opposite linear roots are t,−t with t∈Q*.
- For τ=2: every degree in D is divisible by 2 or 3. Up to swapping the spectra all examples are the roots of X²−tX+t²/3 and X²+tX+t²/3, with t∈Q*. In particular the pair has integral coefficients exactly when t is an integer divisible by 3.
- For τ≥3 there is no rational-coefficient ambiguity at this rank. This is stronger than real-coefficient recovery: the cyclotomic Galois action, not just complex conjugation, must preserve each half of the cube.

All roots here are nonzero; degrees denote power maps on their multisets. This concerns recovery after descent, not existence of Deligne companions.

## Proof

Use [Hardy's equality classification](https://github.com/eliottcassidy2000/math/blob/800509fb2657d034607ffdb80716f4a0b459723d/05-knowledge/results/hardy_frobenius_sharp_cube_rigidity_real_coefficients_20261212.md): such an ambiguity is exactly the two parity halves of a cube with vertices α∏g_i^(e_i), e_i∈{0,1}, and nontrivial, pairwise coprime orders m_i=ord(g_i). A degree matches the two halves iff it is a multiple of some m_i. In a common splitting field L over Q every g_i is a ratio of roots, so Q(μ_M)⊂L for M=∏m_i. All unit multipliers in (Z/MZ)* occur as restrictions of Galois elements of L/Q (see [the cyclotomic Galois calculation](https://math.stanford.edu/~conrad/121Page/handouts/cyclotomic.pdf)).

A Galois element maps α to another cube vertex, and acts on axis exponents by e_i→δ_i+u_i e_i, with δ_i∈{0,1} and u_i∈(Z/m_iZ)*. For m_i>2 preserving its two levels requires either u_i=1 and δ_i=0, or u_i=−1 and δ_i=1. Therefore φ(m_i)≤2 for every axis: the allowed orders are 2,3,4,6. There can be at most two pairwise coprime orders from this set. If there are two, the candidates are (2,3) and (3,4). The latter is impossible: CRT realizes inversion on the order-three axis and identity on the order-four axis, forcing exactly one bit flip, contrary to preservation of each parity half. For rank one the roots themselves are rational, so only order two is possible.

For (2,3) write g=−1 and h a primitive cube root. The traces of the two pairs are ±α(1−h), and their common product is −α²h. Since (1−h)²=−3h, letting t=α(1−h) gives the two polynomials in the statement, and conversely these polynomials realize the parity cube (take α=t/(1−h)). Rationality forces t∈Q*, and integrality is now immediate. This classifies equality, not the next rational failing rank.

## An actual Frobenius realization over F₃

Use E_+: y²=x³−x+1 and E_−: y²=x³−x−1. They are smooth (the derivative on the right is −1, and the projective point at infinity is smooth). At each x∈F₃, x³−x=0. The first curve has 7 points, the second just 1, giving opposite traces −3 and +3. Their Frobenius characteristic polynomials are exactly X²±3X+3. Thus these are geometric weight-one, integral examples, not just arbitrary real spectra; all power reads of degrees divisible by 2 or 3 match, and no other degrees do. Indeed the first trace terms are (2,3,3,0,−9,−27,−54) for t=3, with opposite signs at odd degrees for t=−3; the cube proves all subsequent matches.

An integral sharp rank-two ambiguity with common product q^w for a prime power q and positive integer w necessarily has residue characteristic 3 and v₃(q^w) odd: q^w=t²/3 with t∈3Z. This necessary arithmetic restriction is not a claim that all such candidates occur geometrically.
