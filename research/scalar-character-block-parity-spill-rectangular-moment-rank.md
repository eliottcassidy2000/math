# Rectangular moment ranks for the spill of block parity digits

Let (q=\sum_{i=1}^m y_i\bmod2), where (y_i) is the AND of k disjoint binary coordinates, m≥4, k≥2. Let f be a virtual sign character with f(0)=0, divisible by (2^k), whose degree-k digit is q. We count spill marks where q=0 and (f/2^k\equiv2\pmod 4), a subset of the marks forced outside the leading support. This extends the [quadratic-pair moment bound](https://github.com/eliottcassidy2000/math/blob/33725e13dfdb45de81d0d03876c538d4f1f01710/research/scalar-character-bent-second-digit-spill-moment-rank.md) in a different direction from the [exact three-block formula](https://github.com/eliottcassidy2000/absolute-shtuka/commit/3dbc930898e31455f74620a7f05d4d6fbd97681e): here the number of blocks is at least four and k can be odd.

Put (d=\lfloor k(m-3)/2\rfloor), (d'=k(m-3)-d). The number of spills is at least two plus the following computable rectangular incidence rank. Choose a set of split blocks I and, for each i∈I, a nonempty proper subset (A_i) of its k coordinates. Put (b=|I|, c=\sum_i |A_i|). Discard this choice unless
`t=(d−c)/k` and `t'=(d'−(kb−c))/k`
are nonnegative integers. For each remaining choice add the binary rank of the disjointness matrix between t-subsets and t'-subsets of an ((m-b))-set. In particular, for **four blocks**, only one block can be split, and the formula simplifies to
$$
\#\mathrm{spill}\ \ge\ 4\binom{k}{\lfloor k/2\rfloor}+2 .
$$
For k=2 this is the known sharp ten. For triples and four-bit blocks it gives 14 and 26 respectively, with no sharpness assertion.

## Proof

Write (u=f/2^k) and (Q=\sum_i y_i) over the integers. The Boolean coefficient of f in degree D is divisible by (2^D), so modulo four (u=Q+2h) with h of degree ≤k+1 over F₂. On the zero set of q the spill bit is (u/2\bmod2). Its extension by zero is
`g=(1+q)(Σ_{i<j} y_i y_j+h)`.
The degree-3k part of g is fixed: the sum of products of three whole blocks. The term involving h has degree ≤2k+1<3k.

Let S be the support of g. Take row evaluations of all degree-d monomials and column evaluations of all degree-d' monomials on S. A matrix entry is the sum of g times the union monomial over the full cube. It is therefore one exactly when the row and column sets are disjoint and their complement is three whole blocks. Also |S| is even, and each row and column evaluation has even weight because (3k+d<mk) and (3k+d'<mk). Thus this rectangular Gram factors through the even-weight subspace modulo its all-ones radical, of dimension |S|−2.

A nonzero block of this Gram is indexed by the same split blocks on both sides, with opposite subsets inside them. The row and column choose disjoint full-block t- and t'-subsets from the remaining m−b choices. No other row/column groups interact. Ranks add over these blocks, proving the formula. If a numerical rank is desired, transpose so that (u=\min(t,t')), complement the larger-side subsets, and use [Wilson's subset-inclusion diagonal](https://www.sciencedirect.com/science/article/pii/S0195669813800467): the entries are (inom{u+3-i}{3}) with multiplicity (inom{m-b}{i}-inom{m-b}{i-1}), and only the odd entries contribute. When m=4 the union of a row and a column has size k, so it fills just one block: there are four choices, each paired by complementation on its (inom{k}{d}) row subsets.

For example at m=5,k=3 the rank is 184: the two-split-block choices contribute 180, and the full-block versus full-block disjointness matrix has rank four. Thus at least 186 spills are forced. This lower bound records genuine integral carry outside the leading support. It does not follow from the Reed–Muller weight of the leading digit or imply a projective realization.


## Asymptotically sharp half-zero spill for any fixed block length

Set N=mk and D=N−3k. Write R_ℓ for the rank of the opposite-degree moment block using degrees ℓ and D−ℓ. Taking all row degrees in increasing order and column degrees in decreasing order gives zero blocks whenever their total degree is below D. Selecting a rank minor at each opposite-degree block yields a block triangular minor, so the support is at least Σ_(ℓ=0)^D R_ℓ. This is the simultaneous-rank mechanism of the [quadratic rectangular bound](https://github.com/eliottcassidy2000/math/blob/9dda610c5e83bcd22450e6e23a5364909e42d8d2/research/scalar-character-bent-spills-rectangular-graded-moment-bound.md), here for general k.

For ℓ≤floor(D/2), the split-block generating polynomial is (1+z)^k−1−z^k, the unsplit polynomial is 1+z^k, and the Wilson binomial-difference and four-step selector supply (1−z^k)/(1−z^(4k)). Hence through degree floor(D/2),
`Σ R_ℓ z^ℓ = ((1−z^k)/(1−z^(4k))) (1+z)^(mk)`.
By transpose symmetry the stated lower bound is twice the cumulative rank through floor(D/2), with the last rank counted once when D is even. Thus it equals the coefficient at d=floor(D/2) of
`(1+z)^(mk) (1+z+...+z^(k−1))/(1−z^(4k))`
multiplied by 1+z for even D, or 2 for odd D.

For fixed k and m→∞ this coefficient is (2^{mk}/4+O_k(2^{mk}/\sqrt{mk})). Each of the k shifted tracks samples the lower half of the binomial coefficients at spacing 4k; complete blocks of 4k have monotone entries there, so the discrepancy from taking their average is bounded by a constant times the maximum coefficient. The cutoff is only O(k) from center. The final 1+z or 2 doubles the result. The honest lift `f=2^k Σ y_i` has a next-digit spill exactly when the number of active blocks is 2 mod 4. That Binomial(m,2^(−k)) count tends to uniform modulo four, giving the matching leading upper bound. Because the leading zero set has density tending to one half, **asymptotically half the zeros must spill in the next digit for every fixed k**. The later-digit support can be larger and is not determined here.
