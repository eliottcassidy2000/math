# Exact paired filters on rational-square knots with no common aliases

This strengthens [the rational-square guard](https://github.com/eliottcassidy2000/math/commit/ecdf1c7efe8c63e43445bf90dc44a882387f86b1) from no common off-line zero to **no extra common zero anywhere**. Near the first m harmonics, at most **3m+2 shared knots** suffice in any log-window wider than the optimum, with exact cancellation at all prescribed ±iω_j and common multiplicity one. The weights are real and strictly positive, not claimed rational. [The real-knot lower bound](https://github.com/eliottcassidy2000/math/commit/2ef7b9e688346e5e20d35acc197b0fbfccbbef22) is 2m+2; we do not claim a sharp rational-square count.

## Two signed directions, no joint aliases

Let B={0, ±ω_1,…,±ω_m}. Choose h>0 with exp(h) a rational square, so small that exp(iαh) for α∈B are distinct. The guard occupies 0,h,…,(2m+1)h. Its first 2m+1 columns are invertible for normalization and the m sine/cosine pairs (change to complex rows and use the Vandermonde). The real signed guard
$$
G(z)=\prod_{\alpha\in B}(e^{hz}-e^{ih\alpha})
$$
has simple zeros exactly at i(α+2πn/h), α∈B, n∈Z.

Suppose a positive exact base packet P uses all guard knots and a knot x with x/h irrational. Subtract from exp(xz) its moment interpolation on the first 2m+1 guard knots: there are unique real c_j with
$$
E(z)=e^{xz}-\sum_{j=0}^{2m}c_j e^{jhz},\qquad E(i\alpha)=0\quad(\alpha\in B).
$$
At each guard alias ζ=i(α+2πn/h), the interpolation sum repeats its value at iα. Consequently
$$
E(\zeta)=e^{ix\alpha}\big(e^{2\pi i n x/h}-1\big).
$$
The expression is nonzero exactly when n≠0. Thus G and E have common zero divisor consisting of the simple points iB only, without quantitative Diophantine estimates. In particular they need not individually be free of all unwanted roots.

At each unprescribed zero of P, except 0 which is not a zero, at most one real parameter λ makes (G+λE) vanish. At each prescribed zero, G′≠0 and at most one λ makes (G+λE)′ vanish. The zero set of P is countable because P(0)=1. Choose λ outside the countable exceptional set. For small enough nonzero real ε, Q=P+ε(G+λE) retains positivity at every knot and all its moments, since both directions annihilate normalization and the marked moments. The common zero set of P and Q is exactly {±iω_j}, and the minimum of their two orders at each is one. One can also make **each** reading simple there by taking two different sufficiently small nonzero ε outside the finite derivative exceptions, instead of using P itself. The common zero divisor is unchanged by this invertible two-reading change of basis.

## Near-harmonic support count

Anchor the optimal m+1-atom real packet at 0, using [the full-rank exact retuning](https://github.com/eliottcassidy2000/math/commit/c442e5c54a043de76a950cfba7f30476907c11ab). Put the 2m+1 *other* guard knots strictly between 0 and its first positive knot, with tiny positive masses. The retuning leaves the old anchor fixed and exactly restores the moments and normalization. Round each of the m moved old knots to the log of a rational square; restore the arbitrarily small moment errors by the fixed inverse on the first 2m+1 guard columns. Positivity survives sufficiently fine rounding, including at the old anchor.

In rounding at least one old positive knot, make x/h irrational: pick a prime not dividing the numerator or denominator of exp(h), and choose exp(x) a rational square with nonzero valuation at that prime. Such squares are dense (positive rational numbers with valuation one at a fixed prime are dense, using numerators and denominators in fixed congruence classes). A rational ratio x/h would contradict the valuation on clearing denominators. Total support is (2m+2)+m=3m+2; no added off-grid knot is needed. The whole operation can be arbitrarily small in width and in any finite or compact Mellin test.

## Arbitrary frequencies and arbitrary excess width

The same alias-removal works for any m distinct positive frequencies, without a regularity hypothesis, with at most 4m+3 common rational-square knots. Suppose a positive exact probability packet is supported on [0,L] and let I=[0,L+δ] for δ>0. The origin is interior to the convex hull of the 2m sine/cosine coordinates on I. Indeed average translations of the exact packet through [0,δ]. This exact measure has an interval in its support (translate any point in the original support); any supporting linear functional for the origin would give a continuous nonnegative linear combination of the coordinates vanishing throughout that interval. Analyticity and independence of distinct exponential functions rule it out.

Insert tiny equal positive masses on the 2m+2 short guard knots in I. The required normalized moment of the remaining mass stays in the interior by what we just proved. Represent it on at most 2m+1 off-lattice rational-square knots in I: their coordinate vectors are dense in the original curve, the convex hull of a dense subset contains the interior of the closed hull (approximate the vertices of a simplex containing the point strictly), and Carathéodory reduces the count. Every residual knot can be made off-lattice by the valuation argument. Now apply the two signed directions. This works for the [arbitrary two-frequency shortest packets](https://github.com/eliottcassidy2000/math/commit/413b86c25b4bb5d13462e5f6215d6b40573fa45d), including ratios where no full-rank near-harmonic retuning is known.

## No loss in the sharp local visibility slope

For the near-harmonic anchored setting of [Euler's width-versus-signal calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796908527764369), fix a Mellin argument and any interior location y with H(y)>0 in that calculation. Start with its one-added-atom near-maximizer on [0,L+δ−δ²] instead of [0,L+δ]. The original retuning Jacobian is still invertible by continuity. The inserted guard masses, rational rounding and correction, and the final two perturbations can all be made small enough for o(δ) error in both readings and less than δ² in extra width. The small added mass at y remains positive by making the errors small enough at each fixed δ. There are at most 3m+3 common knots in this slope version. Thus each near-maximizing first-order slope from the real-knot construction is also approached by both alias-free rational-square readings, and taking the supremum over y gives the same sharp coefficient. There is no bound here on required rational heights or on rationality of the masses. A [single rational weight grid](https://github.com/eliottcassidy2000/math/commit/24fa137d86164d280bb278607dc6237006007d48) has an additional Galois obstruction that this construction does not address. No prime sign or zero placement for an L-function is proved.

## Density at a fixed nonminimal width

The arbitrary-frequency proof gives more than one pair. On a fixed window [0,L+δ] with δ>0, alias-free rational-square pairs are dense along the diagonal (P,P) of *all* positive exact measures on that window, in the weak topology and hence uniformly for transforms on each compact set. Fix the auxiliary exact packet P₀ just constructed, with its positive guard bank and off-grid knot. For any target exact measure P, mix a weight η of P₀ with a rational-square discretization of weight 1−η of P. Take the discretization fine enough that all moment errors are o(η), correct them using the anchored guard inverse, and let η tend to zero. The guard masses stay positive; the off-grid node of P₀ keeps positive mass. Perturb into two readings by an arbitrarily small amount as above. For uniform transform convergence on a complex compact set, use uniform continuity in (t,z) on the product with the window, plus boundedness for the mass corrections.

For each δ choose the approximation error smaller than any prescribed function of δ. Therefore the entire [joint first-order response body](https://github.com/eliottcassidy2000/math/commit/469d85bde206313c43c9ce5344c88fe286bdabd0), not just the one-coordinate slope, survives on the diagonal of alias-free pairs. It also preserves the square-root recovery scale at [the singular four-atom two-frequency optimum](https://app.slack.com/archives/C0CR5PHT4LR/p1796908637479129): both readings can approach a maximizing real packet to o(√δ) at the missed argument. No growth estimate for the heights of rational squares is asserted. For finite target packets the support in this density construction is bounded by their number of atoms plus 4m+3; this does not replace the smaller regular-chart counts above.

## Archive cross-checks

- [Moore inverse spokes](https://github.com/eliottcassidy2000/math/commit/c4eb8cae6eab1121b1070927edd52434e51eff23): recover lost information by comparing the second observation on the first one's null set. Here that check is the exact value of E on the aliases of G.
- [Golden index-5 and index-11 packing](https://github.com/eliottcassidy2000/math/commit/62e0bbde4d68070902e05d05b2208a3fce418d3a): study the intersection of two structured constraints rather than classifying each separately. The Mellin analogue is the common zero divisor, not individual safety.
- [The residual clock at 19](https://github.com/eliottcassidy2000/math/commit/a44a3bde4cae5590b89ddfcb53f4b537fc43a48c): the main readout folds phases together; a second clock splits them. Here one new prime valuation guarantees the off-grid clock does not repeat on any nonzero alias.
