# Arbitrarily late recovery of an unmarked square-grid shear

This extends [Littlewood's 24-phase 5/7 comparison](https://github.com/eliottcassidy2000/math/blob/13e8100f3896a42dd6a84d19e42f075fcb43625b/research/littlewood-riesel-grid-torus-marked-shear-and-sixth-walk.md). The first distinguishing walk length six is not an accidental small-order event: it is the first member of an infinite family whose indistinguishable prefix has length one quarter of the entire graph. All graphs below are Cay(Z/n,{±1,±q}) with q a unit, q≠±1. The deck group is always the same C_n at fixed n.

## Infinite sharp one-quarter family

Let n=4m with m≡2 mod 4, m≥6. Take q=m−1 and q'=3m−1 (equivalently m+1 after negating). They are units, both self-inverse because m²≡2m mod 4m, and lie in distinct classes under sign and inversion. In the natural torus frame they give inequivalent normalized lane slopes.

A length L closed walk lifts to a square-grid walk of displacement (a,b) with |a|+|b|≤L and

    a−b+c m b≡0 mod 4m,

where c=1 or 3. For L<m this forces a=b and then b≡0 mod4. Hence every displacement contributing to a return, with its exact walk multiplicity, is the same for both graphs. At L=m the only new possible displacements satisfy a−b=±m. Those with a−b=m are (m−r,−r), 0≤r≤m, where r≡c⁻¹ mod4. Such a shortest path has binom(m,r) orders, and the negative displacement contributes equally. Set S_j=Σ_(r≡j mod4) binom(m,r). The exact difference of the first unequal return moments is

    W_m(q)−W_m(q') = 2(S_1−S_3)
                    = 2 Im((1+i)^m)
                    = 2^(m/2+1) sin(mπ/4).

The last is never zero under m≡2 mod4. This proves the first distinguishing length is exactly n/4, not just at most n/4. At n=24, m=6, it gives −16, the difference 424−440. At n=40, m=10, it gives +64; the sign alternates. The first unequal moment can therefore grow linearly even though the shears differ by only two in their positive representative.

## Larger banks with a delayed simultaneous distinction

For general D≥3, m a multiple of 2D, n=Dm, take q_c=cm−1 for c∈(Z/D)×. Below L=m the return displacements are identical for every c: a=b and D|b. Because m²≡0 mod n, inversion sends q_c to −cm−1, so the sign/inverse classes are exactly c up to sign. At L=m the new displacements give 2S_(c⁻¹), the binomial residue sum modulo D, on top of a common contribution. These residue sums are strictly decreasing with the circular distance from 0, so all φ(D)/2 classes become distinguishable in this single moment.

Here is a short proof of the strict monotonicity. Pair the m fair binomial steps, center at m/2 (which is 0 mod D), and interpret the coefficients as the m/2-step lazy symmetric cycle-walk distribution with stencil [1,2,1]. It starts at a point mass. The differences between successive radial masses are nonnegative, and on the interior evolve by the same nonnegative stencil. At the two radial boundaries the missing reflected difference is zero or the negative of the adjacent one, so the end coefficient is at least 1. Starting from the first strictly positive difference, every other radial difference becomes positive after at most floor(D/2)−1 steps and then stays positive. Since m/2≥D, strict decrease holds throughout. This gives φ(D)/2 classes with a common initial walk profile of length n/D−1 and a single exact distinguishing moment at n/D. The special D=4, m≡2 mod4 case above is different because inversion no longer merges c and −c; the binomial center instead splits them.

## Full spectral recovery for every prime-power order

A separate general theorem: for n=p^k, the complete return sequence of any two unit-shear graphs agrees iff their shear classes agree up to sign and inversion. This concerns this restricted circulant family, not all graphs cospectral with them.

Use ζ primitive of order n. A frequency j eigenvalue is ζ^j+ζ^(-j)+ζ^(qj)+ζ^(-qj). Equality of all moments implies equality of spectra, since the power sums determine the monic characteristic polynomial. In particular frequency 1 of the first graph must occur at some frequency j of the second.

For p odd, k=1, a relation among the two four-root sums has polynomial of degree <p divisible by 1+x+...+x^(p−1). Its coefficients must all agree and their sum is zero, so the four-root multisets agree. For k≥2, coefficients of a vanishing polynomial of degree <n are constant on each residue class modulo n/p, since Φ_n(x)=1+x^(n/p)+...+x^((p−1)n/p). A nonzero block with positive coefficients requires p positive entries. The relation is invariant under negation of exponents and every positive entry belongs to the first unit-frequency sum, so its residue class is nonzero and its negative class is distinct. It would require 2p>4 positive entries, a contradiction. Thus the root multisets agree, implying j a unit and q' one of ±q,±q⁻¹.

For p=2, use the basis 1,ζ,...,ζ^(n/2−1) and the rule ζ^(i+n/2)=−ζ^i. Except for the unique sign class q=n/2±1, the frequency-one sum has four distinct odd basis positions with coefficients ±1 (n≥8). No even frequency can match it. A matching odd frequency has exactly the same signed basis positions, which uniquely recover the original exponent in [0,n), so the two root multisets agree again. In the exceptional class every odd-frequency eigenvalue vanishes, and every even-frequency eigenvalue lies in the even basis span. Such a graph cannot be cospectral with a nonexceptional one, whose primitive eigenvalue lies nontrivially in the odd span. The tiny orders with no admissible shears are vacuous. This proves prime-power spectral rigidity. It is consistent with [the prime-order circulant spectrum literature](https://doi.org/10.1016/S0012-365X(01)00198-4) while retaining the explicit unit-shear equivalence for all prime powers.

## Archive mechanisms and scope

The finite read here is an exact displacement-lattice filter, not a knot invariant independent of the ambient frame. It combines the [prime-circulant nonlinear necklace dictionary](../05-knowledge/results/circulant_boolean_degree_20261020/BOOLEAN_DEGREE_BOUNDARY.md), [Mersenne rainbow marked affine actions](tournament-odd-mersenne-rainbow-affine-orbits-and-centers.md), and [Vitali atom](../07-reflections/the-vitali-atom.md) intuition of preserving a complete small-scale observation while delaying a coarse difference. The binomial proof is independent of those analogies. No Riesel covering, Moore graph or Chan–Pak theorem follows.
