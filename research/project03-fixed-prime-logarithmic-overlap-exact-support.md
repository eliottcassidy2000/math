# Fixed-prime logarithmic overlap is exactly a support restriction

**Proved, for the literal marked power-series model.** The [moving-prime obstruction](https://github.com/eliottcassidy2000/math/blob/fa670c52d2f36f3f0c9d38833eb8d69e9deaf680/research/project03-infinite-marked-logarithmic-overlap-obstruction.md) forces a global integer series in both frames to be constant. At one fixed prime the infinite overlap is large, but much smaller than a generic integral jet:

    Z_p[[T]] ∩ Z_p[[log(1+T)]] = Z_p[[(1+T)^p − 1]]

inside Q_p[[T]]. More generally, a finite bank of marked directions in an arithmetic tensor of such series restricts the support to the simultaneous kernel of those directions modulo p. The bank retains the kernel as a named subspace, not merely its rank.

## One marked coordinate

Write F(T)=∑f_n T^n with f_n∈Z_p. By the binomial basis in [Amice's interpolation theorem](https://www.numdam.org/item/BSMF_1964__92__117_0/), there is a unique bounded Z_p-valued measure μ on Z_p with ∫ binom(x,n) dμ=f_n. Explicitly prescribe the answer on each binomial polynomial and extend to continuous functions by uniform Mahler expansion. Thus F(T)=∫(1+T)^x dμ coefficientwise. With L=log(1+T), write q(L)=F(e^L−1)=∑a_n L^n; the identity of polynomials in x in each degree gives n!a_n=∫x^n dμ.

If μ is supported on pZ_p, moments have valuation at least n, hence a_n is integral. Conversely suppose a_n is integral. For every fixed i≥0, as k→∞, x^(i+(p−1)p^k) converges uniformly on Z_p to x^i times the indicator of the units. On units use Euler's congruence (also valid at p=2); off units use the increasing exponent. The moments along these exponents tend to zero since v_p(n!)→∞. Every monomial therefore integrates to zero against the restriction of μ to the units. Rational polynomials are uniformly dense by the same binomial basis, so that restriction is zero. This argument uses boundedness of the measure; cancellation between finitely many moments does not replace support.

Now push the measure on pZ_p through x↦x/p. The resulting arbitrary integral measure has transform H(W) where W=(1+T)^p−1. Its transform before division is H((1+T)^p−1). This proves both directions, including p=2, without identifying a mere equality of ranks with equality of marked lattices.

Two consequences:

* If the first nonconstant grade is j, the leading coefficient is exactly constrained to p^j Z_p, in either coordinate, and every value in that ideal is attained by a scalar multiple of W^j. The reduction in the T frame consists exactly of series in T^p.
* For a nonconstant F, let r be the smallest valuation of a nonzero point in the support of μ (remove the point 0 when taking the minimum). The logarithmic series has exact radius p^(r−1/(p−1)). Indeed the minimum support valuation gives v_p(n!a_n)≥rn. After scaling the measure by x↦x/p^r, its unit restriction is nonzero. Some monomial has nonzero integral there, so the same sequence of Euler exponents gives scaled moments tending to a nonzero limit. This proves liminf v_p(n!a_n)/n=r. Apply Legendre's formula. The radius statement does not assert convergence at the boundary.

## Several marked directions

For integral F in d ordinary variables use the tensor product of binomial bases (apply one-variable Mahler expansion successively, or first to finite sums of products of continuous functions). The measure μ is on Z_p^d. A marked row ℓ:Z_p^d→Z_p, primitive over Z_p, can be completed to an invertible linear chart. In that chart impose integrality in L_1 for the first coordinate and in the ordinary T coordinates for the rest. The observations in the new coordinates are ∫ℓ(x)^n/n! times each product of binomial polynomials in the remaining coordinates. Multiplying the Euler-exponent test by any such product shows that the restriction to ℓ(x) a unit annihilates all products of polynomials, hence is zero. Conversely support in ℓ(x)∈pZ_p makes all these mixed coefficients integral. The choice of completion does not change this predicate.

For any finite bank the support is therefore exactly required to lie in K={x: every ℓ(x)≡0 mod p}. If the residue rows have rank r, K has index p^r, and changing to an adapted Z_p basis makes the overlap a power-series ring with the p-power coordinate [(1+T_i)^p−1] in exactly r slots and unchanged T_i in the others. The marked ring in the original frame depends on the actual residue row space. For instance the two rank-one rows x_1 and x_2 fail on opposite single-coordinate monomials. The two primitive rows x_1+x_2 and x_1−x_2 have identical restriction at p=2, but together at odd p force both coordinates into pZ_p. This is a tensor version of the older [marked Frobenius warning](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/README.md): a count does not specify which directions survive. Here it is an exact support test, not a Frobenius descent map.

## Finite check and boundary

At depth N in the original global integer overlap, the projection onto the first nonconstant grade a_1 is exactly R Z where R=∏_{p≤N}p. The cited first-exposure argument gives the lower divisibility. For the reverse inclusion take F(T)=(1+T)^R−1: its logarithmic coefficient in grade n≤N is R^n/n!, an integer, because primes of n! all divide R and v_p(n!)≤n. This is a projection statement, not an exact assertion about the least sup norm of all coefficients. For example at N=4 the two-term logarithmic witness 6L+6L² has ordinary coefficients 6,3,−4,4, so the radical lower bound for a_1 can hold without a single-term witness.

None of these calculations supply arithmetic-prime Frobenius transport or an absolute shtuka. They identify the complete fixed-place limit of this two-frame model and distinguish it from its global constant-only overlap.
