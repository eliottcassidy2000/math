# Exact affine-line parity and the eight-read F32 direction syndrome

[Euler's radial F32 construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/de57be3a773083078cf7a0e19ce4ab07ec8c81ce/research/euler-project11-tame-radial-line-packing.md) exposes even intersection with each affine line as necessary for degree 30. Here are two exact refinements. In characteristic two the entire affine-line parity condition has a simple digit criterion. And **inside the degree-31 invariant space over F32, degree ≤30 is equivalent to eight named direction tests through a single point**. That count is sharp for unrestricted invariant binary functions. This does not produce a degree-30 retraction.

## All affine lines, with no degree assumption

Put q=2^g, L=q−1, and write the reduced bivariate polynomial as ∑ c_(a,b) X^aY^b with 0≤a,b≤L. It sums to zero on every affine K-line if and only if

    c_(a,b)=0 whenever (a bitwise-OR b)=L.

To prove it, substitute X=A t+B, Y=C t+D and sum over t∈K. The only surviving t powers are L and 2L (the constant sum is zero). In characteristic two, choosing exponents i,j on t from the two binomial expansions is allowed precisely when the bits of i are among the bits of a, and likewise j in b; this follows by expanding the product over set bits via Frobenius. An expansion with i+j=L must have complementary bits, because the target has every binary bit 1 and no carry can begin at the least significant bit or thereafter. Such a choice exists exactly when a OR b=L. The 2L contribution requires a=b=L and is already in that set. Each surviving coefficient appears alongside the parameter monomial A^i B^(a−i) C^j D^(b−j). That tuple uniquely determines a,b,i,j, and every parameter exponent is <q. There is therefore no cancellation in the reduced polynomial in the four line parameters. Degenerate directions A=C=0 sum to zero automatically, so checking all true lines is equivalent to vanishing on the entire parameter grid. This proves the digit criterion.

In particular degree L and line parity together imply degree ≤L−1: whenever a+b=L the bits are complementary and a OR b=L. Conversely degree ≤L−1 implies line parity as usual. Without the degree cap the converse is false, for example X^(L−1)Y^(L−1) when q≥4. This is a named carry test, not a bound from marginal coordinate degrees.

## The directional syndrome at degree L

If the total degree is at most L, the line sum in direction (A,C) is simply the value of the homogeneous degree-L part at (A,C). It does not depend on the intercept, and it is unchanged by scaling a nonzero direction by any element of K×. Thus use `(1,z)` for the finite directions and `(0,1)` for infinity. For binary-valued simultaneous-Frobenius-invariant functions, these direction sums are binary and constant on direction orbits.

In fact the allowed syndromes are *all* such orbit-constant vectors with zero sum over the projective line. For any invariant binary function h(z) on K, take its unique reduced polynomial h=∑ a_j z^j and homogenize to ∑ a_j X^(L−j)Y^j. Simultaneous squaring permutes those reduced pairs by binary rotation (the two end monomials remain fixed). The coefficients are fixed accordingly; the homogenization is also binary-valued: on X≠0 it is h(Y/X), and on X=0 it is a_L Y^L with a_L∈F₂. Its finite directions are h(z) and its value at infinity is a_L. The sum of the finite h(z) is exactly a_L, by the same monomial sum rule. This both proves the relation and constructs every syndrome satisfying it.

For odd g all Frobenius direction orbits have odd size. If there are B orbits the relation is the XOR of all B orbit reads, giving dimension B−1. At q=32 the three fixed directions and six nonfixed orbits give B=9. Any eight named orbits suffice, and fewer cannot suffice on the unrestricted invariant binary space because this syndrome map is onto the even subspace. The number eight concerns **directions**, not sampled states or claimed independent constraints on the special set of retractions. For a full point register the same eight directions can be checked for F,G and FG to check the four fiber indicators as well.

This reduces the remaining F32 issue to finding a degree-31 invariant retraction whose three direction syndromes vanish, while explaining precisely why affine-line evenness by itself does not impose a degree bound on an arbitrary function. Neither statement implies an integral descent construction.
