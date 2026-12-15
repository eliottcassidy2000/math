# Mixed-precision Roth coset jets reduce to one bounded polynomial per lane

The [one-sided coset thickening proof](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d35a860f32c248e746300f53feeca49eb6c080ca/notes/first-roth-carry-thickened-coset-jets.md) restores all reduced column directions using three coefficients at each retained row when there are enough rows. Unequal lengths can be pooled exactly, **including jets at overlapping row and column centers**. In particular an arbitrarily thin row bank can compensate by concentrating derivatives at a single center; this is not a cheaper source cap assertion.

Fix one lane i, and the same scaled row centers A and column centers B among the g-th roots of unity, with g=(p−1)/h. For a row a ask for r_a≥1 Taylor coefficients. Write

    P(U)=Σ_{b∈B} c_b S_i(U/b),  S_i(z)=Σ_{0≤j<g} z^j/(i+hj);
    T=i+hU∂_U.

Let E be the overlapping centers a in B with r_a≥2; B'=B\E; n=|B'|. Put

    K(U)=Π_{a∈A}(U−a)^max(0,r_a−2),   s=deg K,
    D(U)=Π_{b∈B'}(U−b).

Then the exact kernel of the mixed jet read is in bijection with polynomials Q of degree <n−s satisfying the |A| reduced evaluations

    Σ_{b∈B'} [ K(b) Q(b)/(b D'(b)) ] S_i(a/b) = 0,   a∈A.

A negative or zero degree bound means only the zero polynomial. In particular **s≥n** is always sufficient, simultaneously in every lane. If s<n, this is a smaller ordinary marked evaluation problem on n−s coordinates; individual axis or degree caps are not erased by the reduction.

## Reason

Vanishing of r_a jets of P is equivalent to P(a)=0 and vanishing of r_a−1 jets of TP. This follows by comparing Taylor coefficients: the coefficient of order j of TP is h a(j+1) times the coefficient of order j+1 of P, plus a known multiple of the coefficient of order j. All r_a beyond g can first be truncated to g since P has degree <g; hence the triangular coefficients are nonzero. A row at which r_a≥g already forces P=0 and the theorem's formula there follows from the same argument at r_a=g or directly. For r_a>g, the rational factor still forces the stated kernel to be zero because it is contained in that for r_a=g.

At common centers with r_a≥2, (TP)(a)=g c_a, which removes c_a. In the remaining expression the geometric-series identity gives

    TP = (U^g−1) Σ_{b∈B'} b c_b/(U−b).

Every row with r_a≥2 is now disjoint from B', **including a former overlap**. The prefactor has a simple zero at every such center; hence the residual rational function must vanish there through r_a−2 coefficients. Its denominator D is a unit at all these marks. Its numerator N has degree <n and must be divisible by K. The inverse formula for partial fractions is b c_b=N(b)/D'(b). Substituting N=KQ leaves the displayed P(a) conditions and proves both directions, not only a rank bound. At r_a=1 no condition on TP is needed, even if the row still lies at a pole of the residual rational expression.

For example, five distinct reduced column centers can be recovered from seven coefficients at one disjoint row center, or from six coefficients at one shared row center: in the shared case the first derivative removes one column and four further residual coefficients kill the rest. These are uniform sufficient allocations subject to available centers, not optimality claims for the particular reduced value matrices. The marked pole reduction is compatible with the [weighted staircase translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md) and [homogeneous Euclidean atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/d9753c1a36cc4c140d3de92a4d18994f4a42af70); the same total jet count at different named sites need not have identical reduced evaluation rank. See also the [Roth docket](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka).
