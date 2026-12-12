# Two extra sites break nested optimal Gilbreath supports

The [dyadic extinction support theorem](https://github.com/eliottcassidy2000/math/blob/5bec883f169fe727dcb70d056829ec6bbd3d0654/05-knowledge/results/hardy_gilbreath_dyadic_extinction_nested_optimal_supports_20261212.md) gives one optimal support ordering per time cutoff. It does not extend to arbitrary run length. At extinction time cutoff \(t=6\), every length \(n=8q+2\) with \(q\ge2\) has no nested optimal supports at ranks 3 and 4. In particular \(n=18,t=6\) already fails, although \(n=16,t=6\) has the nested property.

Here \(C(n,t)\) is the binary mark space for an unforced ternary zero run. Its generalized weights, the minimum numbers of sites that support a given number of independent marks all vanishing by row \(t\), are exactly
\[
 (d_0,d_1,\ldots,d_6)=(0,2q,3q,4q+1,6q,7q+1,8q+2).
\]
More is true about the optimizers: every rank-3 optimizer contains one entire parity class of residues modulo eight, while the unique rank-4 optimizer omits both residues 0 and 1. Thus no rank-3 optimum is contained in a rank-4 optimum.

## Two weighted parity rails

The first six binary Pascal columns repeat modulo eight, by Lucas, so a word in \(C(8q+2,6)\) is determined by its first eight residue bits. Residues 0 and 1 cost \(q+1\) physical sites each if used; the other six cost \(q\). Split the eight-bit word into \((u,u+v)\), with \(u\) arbitrary on four residues and \(v\in C(4,2)\). The vector \(v\) has the form \((a,b,a,b)\). Therefore the parity sum on the four even residues is zero, and so is the sum on the four odd residues. Conversely these two independent checks describe the whole dimension-six space. Each rail is consequently a four-position even-parity code with one position costing \(q+1\) and three costing \(q\).

On a single rail, any nonempty set of \(j\) residue positions supports a space of dimension \(j-1\), so its support cost at ranks \(0,1,2,3\) is \(0,2q,3q,4q+1\). The two rails have disjoint coordinate sets, so a site set supports the sum of their two dimensions. Minimizing over rank allocations gives the displayed list. At rank 3, one full rail costs \(4q+1<5q\), the cost of splitting ranks as \(2+1\). At rank 4, splitting \(2+2\) costs \(6q<6q+1\), the cost of \(3+1\); the cheapest rank-2 set on either rail uses exactly its three cheaper residues. These opposite optimizer shapes prove nonnesting. For example at \(n=18\) the optimal support sizes are \(4,6,9,12,15,18\), and at rank 3 either optimal set contains one residue class missing from the sole rank-4 optimal set.

The reduction is exact at every \(q\), not a fitted asymptotic. Using the [binary support-dimension recurrence](https://github.com/eliottcassidy2000/math/blob/cb5937cf74ffe8548d1dab1e9a118c78eeb7ccfb/05-knowledge/results/hardy_gilbreath_extinction_generalized_weights_and_support_dimension_20261212.md), exhaustive support search also found no smaller-length counterexample through \(n=17\) over all cutoffs, and located the first at \(n=18,t=6\). The two extra sites break the nested result by changing the *weighted* competition between the rails, not by changing the underlying eight-residue code. This still only concerns post-ternary unforced marks, not a claim about prime gaps.
