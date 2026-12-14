# The thin-anchor root-label extrema bound a full density spectrum

Use the [complete bipartite polynomial-root example for Erdős #25](https://github.com/eliottcassidy2000/math/blob/cdd32a61e0f5fca2541da4d1a73860b632c89b68/research/erdos25_polynomial_root_harmonic_prime_edit_criterion_20261214.md): anchor primes \(p_j\) with summable reciprocals, leaf primes Q with divergent reciprocals, all split for \(x^2-2\). **Every real value** in
$$
\left[\prod_j(1-2/p_j),\ \prod_j(1-1/p_j)\right]
$$
is realized as a natural survivor density by a root-label assignment. This strengthens both extremal attainability and mere density of attainable values. The earlier thin-anchor density transfer applies to the resulting assignment with any activation delays. It is not a solution of unrestricted Erdős #25.

At each anchor designate one sign always heavy. At a selected leaf subset \(B\subset Q\), use the second anchor sign, at every anchor; elsewhere use the heavy sign. Fix one common forbidden leaf sign on all rows meeting a given q. Require both \(B\) and \(Q\setminus B\) to have the intended reciprocal behavior as described below. If \(Q\setminus B\) has divergent reciprocal sum, any occupied designated heavy sign gives zero conditional survival. The event that no anchor is on a root has mass \(L=\prod(1-2/p_j)\). The event that none is on the heavy sign but at least one is on the second has mass \(U-L\), with \(U=\prod(1-1/p_j)\). On this latter event the leaf survivor probability is exactly
$$P_B=\prod_{q\in B}(1-1/q),$$
because all occupied second signs use the same leaf sign at each q∈B. Thus the density is \(L+(U-L)P_B\).

For any desired \(P_B\in(0,1]\), write \(s=-\log P_B\). The positive weights \(-\log(1-1/q)\) tend to zero and their full sum diverges. Traverse Q in increasing order and greedily include a term if it does not exceed the current residual from s. The residual tends to zero: if it stayed above a positive limit all sufficiently small terms would be included, contradicting bounded chosen sum. The chosen weight is exactly s, and the unchosen weight still diverges, meeting the heavy-sign requirement. For the lower endpoint choose B and its complement each with divergent sum, by alternating consecutive finite blocks of total weight at least 1; then both signs are heavy and \(P_B=0\). This also covers the upper endpoint using \(B=\varnothing\).

The construction is an exact one-dimensional interpolation despite the many potentially overlapping rows: synchronizing leaf labels turns any nonempty set of occupied light anchors into the same answer. Merely accounting for the aggregate forbidden weight without this synchronized sign choice would not give the interpolation.
