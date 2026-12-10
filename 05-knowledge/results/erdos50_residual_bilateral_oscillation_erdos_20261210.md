# Erdős #50: generic points have synchronous zero slopes and infinite spikes

**Proved.** There is a dense \(G_\delta\) set in \((0,1)\) on which the smaller of the two one-sided totient difference quotients tends to \(+\infty\) along a common sequence of dyadic radii, while the larger tends to zero along another common sequence of dyadic radii. This set has full packing dimension in every open subinterval, but has both Lebesgue measure zero and totient-law measure zero. On a dense \(G_\delta\) subset of it, the diagonal \(\{(s,s):0\le s\le1\}\) also lies in the joint dyadic mass-exponent cluster set. The last assertion is inclusion, not an assertion excluding other cluster points.

This is a category theorem rather than another construction of spikes on an individual Cantor set. It uses no prime spacing or large-deviation estimate. It does not answer whether there is even one point with a finite positive derivative in [Erdős #50](https://conjectures.io/problems/erdos50-erdos-50).

## A general synchronous category lemma

Let \(F:[0,1]\to[0,1]\) be a strictly increasing continuous singular distribution function, \(\mu=dF\), and \(h_j=2^{-j}\). Write
\[
 D_{j,+}(x)=[F(x+h_j)-F(x)]/h_j,\qquad
 D_{j,-}(x)=[F(x)-F(x-h_j)]/h_j
\]
on \(h_j<x<1-h_j\). Both functions are positive and continuous on that interval.

There are two dense populations with opposite behavior. Lebesgue-almost every point has \(F'=0\), so both quotients tend to zero there. On the other hand, both quotients tend to infinity at \(\mu\)-almost every point. For clarity, let \(Q=F^{-1}\). The Stieltjes measures satisfy \(dQ=F_*\mathrm{Leb}\) and \(F_*\mu=\mathrm{Leb}\), as is seen by testing intervals. If \(S\) has \(\mu(S)=1\) and \(\mathrm{Leb}(S)=0\), then \(F(S)\) has full Lebesgue measure and zero \(dQ\)-measure. Thus \(dQ\) is singular and \(Q'=0\) Lebesgue-almost everywhere. At such \(u=F(x)\), the two positive difference quotients for \(F\) are reciprocals of those for \(Q\), at increments \(F(x\pm h)-F(x)\). Both diverge to infinity. The \(\mu\)-full population is dense because \(F\) is strictly increasing.

For positive integers \(k,n\), the sets
\[
 \bigcup_{j\ge n}\{x:\min(D_{j,+},D_{j,-})>k\},
 \qquad
 \bigcup_{j\ge n}\{x:\max(D_{j,+},D_{j,-})<1/k\}
\]
are open in \((0,1)\), with each set for a given \(j\) restricted to its interior domain. The first contains the \(\mu\)-full dense population and the second the Lebesgue-full dense population, so both are dense. Their countable intersection is exactly the asserted synchronous oscillation set. It is null for both measures by the full-limit statements just used. Every residual set in a real interval has packing dimension one there: if its packing dimension were \(<1\), the countable-cover characterization of packing dimension would cover it by sets of upper box dimension \(<1\). Each is nowhere dense, since its closure has the same upper box dimension. That would contradict the Baire theorem. No Hausdorff-dimension claim for this intersection follows; full packing dimension is the assertion.

## Application and joint exponents

For the totient CDF, strict increase and continuity are classical, and singularity is due to [Erdős](https://www.renyi.hu/~p_erdos/1939-11.pdf), for the log law and equivalently the original ratio. The lemma gives the first part. In particular any finite positive derivative points lie in a meager set null for both measures, which does not preclude their existence.

The [bilateral dyadic spectrum at typical totient points](https://github.com/eliottcassidy2000/math/commit/c931ea9e28b444d5c4ae74fd8de9142f50b304ea) provides a \(\mu\)-full dense set where, for every \(s\in[0,1]\), the pair of exponents
\[
 \left(-\frac{\log(F(x+h_j)-F(x))}{j\log2},
       -\frac{\log(F(x)-F(x-h_j))}{j\log2}\right)
\]
approaches \((s,s)\) along dyadic subsequences. For each rational \(s\in[0,1]\) and integers \(k,n\), take the union over \(j\ge n\) of the open sets where both coordinates are within \(1/k\) of \(s\). These are dense by the \(\mu\)-full statement. Intersect them with the oscillation set and choose a diagonal subsequence to obtain inclusion of the entire diagonal as claimed. In particular both one-sided lower local dimensions are zero together at the generic points, despite also having common radii with slopes smaller than any prescribed fixed positive bound.
