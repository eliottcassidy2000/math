# Erdős #41: the signed packing cap cannot survive small coefficient noise

**Finite quantitative obstruction, not a solution.** On [Conjectures.io](https://conjectures.io/problems/erdos41-erdos-41), Erdős #41 asks whether every infinite \(B_3\) set has \(\liminf A(X)/X^{1/3}=0\). If a set has positive lower critical density, an arbitrarily small uniform random tilt of one coefficient produces **logarithmically many signed near-collisions in expectation**, even though the untilted \(B_3\) bound is constant. A shrinking tilt of width \((\log X)^{-3+\epsilon}\) still separates the two for every \(0<\epsilon<3\). This is about averaging a single tilt across an interval, not about typical tilts or a fixed nonunit coefficient.

## Finite statement

For positive reals \(t\) write \(A(t)=|A\cap[1,t]|\). Suppose \(c t^{1/3}\le A(t)\le C t^{1/3}\) on \([t_0,X]\). Take an integer \(R\ge \max(2,(2C/c)^3)\) and let \(0<\delta\le1/2\). For a single \(\lambda\) uniformly distributed on \([1-\delta,1+\delta]\), let \(H_X(\lambda)\) count ordered, pairwise distinct triples \((a,b,z)\in(A\cap[1,X])^3\) with
\[
 |a+b-\lambda z|\le1.
\]
Set
\[
 L=\max\{8t_0/\delta,\ 2/\delta,\ 36^3 R^2/(c^3\delta^3)\}.
\]
If \(N\) is the number of full geometric blocks \((T,RT]\) with \(T=L R^j,\ j\ge0,\ RT\le X\), then
\[
 \mathbb E_\lambda H_X(\lambda)\ \ge\ \frac{c^3}{144 R^{4/3}}\, \delta^{1/3}N.
\]
For a \(B_3\) set the only extra statement is \(H_X(1)\le6\). For each integer \(s\), equality \(a+b-z=a'+b'-z'=s\) yields equality of the unordered triples \(\{a,b,z'\}=\{a',b',z\}\) with multiplicity. Since \(z\notin\{a,b\}\), we get \(z'=z\) and the two positive pairs coincide as multisets. Thus the only freedom is the order of the two positive inputs, and \(s\in\{-1,0,1\}\). The upper growth constant exists for \(B_3\) by counting unordered triples, with repetitions, in \([1,t]\).

## Proof of the lower bound

In a full block there are \(M\ge c(RT)^{1/3}-CT^{1/3}\ge(c/2)(RT)^{1/3}\) elements. Partition \((T,RT]\) into \(m=\lceil8R/\delta\rceil\le9R/\delta\) bins of equal length, at most \(\delta T/8\). The condition \(T\ge L\) gives \(M\ge2m\). By Cauchy, the number of ordered distinct pairs \((a,z)\) in a common bin is at least \(M^2/m-M\ge M^2/(2m)\). Add any \(b\in A\cap[1,\delta T/8]\); it is distinct from the other two and there are at least \(c(\delta T/8)^{1/3}\) choices.

The center of the qualifying tilt interval is \((a+b)/z\), within \(\delta/4\) of 1. The interval has radius \(1/z\le\delta/2\), so it lies wholly in the randomization window. Its probability is exactly \(1/(\delta z)\ge1/(\delta RT)\). Multiplying the three lower bounds gives the claimed amount per block. Different blocks use disjoint ordered triples because \(z\) identifies its block. The same \(\lambda\) is used for the entire count; linearity of expectation requires no independence.

In particular, with positive lower critical density and \(\delta=(\log X)^{-3+\epsilon}\), \(L=O_{c,C,t_0,\epsilon}((\log X)^9)\) and \(N\asymp\log X\), so the average is \(\gg_{c,C,\epsilon}(\log X)^{\epsilon/3}\). Even among triples from the listed large blocks, some coefficient within the stated distance of 1 attains this large count. There is no claim that the exceptional coefficient can be chosen independently of \(X\), or that a positive fraction of the tilt window attains the mean.

## Why this is a useful test

The [critical pair-energy argument](https://github.com/eliottcassidy2000/math/commit/50b7d16cf068fcacabff8a5bf7629a1fc609a921) obtains a packing budget by putting a small mark next to a same-crown pair. The [safe Mahler contraction](https://github.com/eliottcassidy2000/math/commit/49de777) suggested keeping a deterministic margin from both ends of the perturbation interval rather than approximating each slab probability. The [profinite conditional-rate example](https://github.com/eliottcassidy2000/math/commit/f50886eb5e6d3f5348293d2f334021550959ebc7) warns that averaging a common parameter says nothing by itself about the concentration of its count. Here these mechanisms use only integer input triples, before passage to stationary sceneries. Táfula's [zero-sum results](https://arxiv.org/abs/2607.20753) concern fixed coefficient vectors and do not give stability in this non-zero-sum perturbation. Wang–Yang [construct examples](https://arxiv.org/abs/2611.01871) with positive upper critical density but zero lower critical density; the geometric-block lower bound intentionally needs the latter strengthened to a positive lower bound.

A concrete next question is whether the geometric-block contribution can concentrate on a vanishing part of the tilt window for all putative positive-liminf \(B_3\) sets. Whatever the answer, a proof of #41 cannot simply assume the integer signed cap tolerates these tilts. The exact interval-containment and pair-count substeps were replayed on 180 deterministic finite sets/windows; all 1,844 selected triples passed the integer endpoint test. The general inequality is proved above, not inferred from the replay.
