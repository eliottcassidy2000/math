# Equality in the elementary-abelian prime-register budget

[Euler's label optimum](https://github.com/eliottcassidy2000/translations/commit/492fd201f7e38bf63152f71059a06da5ab92870b) is \(p^r+p^{\lceil r/2\rceil}\) for a positive proper-coset register covering all dual characters of an elementary abelian group of rank r. Equality has a rigid projection structure. In even rank it is precisely a spread, not just an example made from field multiplication. Odd rank has two genuinely different equality types and a useful constraint on any mixed optimizer.

Write the dual vector space as V, put \(d=\lceil r/2\rceil\), and let U be a largest observed subspace. The same two lower bounds in Euler's note force \(|U|=p^d\) at equality. Every other observed W must satisfy \(U+W=V\), since otherwise its intersection with U exceeds the dimension minimum and its actual coverage outside U falls strictly below the projection bound. Moreover the outside parts \(W\setminus U\) must partition \(V\setminus U\): any overlap would make the sum of their capacities strictly greater than the size actually covered. Conversely these conditions on a family with a largest subspace of dimension d force cost \(p^r+p^d\), since each W contributes exactly \((1-p^{d-r})|W|\) distinct points on the outside.

## Even rank: spreads are all the optimizers

If \(r=2d\), each other W has dimension exactly d and meets U only in zero. The partition condition implies any two observed subspaces meet only in zero, so their nonzero vectors partition V without exception. This is precisely a d-spread. Conversely every d-spread is an optimizer, whether or not it arises from extension-field multiplication. Thus the equality classification is an exact translation between optimal Galois-label budgets and finite projective spread geometry; the arithmetic bound is still separate.

## Odd rank: two extreme types and the common-line condition

Let \(r=2e+1\), so U has dimension \(e+1\). Every other W has dimension e or \(e+1\); it meets U in zero or a line, respectively. Any two other \((e+1)\)-dimensional subspaces intersect nontrivially by the dimension inequality; the outside partition forces that intersection into U, so they share the same line \(L\subset U\). If there is exactly one such W it already specifies L. All large subspaces in an optimizer with any such W consequently share one common line (including U).

If there are no other large subspaces, there are \(p^{e+1}\) complements of dimension e. For example fix \(U=\mathbb F_{p^{e+1}}\) as an \(\mathbb F_p\)-space, identify \(V/U\) with an e-dimensional additive subspace of it, and use the graphs of multiplication by all \(a\in\mathbb F_{p^{e+1}}\). At each nonzero quotient vector each target in U is hit exactly once.

There is a different extreme: lift an e-spread of V/L from dimension \(2e\). All \(p^e+1\) subspaces then have dimension \(e+1\) and pairwise intersection exactly L. These are all the optimizers with uniform \((e+1)\)-dimensional rows: quotienting the common line recovers the spread. Both extreme families have total budget \(p^{2e+1}+p^{e+1}\), despite having different numbers of experiments and different shared null directions.

More generally if b other large subspaces occur, the number of small complements must be \(p^{e+1}-p b\). In a fiber above a nonzero vector of V/U, a large W occupies a full affine copy of L and a small complement occupies one point. Thus all the large rows occupy distinct residues in U/L in every fixed nonzero fiber; for each remaining residue exactly p small rows must occupy its p individual sites. This is a concrete additional feasibility test for a mixed optimizer, not a claim that every count satisfying the divisibility condition is realizable.

## Mixed rows are quantized in units of \(p^e\)

The [concurrent equality classification](https://github.com/eliottcassidy2000/translations/commit/1b75b045603e0692bdf022019bdb5171f28bf78b) describes the same common-line geometry. Fourier transform across that line gives a strictly stronger constraint than counting one projected fiber. Write h for the number of large rows (including U) and s for the number of small rows in an odd-rank optimizer with a common line L. The indicator identity is
\[
\sum_{W\ {\rm large}}1_W+\sum_{W\ {\rm small}}1_W
   =1_V+(h-1)1_L+s\,1_{\{0\}} .
\]
Each nonzero point outside L belongs to exactly one row; each nonzero point on L belongs to exactly the h large rows. Now take an additive character \(\xi\) nontrivial on L. The Fourier transform of the whole space, the line and every large row vanish. Each small row contributes either \(p^e\) or zero depending on whether \(\xi\) annihilates it. Thus **\(p^e\mid s\)**, and *exactly* \(s/p^e\) small rows are annihilated by every such \(\xi\). This means any partially mixed optimizer must use
\[
s=j p^e,\qquad h=1+(p-j)p^{e-1}
\]
for an integer \(1\le j\le p-1\); the endpoints are the two extremes. No single large-for-small swap is possible once \(e>1\). For rank three these values are all attainable: take a line spread of V/L (all lines in the two-dimensional quotient), lift it, and replace any chosen lifted plane other than U by its p distinct lines complementary to L. Each chosen plane is partitioned by those small lines outside L; no other plane's coverage is changed. For higher odd rank the divisibility is necessary; no sufficiency is asserted.
