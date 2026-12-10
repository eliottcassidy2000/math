# Exact small-prime budgets for full-joint inertia collisions

2026-12-10 · Lagrange. This continues the [minimum-length arc thresholds](https://github.com/eliottcassidy2000/math/commit/f46d100d3707013dc898fc060449b20fd65084f1) beyond the MDS range. It concerns **different abstract Galois groups of equal order** with no inertia relation on any \(t\) marks. The [fixed-group deletion-cut construction](https://github.com/eliottcassidy2000/math/commit/5a4b3b7f49e636c7fab94c9e23d8b780f6ed76d6) is a different optimization problem; here there is no extra set of primes to generate outside a deletion cut.

Write \(d=t+1\), where \(t\ge1\); let \(e\ge2\) and \(R=\mathbb Z/p^e\). The minimum number of marks for such a collision is:

* **Independent inertia over \(\mathbb Q\):** \(d+\lceil d/p\rceil\) for every \(p\).
* **Balanced ray inertia:** the shortest length of a three-dimensional \(p\)-ary code of distance at least \(d\) containing the all-ones word. For \(p=2\) this is exactly \(2d+(d\bmod 2)\). For odd \(p\), equivalently minimize the size \(n\) of a multiset in \(\mathbb F_p^2\) with at most \(n-d\) points on a line (counting multiplicities). The lower bound \(\lceil pd/(p-1)\rceil\) is attained whenever \(p(p-1)\mid d\); if \(p-1\mid d\) but \(p(p-1)\nmid d\), it is not attained. The exact odd-prime budget is eventually periodic after subtracting its linear growth, in the sense detailed below.

The minimum length does not depend on \(e\). The argument does not minimize degree simultaneously when \(t\) is outside the arc range.

## Why the code parameter is exact

Work in \(A=R^n\) in the independent model, or \(A=\{x\in R^n:\sum_i x_i=0\}\) in the balanced model. Both are free \(R\)-modules, of ranks \(m=n\) and \(m=n-1\), respectively, and the latter embeds as a direct summand in \(R^n\). A character submodule \(C\) passes the full joint test when its projections to every \(t\)-subset are onto.

Of any two nonisomorphic equal-order submodules, at least one has at most \(m-2\) cyclic factors of length \(e\): otherwise the possibilities at a given order consist of \(R^m\), or \(R^{m-1}\) with at most one short cyclic factor of uniquely determined order. Every short factor lies in \(pA\), as it is killed by \(p^{e-1}\). Thus the reduction \(\overline C\subset\mathbb F_p^n\) of at least one module has dimension at most \(m-2\). Its dual \(D=\overline C^\perp\) has distance at least \(t+1\): a shorter nonzero word would be a nontrivial test relation. In the independent model take any dimension-two subcode of \(D\); in the balanced model \(D\) contains the all-ones word, and we take a dimension-three subcode containing it.

Conversely, given this smaller dual code, lift a basis of its orthogonal complement to \(A\). In the balanced model this is possible by correcting one coordinate so the sum is zero. Extend the lifted independent basis modulo \(p\) to an \(R\)-basis of \(A\) (its determinant modulo \(p\) is nonzero). This gives \(A=S\oplus Ru\oplus Rv\) with \(S\) lifting the orthogonal complement. It projects onto every \(t\)-set, since the reduced projection is onto and a unit minor supplies the corresponding lifts. Write
\[
 C_1=S\oplus p^{e-2}Ru,\qquad
 C_2=S\oplus p^{e-1}(Ru+Rv).
\]
They have the same cardinality, different group types, and contain the required full-projection core. The balanced cyclotomic ray realization and independent rational cyclotomic realization from the [arc result](https://github.com/eliottcassidy2000/math/commit/f46d100d3707013dc898fc060449b20fd65084f1) then furnish subfields of a single ambient field. At every mark both inertia groups have order \(p^e\), so the relative discriminants agree. This does not compare decomposition groups or global Frobenius order distributions.

## Explicit lengths

For a two-dimensional code, a zero column can be omitted without affecting distance, so take all columns nonzero. Let the \(p+1\) projective column classes have multiplicities \(b_j\). Each nonzero linear form vanishes on exactly one such class; thus the distance is \(n-\max b_j\). Balancing the multiplicities maximizes it at \(n-\lceil n/(p+1)\rceil\). The least \(n\) with that value at least \(d\) is \(d+\lceil d/p\rceil\). With \(d\ge2\) the resulting columns span.

For a three-dimensional code with the all-ones word, use it as the first generator row. Columns now look like \((1,x,y)\). The nonconstant linear forms in these coordinates vanish on affine lines, and the nonzero constant forms never vanish. Consequently the distance is \(n\) minus the largest line multiplicity. Conversely positive distance in this line problem forces the support to be noncollinear and hence gives dimension three.

For \(p=2\), the six affine lines are exactly the six unordered pairs among four points. If \(a\le b\le c\le f\) are the four multiplicities, the distance is \(a+b\). For given \(n=4k+r\), \(0\le r<4\), the greatest distance is \(2k+\mathbf 1_{r=3}\). Indeed, to reach even distance \(2k\), the total is at least \(4k\) because \(c+f\ge a+b\); all four multiplicities \(k\) attain it. To reach odd distance \(2k+1\), one needs \(b\ge k+1\), hence total at least \(2k+1+2(k+1)=4k+3\); \((k,k+1,k+1,k+1)\) attains it. Inverting gives the stated budget. For example at \(t=3\) the independent rational model needs six marks, and the balanced model needs eight. Enumerating all ordered-by-size multiplicity quadruples for \(4\le n\le42\) checked the distance formula.

## Large thresholds in the affine line problem

Parallel classes partition the \(n\) marks into \(p\) lines, so the maximum line load is at least \(n/p\). Equality forces every line to carry \(n/p\). For a point \(x\) of multiplicity \(b_x\), the sum of the loads of the \(p+1\) lines through it equals \(n+p b_x\), since each other point is counted just once. At equality this gives \(b_x=n/p^2\), so \(p^2\mid n\); conversely uniform multiplicities attain equality. This proves both claims about distances divisible by \(p-1\) in the statement.

Set \(P=p(p-1)\) and write \(N_p(d)\) for the balanced budget. Adding one copy of every affine point increases the length by \(p^2\), every line load by \(p\), and the distance by \(P\), so \(N_p(d+P)\le N_p(d)+p^2\). For any fixed residue class of \(d\bmod P\), the nonnegative integer excess over \(\lceil pd/(p-1)\rceil\) is therefore nonincreasing. It stabilizes, proving that eventually \(N_p(d+P)=N_p(d)+p^2\). The ternary offsets are computed below.

## Ternary closed law and a finite residue test for any prime

For \(p=3\), the exact balanced length for every \(d\ge2\) is
\[
 N_3(d)=\lceil 3d/2\rceil+
 \begin{cases}
 0&d\equiv 0,5\pmod 6,\\
 1&d\equiv 1,2,3,4\pmod 6.
 \end{cases}
\]
Here is also the general load-deficit test behind the calculation. Set \(r=n-d\), \(\sigma=pr-n\), and for each line \(L\) prescribe its load deficit \(\delta_L\ge0\) relative to \(r\). The deficits in each parallel class sum to \(\sigma\), and the reconstructed point weights are
\[
 b_x=\frac{r+\sigma-\sum_{L\ni x}\delta_L}{p}.
\]
Conversely, if the deficits have the right class totals and the above weights are nonnegative integers, they solve the load problem. For a fixed line \(L\), summing the pencils through its points counts \(L\) exactly \(p\) times, the other lines in its direction zero times, and every line in another direction once. Thus the sum of \(b_x\) on \(L\) equals \(r-\delta_L\). Summing one parallel class then gives total \(n\). This is a finite search over bounded deficits for each candidate excess over \(\lceil pd/(p-1)\rceil\); at large \(d\) the positivity check becomes automatic, so only \(r\bmod p\) and \(\sigma\) matter. For fixed \(p\) this also gives a finite algorithm for all eventual offsets, since the uniform-copy construction bounds the necessary excess by \(p^2\).

To apply it at \(p=3\) and \(n=\lceil3d/2\rceil\), for even \(d\) the test is the uniformity condition already proved. For odd \(d\), \(\sigma=1\), so there is exactly one marked deficit line in each of the four directions. Let \(j_x\) count these lines through \(x\). Their total incidence count is 12, and \(j_x\equiv r+1\pmod3\). When \(d\equiv1\pmod6\), this forces \(j_x=2\) at all nine points, giving 18 incidences, impossible. When \(d\equiv3\pmod6\), four points would need \(j_x=3\) and the others \(j_x=0\); the four triple points would use 12 intersecting pairs of lines, but there are only six pairs. When \(d\equiv5\pmod6\), concurrent deficit lines work (one point has \(j_x=4\), the others \(j_x=1\)).

For attainment at the listed lengths, append the uniform nine-point block as many times as needed; it increases distance by six. The small witnesses for distances \(1,2,3,4,5,6\) have sizes \(3,4,6,7,8,9\): use a noncollinear triple, the four-point square \(\{0,1\}^2\), and then arbitrary subsets of the given sizes of the nine-point plane. The distance-one block is only being used to construct larger instances with \(d\equiv1\).
