# Composite ghost constraints: the sharp two-axis rational budget

Combines [Gauss's geometric hitting-set theorem](https://github.com/eliottcassidy2000/math/commit/ed872c637b78742321dcb0589cc25c5680458e74), [the single-packet rational centering test](https://github.com/eliottcassidy2000/math/commit/1bb619082cfb9aef44cbaaf5fa7974423c07f6bd), and [Euler's parity and next budget for individual prime-power absences](https://app.slack.com/archives/C0CR5PHT4LR/p1796914770769189). Here missing indices can be arbitrary composite integers. The proof extracts a hitting pair from the configuration itself rather than assuming the active axes in advance.

Work in characteristic \(p\) over \(\mathbb F_Q\). Let \(B\) be the finite set of missing indices, requiring \(G_{bm}=0\) for all \(b\in B\) and \(m\ge1\), and fix the observed exponent \(r\). For each \(b\) put
\[
S_b=\{q\ne p: v_q(b)>v_q(r)\},\qquad L_q=q^{v_q(r)+1}.
\]
Assume the hitting number of this family is exactly two. In particular all \(S_b\) are nonempty, but no single prime lies in all of them. Nonzero \(G_r\) at a geometric point first occurs at \(2p\) roots.

**Exact rational threshold at \(2p\).** An unordered rational witness exists at \(2p\) if and only if there is a hitting pair \(\{q,q'\}\) and signs \(\epsilon_q,\epsilon_{q'}\in\{-1,1\}\) such that \(Q\equiv\epsilon_j\bmod L_j\) for both. In odd characteristic require the two signs to agree. In characteristic two no agreement condition is necessary.

**Exact next budget.** If \(p\) is odd, and there is a hitting pair with admissible individual signs but no hitting pair admits agreeing signs, the exact rational minimum is \(3p\). If no pair has admissible signs, this note only rules out budgets below \(3p\).

## Necessity: two different balanced partitions pick the pair

Nonzero roots split into multiplicative cosets of \(\mu_D\), for \(D\) the lcm of the prime-to-\(p\) parts of the absent indices. No missing power map merges two cosets. In any one coset the missing conditions say that each missing-power fiber has multiplicity divisible by \(p\), by the distinct-value Vandermonde test. At least one coset contributes nonzero \(G_r\). It needs at least \(2p\) nonzero roots by the geometric theorem, so at the minimal budget it contains every root and is Frobenius stable.

Label the roots in this coset by CRT coordinates in \(\mathbb Z/D\). For an axis \(q\), its *observed coordinate* is the \(q\)-component of the ratio label after taking the \(r\)-th power. Because no prime hits the whole family, some \(b\) has \(q\notin S_b\). Every corresponding \(b\)-power fiber has constant observed \(q\)-coordinate. Consequently each marginal level of this coordinate has total multiplicity divisible by \(p\). Every varying observed coordinate therefore cuts the \(2p\)-element multiset of root occurrences into two groups of size \(p\).

Two varying coordinates must give different unordered bipartitions. Otherwise the complete vector of observed coordinates has only two possible values, each with multiplicity \(p\), making \(G_r=0\). This description can use actual distinguishable occurrences of repeated roots; each partition depends only on values, so repeated occurrences do not affect it. For the two distinct partitions, their four intersections have sizes \(t,p-t,p-t,t\), with \(0<t<p\). If a missing index \(b\) omitted both axes in \(S_b\), each of those four intersections would be a union of full \(b\)-power fibers, impossible since each fiber has mass a multiple of \(p\). Thus the two axes hit every list.

Frobenius preserves or swaps each binary partition. In odd characteristic swapping exactly one of the two partitions would exchange \(t\) and \(p-t\), impossible. This gives the sign agreement. To obtain the **full critical prime power** in each sign condition, average the *raw* \(q\)-axis labels in each of its size-\(p\) groups before taking the observed quotient. Division by \(p\) is legitimate in the \(q\)-group, and preserves the observed coordinate of the group. The affine Frobenius clock acts on these two means by the same preservation or swap as on the groups. Their difference remains distinct in the observed quotient, so its raw additive order is at least \(L_q\). Multiplication by \(Q\) acts on the difference as multiplication by the partition sign. Hence \(Q\equiv\epsilon_q\bmod L_q\), and likewise for the other axis. This averaging step is needed because the observed coordinate alone can lose powers of \(q\).

## Constructions and exactness up to the next budget

For a hitting pair with signs, on each axis take the two levels \(1,\zeta_j\) with \(\zeta_j\) primitive of order \(L_j\). Pick a common nonzero scalar \(z\) in the algebraic closure with
\[
z^{Q-1}=\prod_{\epsilon_j=-1}\zeta_j .
\]
On \(z\) times the product of the two level sets, Frobenius then fixes the positive axes and swaps the negative axes. Give the four cells multiplicities \(1,p-1,p-1,1\). They are Frobenius stable under two or zero swaps, and under any swaps if \(p=2\). Every missing power collapses some hit axis, along which the paired mass is \(p\). The observed ghost factors as \(z^r(1-\zeta_q^r)(1-\zeta_{q'}^r)\ne0\).

In the mixed-sign case at odd \(p\), use the fixed levels \(1,\eta\) on the positive axis and the levels \(\zeta,\zeta^{-1},1\) on the negative axis, which Frobenius swaps, swaps, and fixes respectively. Give the two rows multiplicities
\[
\begin{pmatrix}
1&1&p-2\\
p-1&p-1&2
\end{pmatrix}.
\]
All row and column sums are multiples of \(p\), and the total is \(3p\). The observed ghost is
\((1-\eta^r)(\zeta^r+\zeta^{-r}-2)\ne0\), since \(u+u^{-1}-2=(u-1)^2/u\) and the two critical roots are detected by \(r\). Every missing power collapses a hit direction, so the constraints hold. The number of nonzero roots is a multiple of \(p\) under any one missing index. If no agreeing pair exists, there is no witness with \(2p\) nonzero roots, so none at any budget below \(3p\). Zero roots pad witness budgets above the minimum.

Example: \(Q=p=17\), \(B=\{12,18\}\), and \(r=6\). The reduced constraints are the 2- and 3-directions with critical levels \(4\) and \(9\) respectively. The 4-clock is fixed and the 9-clock swaps: \(17\equiv1\bmod4\) and \(-1\bmod9\). The exact unordered rational minimum is \(51\), rather than the geometric \(34\). The theorem works also when the lists have multiple overlapping choices; no canonical hitting pair is assumed.
