# The exact repair cost of a strict inertia catalog with sparse new marks

Start from the [strict prescribed-basis inertia catalog](fermat_actual_habiro_strict_inertia_catalog_hyperplanes_20261210.md) for \(L=A^\perp\), where \(A\ne0\) is alternating on \(V=E\oplus ke_0\) and \(k=\mathbf F_p\) for odd \(p\). A new inertia line is allowed to involve at most \(k_0\ge2\) coordinates in the original basis of \(E\). Count **distinct new allowed lines**, not primes. Let \(h\) be the number of nonsingleton components of the commutator graph of \(A\), and \(s\) the number of isolated vertices with nonzero power coefficient \(A(v_i,e_0)\).

The exact minimum number of new lines needed to realize \(L\) is
\[
 \begin{cases}
 s-1,& h=0,\\[2mm]
 \max\!\left(s,\left\lceil\dfrac{h+s-1}{k_0-1}\right\rceil\right),&h\ge1.
 \end{cases}
\]
In particular, at support two the answer is always \(h+s-1\). Without a support cap, one mixed line can join arbitrarily many nontrivial components, but the power-only singletons still cost one line each if there is any nontrivial component. With only power singletons, all but one require their own independent difference.

## Lower bounds

For each active component \(i\), write \(E_i\) for its span and \(A_i\) for the restriction of \(A\) to \(E_i\oplus ke_0\), extended by zero in the remaining basis directions. The annihilator of the original reachable space consists of \(B=\sum_i t_i A_i\). The target annihilator \(kA\) is the diagonal in these multipliers. For an extra line represented by \(v\), the condition that \(B\) annihilate \(L\cap(v\wedge V)\) is \(B(v,-)\in k A(v,-)\), interpreted as \(B(v,-)=0\) when \(A(v,-)=0\).

Only the components touched by \(v\) enter this condition. On \(m\) touched components the common scalar is always a solution, so at most \(m-1\le k_0-1\) independent linear conditions are gained (no conditions if no active component is touched). Removing all \(h+s-1\) defect dimensions therefore takes at least the stated ceiling. If \(h\ge1\), restrict instead to the \(s\)-dimensional multiplier subspace where every nontrivial component multiplier vanishes. This subspace intersects the diagonal trivially, and \(B(v,-)\) there is always a scalar multiple of the coordinate \(e_0^*\). Each line imposes at most one condition on it. This gives the separate lower bound \(s\). If \(h=0\), every multiplier lies in the power-only situation at every \(v\); one new line still gives at most one constraint, so at least \(s-1\) are needed.

## A matching sparse construction

If \(h=0\), choose one active singleton as anchor. For every other singleton \(j\), add the line of a suitable two-coordinate difference \(v\) on \(j\) and the anchor with \(A(v,e_0)=0\). The condition \(B(v,e_0)=0\) equates precisely their two multipliers.

Suppose \(h\ge1\). In every nontrivial component choose a basis vector with nonzero internal commutator contraction, possible because the component has an edge. Fix one of these vectors as anchor. Take a sum of the anchor and up to \(k_0-1\) chosen vectors from new nontrivial components. In the proportionality condition, evaluating on the disjoint \(E_i\) makes all touched nontrivial multipliers equal. If the line additionally contains exactly one active singleton vector, evaluation at \(e_0\) makes its multiplier equal to theirs as well: all touched nontrivial contributions have already canceled in \(B-t_{\rm anchor}A\). This works even if the total \(A(v,e_0)\) vanishes.

Use one line for each singleton and pack up to \(k_0-2\) not-yet-joined nontrivial components into each such line. When the singletons are exhausted, pack remaining nontrivial components in groups of up to \(k_0-1\) on anchor lines. The number used is \(s+\lceil\max(0,h-1-s(k_0-2))/(k_0-1)\rceil\), equal to the displayed maximum. These lines are distinct and use at most \(k_0\) coordinates. The only surviving multipliers are diagonal, hence the expanded catalog spans \(L\).

For \(r\ge3\), the original basis marks still have independent representatives by the original star argument. Extend those rows to a basis of \(L\) using the remaining allowed stars. This needs exactly \(\dim L\) primes. In a minimal repair every new line is necessarily used by this board, since omitting one would contradict minimality. The theorem is only for hyperplanes; the higher-codimension local-functional system need not reduce to scalar component equality.
