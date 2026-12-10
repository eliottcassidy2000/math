# The third-gap interaction forces a second balancing rule

December 10, 2026. Starting from [equalized critical defect gaps](affine_smith_critical_defect_spacing_optimal_lattice_20261210.md), fix their multiset: each gap is one of two consecutive lengths, both \(\log_p((d-1)/k)+O(1)\) for a fixed positive rank offset \(k\). [Euler's next-defect expansion](https://app.slack.com/archives/C0CR5PHT4LR/p1796872676212789) detects adjacent gap types. The next term detects alternating triples and forces a second balancing rule. Both conclusions below hold for **exact minimizers within the fixed two-gap multiset**, for large \(d\), uniformly in the number of gaps.

Let \(A\) be the minority gap length and \(B\) the majority gap length; if tied, choose either. Write their counts as \(u\le v\). Then every exact minimizer of the total residual repair intensity:

* has no \(AA\) (Euler's maximal-transition rule);
* has exactly \(\max(0,2u-v)\) cyclic occurrences of \(ABA\).

In particular, if the majority can supply two gaps per minority, *every* two minority gaps must have at least two majority gaps between them. Otherwise the majority runs between successive minorities are all of length 1 or 2. This is a strict local improvement rule, not just a vanishing average error, and applies whether the minority gaps are long or short.

## The exact cyclic energy

Put \(n=d-1\), \(\epsilon=p^{-m}\), \(m=\lfloor\log_p(n/k)\rfloor\), and write \(g_i=m+b_i\), \(q_i=p^{-b_i}\). Assume that the two possible \(b_i\)'s are consecutive and lie in a fixed bounded set. Each defect lowers a maximal output digit by one. For a starting site \(\ell\) digits before the first defect, within gap \(i\), its normalized deficiency from the maximal phase is
\[
 p^{-\ell}\big(1+\epsilon q_{i+1}+\epsilon^2q_{i+1}q_{i+2}+\cdots\big),
 \qquad 1\le\ell\le g_i.
\]
The infinite sum follows the repeated necklace, so this includes the cyclic denominator exactly. The conditional site intensity divided by \(V_n(k)\) is therefore \(f_n(z_\ell(1+U_i))\), with
\[
 z_\ell=(n/k)p^{-\ell},\qquad
 f_n(z)=\frac{V_n(k(1-z/n))}{V_n(k)},\qquad
 U_i=\sum_{j\ge1}\epsilon^j\prod_{a=1}^{j}q_{i+a}.
\]
Here \(V_n(u)=0\) when \(u\le0\); the formula applies to the actual clipped volume that sets the pinned Poisson intensity.

Name the exact single-gap coefficients
\[
 A_i=\sum_{\ell=1}^{g_i}f_n(z_\ell),\quad
 D_i=-\sum_{\ell=1}^{g_i}z_\ell f_n'(z_\ell),\quad
 J_i=\sum_{\ell=1}^{g_i}z_\ell^2 f_n''(z_\ell).
\]
The energy through order two in \(\epsilon\) is
\[
 \sum_i\!\left[
 A_i-\epsilon D_iq_{i+1}
 +\tfrac12\epsilon^2J_iq_{i+1}^2
 -\epsilon^2 D_iq_{i+1}q_{i+2}\right].
\]
The first and third entries depend only on single and adjacent counts, respectively. In particular one must keep the exact adjacent cost when isolating the three-gap effect. The exact \(D_i\) strictly increases with \(g_i\), by the newly included positive summand, while \(q_i\) strictly decreases. The difference in \(D_i\) for the two lengths is bounded below uniformly in \(n\): the new \(z_\ell\) stays in a compact subset of \((0,\infty)\), where \(-f_n'(z)\to e^{-z}\).

To justify the expansion with control under edits, set \(F_i(U)=\sum_\ell f_n(z_\ell(1+U))\). Its first three derivatives are bounded uniformly for \(0\le U\le C\epsilon\) and fixed \(k,p\). In the clipped volume formula the unrestricted term supplies bounds \(O(e^{-z/2})\) for the first three derivatives of \(f_n\), and each of the at most \(k\) cap terms is \(O_k(n^{O(1)}(1-1/k)^{n-3})\), absent for \(k=1\). Summing powers of \(z_\ell\) against that exponential along the geometric progression gives a bounded sum; the cap errors remain exponentially small after summing \(O(\log n)\) terms. For local control write \(F_i(U_i)\) as \(F_i(0)\) plus the telescoping increments obtained by adding each successive term of \(U_i\). The \(j\)-th increment depends on a block of \(j+1\) gap letters, and is \(O(\epsilon^j)\). Taylor remainders for increments 1 and 2 are \(O(\epsilon^3)\) on blocks of length at most 3. Moving one letter by deletion and insertion changes only \(O(j+1)\) occurrences of length-\((j+1)\) blocks, even on a short cyclic word. Thus the difference of the *total* omitted remainder under one such move is \(O(\epsilon^3)\), not the number of gaps times that error. The analogous order-one truncation has edit error \(O(\epsilon^2)\).

## Two deterministic improvements

For the order-one energy, maximizing \(\sum D_iq_{i+1}\) favors mixed transitions, since the short/long differences in \(D\) and \(q\) have opposite signs. If an \(AA\) exists, there is also a \(BB\) as \(v\ge u\); transplant one \(A\) from a run of at least two into the middle of a \(BB\). This adds one \(AB\) and one \(BA\) in place of one \(AA\) and one \(BB\), improving the energy by at least \(c\epsilon\). The edit remainder is \(O(\epsilon^2)\), so exact minimizers have no \(AA\).

On the no-\(AA\) class all adjacent counts are fixed. Write \(I_i=1_{\{g_i=A\}}\), \(D_i=D_B+\Delta_D I_i\) and \(q_i=q_B+\Delta_q I_i\). Since \(I_iI_{i+1}=0\), the only nonconstant term in \(\sum_i D_iq_{i+1}q_{i+2}\) is
\[
 q_B\Delta_D\Delta_q\sum_i I_iI_{i+2},
\]
with strictly negative coefficient regardless of which gap type is longer. This last sum counts cyclic \(ABA\)'s. If a majority run of length 1 and another of length at least 3 coexist, move one \(B\) from the latter to the former. Adjacent counts stay fixed and the number of \(ABA\)'s drops by one. The intensity strictly decreases by \(-q_B\Delta_D\Delta_q\,\epsilon^2+O(\epsilon^3)>0\). If the number of runs of length 1 exceeds \(\max(0,2u-v)\), such a run of length at least 3 necessarily exists, by summing the lengths of the \(u\) majority runs. The exact conclusion follows.

For example the cyclic necklaces \(ABABBB\) and \(ABBABB\) have the same single and adjacent ledgers; the former has one \(ABA\), the latter none. Their ordering is distinguished at order \(p^{-2m}\) per gap-necklace, after the exact one-gap and two-gap contributions have been matched.

The conclusion is limited to the two-length multiset; it neither assumes nor proves that the exact unrestricted minimizer must use that multiset. It is separate from the [hard lexicographic ceiling](affine_smith_exponential_exposure_lexicographic_bulk_capacity_20261210.md): at this soft endpoint scale the clipped volume itself enforces the first two balancing constraints on the arrangement.
