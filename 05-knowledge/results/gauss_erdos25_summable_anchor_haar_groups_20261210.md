# Logarithmic density for summable translated-multiple groups in Erdős #25

This is a sufficient condition for [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), not a solution in general. It extends the finite-common-shift argument recorded in the [profinite-shift investigation](https://erdosproblems.ai/wiki/research/erdos_25/independent/profinite_shifts_and_long_windows) and complements [Erdős's slow refinement](https://github.com/eliottcassidy2000/math/commit/41fab4c45d8fb2dbb30db264d3221e40514c5609). It proves the right logarithmic density for the **original activated union**, not merely a density-preserving subset. Importantly, the reciprocal sum of the individual moduli may diverge in every group.

## Grouped sufficient condition

Partition the original activated congruences into finite or countably many groups. In group j all residues are represented by the same integer anchor b_j, and b_j<q for every modulus q in that group (negative anchors are allowed). Write Q_j for its least modulus, and let \(\mu_j\) be the profinite Haar measure of the union of the **zero-residue** classes for that group's moduli. Set \(K_j=1+\max(0,-b_j)/Q_j\). If
\[
                      \sum_j K_j^2\mu_j<\infty ,
\]
the activated union has logarithmic density, equal to the profinite Haar measure of the union of the original, unactivated congruence classes. In particular, countably many nonnegative common-anchor groups suffice whenever their *group* Haar masses are summable, even with arbitrarily overlapping composite moduli.

## Prime valuations give a groupwise bound

For \(s>1\) write \(\nu_s\{m\}=m^{-s}/\zeta(s)\). Under this law the prime valuations are independent with tails \(\Pr(v_p\ge a)=p^{-sa}\), by the Euler product. Under profinite Haar the valuation tails instead equal \(p^{-a}\), with the same independence across primes. Coupling the valuations by common uniforms makes every \(\nu_s\) valuation no larger than its Haar counterpart. The event of belonging to a union of sets of multiples is increasing in the valuations, regardless of any overlaps between moduli. Thus the \(\nu_s\)-mass of the zero-residue multiples union in group j is at most \(\mu_j\), uniformly in \(s>1\).

If n belongs to the activated translated union \(B_j\), then \(m=n-b_j>0\) belongs to that ordinary multiples union, and \(m/n\le K_j\) because \(n\ge Q_j\). Therefore
\[
                 \nu_s(B_j)\le K_j^s\mu_j\qquad (s>1).
\]
For a fixed anchor b_j one can improve the limiting constant to one: discard the first X integers, then \(m/n\le1+|b_j|/X\). A fixed finite set has \(\nu_s\)-mass tending to zero as \(s\downarrow1\). Sending X to infinity gives \(\limsup_{s\downarrow1}\nu_s(B_j)\le\mu_j\). Finite periodic prefixes of the group supply the reverse bound since their periodic means tend up to \(\mu_j\), and activation of a finite family changes only finitely many integers. Thus each fixed group has exactly its Haar limit, including for negative anchors with infinitely many individually delayed first hits.

## Keep the original set and pass to logarithmic density

Choose finitely many initial groups so that the remaining sum of \(K_j^2\mu_j\) is arbitrarily small. For \(1<s\le2\), this bounds the \(\nu_s\)-mass of their entire tail uniformly. In each retained group choose finitely many original rules with profinite mass arbitrarily close to that group's limit. The preceding limits show that the missing parts of those finitely many groups have arbitrarily small limiting \(\nu_s\)-mass. Thus the full activated union \(B\) has finite original-rule approximants \(F\subseteq B\) with
\[
                   \limsup_{s\downarrow1}\nu_s(B\setminus F)\le\epsilon
\]
for any \(\epsilon>0\).

This suffices without a separate Tauberian theorem. Put \(s=1+1/\log X\). For all \(n\le X\), \(n^{s-1}\le e\), so for a fixed residual set \(E\)
\[
\frac1{\log X}\sum_{\substack{n\le X\\n\in E}}\frac1n
\ \le\ e\,\frac{\zeta(1+1/\log X)}{\log X}\,\nu_s(E),
\qquad
\frac{\zeta(1+1/\log X)}{\log X}\longrightarrow1.
\]
For the upper limit of B use F and this inequality for \(B\setminus F\); send \(\epsilon\) to zero. For the lower limit use arbitrary finite periodic approximants from below, whose Haar masses tend up to the full profinite union mass. The two limits agree. Its complement has the complementary logarithmic density, as required by the problem.

## A genuine divergence example for the condition

For group \(j\ge1\), take anchor \(b_j=j\) and all moduli \(2^{j+1}r\) for odd primes \(r\). Moduli are globally distinct by their exact 2-adic depth. The individual modulus reciprocal sum in every group diverges. Yet the group's zero-residue union has Haar mass exactly \(2^{-(j+1)}\): after imposing the 2-adic condition, independent odd-prime tests of probabilities \(1/r\) cover almost surely by divergence. The group masses are summable. Thus the theorem includes this bank without the summable-moduli assumption or any need to remove the overlaps among its composite moduli.

The argument controls a countable list of common-anchor groups by a summable Haar budget. Without such a grouping it does not constrain the general oscillating excess of an activated union.
