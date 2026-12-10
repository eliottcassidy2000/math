# Erdős #25: a linear budget for negative anchors

**PROVED, restricted.** In [the summable common-anchor theorem](gauss_erdos25_summable_anchor_haar_groups_20261210.md), the sufficient summability weight for negative anchors can be reduced from quadratic \(K_j^2\) to linear \(K_j\). The logarithmic density is for the **original activated union**, without thinning. This does not settle general [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

The [parallel finite-window proof](erdos25_linear_negative_anchor_and_hybrid_tail_20261210.md) also obtains the linear weight, and adds a groupwise minimum with the reciprocal-modulus budget. The derivation below uses the Dirichlet comparison instead.

Partition the rules into countably many nonempty groups. In group \(j\), all labels have a common representative \(b_j<q\) at each of its moduli \(q\). Let \(Q_j\) be the least modulus in the group, \(\theta_j\) the Haar measure of the union of its zero-residue classes, and \(K_j=1+\max(0,-b_j)/Q_j\). Assume
\[
M=\sum_j K_j\theta_j<\infty.
\]
Then the activated union \(U\) has logarithmic density equal to the Haar measure of the union of the unactivated congruence rules.

## The active-group cutoff eliminates the extra power

Write \(\nu_s(n)=n^{-s}/\zeta(s)\) for \(s>1\). As in the previous proof, the \(\nu_s\) prime valuations have independent tails \(p^{-sa}\), and are stochastically no larger than the independent Haar valuations with tails \(p^{-a}\). Thus the full shifted activated group \(U_j\) satisfies \(\nu_s(U_j)\le K_j^s\theta_j\): at any hit \(n\), \(m=n-b_j\) is positive and \(m/n\le K_j\), and the zero-residue union in \(m\) is increasing in the prime valuations.

At height \(X\) we need only groups with \(Q_j\le X\). Crucially \(\theta_j\ge 1/Q_j\), since the group includes the rule at \(Q_j\). Consequently
\[
                 K_j\le M Q_j\le MX
\]
for every group that can contribute. Put \(s=1+1/\log X\), and take \(X\ge\max(e,M,1)\). Then \(K_j^s\le e^2 K_j\) for these groups, since \(\log K_j\le 2\log X\). Therefore
\[
\frac1{\log X}
\sum_{\substack{n\le X\\n\in\cup_{j>J}U_j}}\frac1n
\le e^3\,\frac{\zeta(1+1/\log X)}{\log X}
\sum_{j>J} K_j\theta_j .
\]
Here \(n^{s-1}\le e\) and dropping the cutoff \(n\le X\) inside the Dirichlet comparison is done **only after discarding all groups with \(Q_j>X\)**. The \(\zeta/\log X\) ratio tends to one.

On each fixed retained group, \(\nu_s\) converges to the Haar footprint as \(s\downarrow1\), as in the previous proof: outside a fixed initial range the distortion \(m/n\) is arbitrarily close to one, and finite periodic subunions supply the lower limit. It follows that finitely many original rules approximate any finite list of retained groups in the Dirichlet measure, and thus in the upper logarithmic measure by the \(n^{s-1}\le e\) comparison. The displayed tail estimate tends to zero with \(J\). Therefore finite original prefixes suffice from both sides, giving the claimed density.

## Linear and quadratic are genuinely different tests

Take \(Q_j=2^{2j}\), \(e_j=Q_j/2\), \(b_j=e_j-Q_j\,2^j\), and give group \(j\) all moduli \(Q_jr\) for odd primes \(r\). Their exact 2-depth makes all moduli globally distinct. In this family the *least actual modulus* of the group is \(3Q_j\), so its weight as defined above is \(K_j=1+(2^j-1/2)/3\). The footprint is \(\theta_j=1/Q_j\), because the odd-prime tests fill the \(Q_j\)-divisible fiber almost surely in Haar measure. Then \(\sum_j K_j\theta_j<\infty\) but \(K_j^2\theta_j\to 1/9\). The individual reciprocals diverge in every group. The common representative is unique for this grouping (the moduli have unbounded least common multiple). The unactivated Haar groups are disjoint up to null sets, on the residues \(e_j\bmod Q_j\), and the union in this example has logarithmic density \(\sum_{j\ge1}4^{-j}=1/3\). This separates the two weighted tests for the stated grouping, not all possible ways of grouping this system.
