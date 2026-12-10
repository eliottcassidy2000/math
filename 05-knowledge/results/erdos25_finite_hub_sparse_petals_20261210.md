# Erdős #25: finitely many hub clocks can have unbounded depth

2026-12-10. Extension of [Euler's sparse support-incidence theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1796918494233889) for [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). Consider one forbidden residue \(a_m\bmod m\) for each of a set of distinct moduli, of bounded prime rank \(r\). A rule is active only at integers \(n\ge m\), as in the statement of Erdős #25. Assume there is a finite set \(H\) of hub primes such that:

- after deleting the hub primes from each prime support, every other prime belongs to at most \(D\) distinct resulting supports;
- for each \(p\in H\) there is a finite set \(C_p\subset\mathbb Z_p\) of coherent addresses such that every rule involving \(p\) has \(a_m\bmod p^{v_p(m)}\) equal to one of those addresses modulo \(p^{v_p(m)}\).

Then the avoidance set has a natural density. Hub primes may have infinite support-incidence degree, and their exponents are unrestricted. The nonhub depths, residues and crossings are unrestricted. In particular ordinary divisibility rules \(a_m=0\) need no extra hypothesis about the hubs.

## Truncate the hubs, not the petals

Discard rules having some hub exponent at least \(L\). Any integer affected by the discard belongs to the finite union
\[
 \bigcup_{p\in H}\ \bigcup_{c\in C_p}\{n:n\equiv c\bmod p^L\},
\]
of upper density at most \(\sum_{p\in H}|C_p|p^{-L}\). This bounds the natural-density error, not just the Haar error. It does not require the set of integers in the untruncated tail to have a density.

For the remaining rules condition on one residue class \(b\bmod P\), \(P=\prod_{p\in H}p^L\). Set \(n=b+Pt\). A rule with an incompatible hub tag drops out. Each compatible rule becomes one affine residue condition on \(t\bmod m_0\), where \(m_0\) is the part of \(m\) coprime to \(P\). The case \(m_0=1\) is a full exclusion of the class if it occurs. Otherwise each \(m_0\) has multiplicity at most \(L^{|H|}\), since the original moduli were distinct and only their hub exponent vectors can differ. The supports of the projected rules have bounded incidence by hypothesis, with degree bound \(r(D-1)\) for the intersection graph of distinct supports.

For clarity, Euler's same-support second moment still works with any fixed multiplicity bound \(M\). For two moduli \(m\le n\) in one support, the Haar intersection is at most \(\gcd(m,n)/(mn)\), hence at most \(m^{-1}2^{-\|f-e\|_1/2}\), for their exponent vectors \(e,f\). Indeed the positive log-weight in \(f-e\) is at least the absolute negative log-weight and bounds half the weighted absolute difference. Summing in \(f\), including multiplicity, costs a constant depending only on \(M,r\). Cauchy–Schwarz gives a lower bound for each group's Haar union comparable to its reciprocal sum, valid for infinite groups by increasing finite subfamilies. A finite coloring of the support-intersection graph makes groups of one color independent. Thus when a projected reciprocal sum diverges, a single color has full-measure union, and finite subsets force natural avoidance density zero. The finitely many activation thresholds make no difference to that finite approximation.

If the projected reciprocal sum converges in this class, the sum of reciprocals of the corresponding original moduli converges too (indeed \(m_0\le m\)). For \([1,X]\), an original rule with \(m>X\) contributes nothing by activation. Each remaining one contributes at most \(X/m+1\le2X/m\) integers even before restriction to this particular hub class. Thus removing a sufficiently late tail changes the natural upper density by arbitrarily little. The finite approximants are periodic apart from finitely many activation points. This proves density on each class and, by the uniform hub truncation bound, on all integers.

Example: choose pairwise distinct odd primes \(q_j\), let \(m_j=p^jq_j\) for a fixed different prime \(p\), and choose arbitrary nonhub residues but a prescribed common \(p\)-adic address at \(p\) (or finitely many such addresses). The hub may connect all otherwise isolated supports, and the exponents need not be bounded. A positive-limsup example adds infinitely many moduli \(p q'_j\) on a disjoint set of primes with divergent reciprocal sum, tagged at the same anchor modulo \(p\); all other rules can stay in that same hub cylinder. The covered set then has precisely that cylinder's density, by the divergent projected-color argument.
