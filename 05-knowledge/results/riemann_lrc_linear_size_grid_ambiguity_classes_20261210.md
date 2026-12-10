# A single Lonely Runner rational-grid census can hide linearly many good-time sets

Let \(D=2^s\ge4\), \(N=2D\), and \(n=N-1\). For each odd integer \(m\) with \(1\le m<D\), take
\[
V_m=\{D,2D,\ldots,(n-1)D,mn\}
\]
at threshold \(1/N\). These are primitive sets of \(n\) distinct positive speeds. **All \(D/2=(n+1)/4\) sets have identical ordinary rational-grid counts at every denominator, while their good-time sets are pairwise different.** In particular the ambiguity can grow at least linearly with the number of speeds, not just recur as aliased pairs. This is a lower bound for the largest ambiguity class, not an optimality claim.

## Identical intervals

Use the [Farey calculation for the unscaled core](riemann_lrc_infinite_farey_phase_collisions_20261210.md): each positive core interval has \(x=(k+\delta)/n\), \(k\) a unit modulo \(n\), with \(|\delta|\le1/N\), and the isolated \(x\) are \(k/N\) for units \(k\not\equiv\pm1\bmod N\). The positives are indexed by all units \(k\bmod n\): the two Farey parents have denominator sum \(n\) and both are present at order \(n-1\).

After scaling, \(t=(x+j)/D\), \(0\le j<D\). On a positive gap,
\[
mnt=\frac{m(k+jn)}D+\frac{m\delta}D .
\]
If \(D\mid k+jn\), its distance to the nearest integer is at most \(m/(DN)<1/N\) and the whole interval is removed. Otherwise the central distance is at least \(1/D\), since \(m\) is odd and hence invertible modulo \(D\). The worst error is \(m/(DN)\), and \(1/D-m/(DN)>1/N\) because \(N=2D>D+m\). The whole interval is retained. These rules do not depend on \(m\), and the inequalities are strict even on interval boundaries, so there are no extra touching points. Since \(n\) is invertible modulo \(D\), the number of retained intervals is \((D-1)\varphi(n)\).

## A constant deletion count, but a different deleted set for every m

Write \(M=DN=2D^2\). Every isolated core phase has reduced denominator \(M\), with numerator \(a\) odd and \(a\not\equiv\pm1\pmod N\); these properties are also sufficient. Put \(r=na\bmod M\), a relabeling of the same set because \(n\equiv-1\bmod N\). Let
\[
R=\{\pm1,\pm3,\ldots,\pm(D-1)\}\subset\mathbb Z/M .
\]
The gate for \(mn\) rejects the labels in \(m^{-1}R\) that are present in the core. Since \(m<D\) and \(N=2D\), the only members of \(R\) congruent to \(\pm m\bmod N\) are exactly \(\pm m\). Thus exactly \(\pm1\) in \(m^{-1}R\) are absent from the core. The actually deleted isolated set is \(m^{-1}R\setminus\{\pm1\}\), which always has \(D-2\) points. The retained number is
\[
D(\varphi(N)-2)-(D-2)=(D-1)(D-2),
\]
all at denominator \(M\). Their contribution is the same on each grid (\((D-1)(D-2)\) if \(M\mid q\), zero otherwise).

If two deletion sets agreed, adjoining \(\pm1\) would give the same full preimage sets, hence \(m_2R=m_1R\bmod M\). But this is already an equality over the integers: each product has absolute value at most \((D-1)^2<M/2\). Comparing their largest values gives \(m_2(D-1)=m_1(D-1)\), or \(m_2=m_1\). So there are as many distinct good sets as odd multipliers below \(D\).

For example the seven-, fifteen- and thirty-one-speed blocks give \(2,4,8\) distinct good sets per census, with respectively \(6,42,210\) isolated points in each set. The proof does not assert that other speed sets cannot belong to these classes.
