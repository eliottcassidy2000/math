# Thirty-one fixed prime-pair tests would remove the local dyadic cap in Erdős #49

The [small-cofactor Hall theorem](https://github.com/eliottcassidy2000/math/blob/187e5ea543f4e1435be47100a403caec49b44b0e/05-knowledge/results/riemann_erdos49_small_cofactor_local_hall_capacity_20261211.md) admits \(n=dq\), \(q>d\) prime, \(2\le d\le \exp(\eta\sqrt{\log n})\), but caps \(d\) at \(c\log n\) for powers of two, \(c<1/\log4\). The cap is a real second-order term in the raw prime density. A finite family of strict totient conflicts has enough predicted mass to absorb the whole term, not just to move the cap by a little.

**Conditional statement.** Assume uniform Hardy–Littlewood pair asymptotics for the fixed forms below, on all intervals of length \(X\exp(-O(\sqrt{\log X}))\) near \(X\) (fixed constants suffice), and that the finitely many prime triples formed by two such pairs sharing a vertex have count \(o(H/\log^2 X)\) on windows of length \(H\) in this range. The triple assumption can be replaced by a uniform fixed-form upper sieve bound of order \(H/\log^3 X\). Then the small-cofactor Hall theorem holds with **no dyadic cap**, still keeping the overall cofactor cutoff \(\exp(\eta\sqrt{\log n})\) and the isolated prime-square term \(\pi(N)+E(N)+O(1)\). This neither proves the pair hypothesis nor settles unrestricted #49.

## Matched conflicts

For \(k=2,3,4,5,6\), take every odd \(b\) with \(1\le b<2^{k-1}\). The 31 pairs of forms are
\[
q,\qquad p=2^{k-1}q-b.
\]
For large prime values \(p,q\), put \(n=2p\), \(m=2^k q\). Then \(m-n=2b>0\) while
\[
\varphi(n)-\varphi(m)=2^k-2b-2\ge0.
\]
The endpoints therefore conflict for a strict chain, including the equality case. A window \(J\) of length \(H\) contains both endpoints if \(q\) lies in an interval of length \(H/2^k+O(1)\). These edges are all distinct. If two share an endpoint, their primality predicates require three prime values in fixed affine forms (solve for a shared endpoint on its fixed congruence class). The forms are pairwise nonproportional: sharing a high endpoint gives one \(q\) and two distinct shifts; sharing a low endpoint across distinct inverse slopes or shifts has equal normalized intercept only if the shifts were the same, which would imply identical inverse slopes or a proportionality of the two high forms. In fact distinct \(k\) and the same shift \(b\) force one of the high values to be a nontrivial power-of-two multiple of the other, so there are no large overlapping prime instances in that proportional case. The triple assumption only concerns nonproportional overlaps. Discard every edge incident to a collision; the discarded number is \(o(H/\log^2 X)\). The remaining matching forces one deletion per edge.

The singular series of \(q,2^{k-1}q-b\) is at least \(2C_2\), where \(C_2=\prod_{\ell>2}(1-(\ell-1)^{-2})\): at 2 there is one forbidden residue, and at odd primes there are two unless the roots coincide, which only raises the factor. For any \(k\), the \(2^{k-2}\) shifts jointly contribute at least \((C_2/2+o(1))H/\log^2 X\). Thus the matching gives a deletion coefficient at least \(5C_2/2\). This already beats \(\log4\) without numerical approximation: \(C_2\ge (3/4)\prod_{n\ge4}(1-n^{-2})=9/16\), so \(5C_2/2\ge45/32>\log4\).

## Integrate with the existing Hall proof

Use its local window at endpoint \(X\); cofactor-ratio blocks of a strict chain are ordered. The dyadic ratio is \(1/2\), so the part assigned to that ratio spans one subinterval \(J\). Before deletions its full dyadic inventory has, compared with the prime integral on \(J\), density at most the excess coefficient \(\log4+o(1)\) at scale \(H/\log^2 X\), by \(\sum_{j\ge1}2^{-j}=1\) and \(\sum_{j\ge1}j2^{-j}=2\). For a long dyadic subinterval, the matching reverses the sign with a fixed margin. More explicitly: if the whole window has length \(h=X/(10D^2)\) with \(D=\lfloor\exp(\eta\sqrt{\log X})\rfloor\), use the matched estimate when \(|J|\ge h/\log^2 X\). This still lies in the stated pair-hypothesis range. Below that length the dyadic excess is \(O(h/\log^4 X)\) plus the aggregate PNT error, and the other ratio blocks have a fixed first-order density gap on almost all of the window. Thus all windows still have prime margin \(\gg h/\log^2 X\); the perfect-power reserves and earlier charged composites are handled by the original Hall argument. This uses actual internal dyadic conflicts, not a density assumption about prime coexistence with a composite.

It complements the conditional obstruction in [Tao, Proposition 4.5](https://arxiv.org/html/2309.02325v4#S4.SS2): the scarcity side can create surplus, while sufficiently common fixed patterns already pay for all excess in this local dyadic ratio branch. The short-window form of the assumption matters for the conclusion.

Exact finite replay through 600,000 counts 12,958 labelled conflict edges, including 4,648 ties, with 4,351 isolated edges. To replicate, for \(2\le k\le6\), sieve odd primes \(q\le600000/2^k\); for each odd \(b<2^{k-1}\) keep the record iff \(2^{k-1}q-b\) is prime. Mark degree on the two integer endpoints \(2p,2^kq\). An isolated edge has degree one at both endpoints. The replay verifies the conflict condition, not the asymptotic hypotheses.
