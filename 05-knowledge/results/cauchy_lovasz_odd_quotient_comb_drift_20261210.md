# A single comb exchange lifts full odd-prime direction panels

Let \(A=P\times Q\), where \(P\) is a finite \(p\)-group and \(Q=\mathbb F_q^d\) for an odd prime \(q\ne p\). Consider a strongly connected binary cyclic-layer lift with \(k\ge3\) and suppose that every projective direction of \(Q\) occurs as the projection of a marked difference. Let \(E\le P/\Phi(P)\) be the span of the switches hidden in \(Q\).

**Theorem.** If \(d\ge2\) and \(\operatorname{codim}E\le1\), the lift has a forward Hamilton cycle. This includes \(p=2\), essential mixed-order bands, and nonabelian \(P\), and does not require the previous Sylow safety condition. The rank bound is sharp in this class for forward cycles, even with complete projective coverage.

This is a lift criterion for [Lovász's problem](https://conjectures.io/problems/fulloldproblemscatalog-lovaszhamiltonpath-conjecture), not a solution to the unrestricted problem. It extends the mechanism from the [binary nonzero-drift result](https://github.com/eliottcassidy2000/math/commit/ada14b110acdb01c665762c3f9e3fb1c921cddc9) without an unsigned ternary character product or counting all ternary switch trees.

## 1. A local exchange changes just one line mark

The case \(E=P/\Phi(P)\) follows from the [Frattini lift criterion](https://github.com/eliottcassidy2000/math/commit/8e0146db14dc7f0dc0c616844c798a73867c3f46). Otherwise work in the one-dimensional scalar \(P/\Phi(P)/E=\mathbb F_p\). Write \(c\in Q\) and \(w\in\mathbb F_p\) for the base returns; write \(u_i\in Q\), \(a_i\in\mathbb F_p\) for the marked differences. A projected direction is active if \(\bar u_i\ne0\) in \(G=Q/\langle c\rangle\). Put \(r=\dim G\) and \(M_r=(q^r-1)/(q-1)\). Full projective coverage persists in \(G\) for every choice of bases.

A spanning incidence tree on \(G\), whose line vertices are lifted switch orbits, gives a quotient Hamilton cycle by the [prime-order joining construction](https://github.com/eliottcassidy2000/math/commit/fe9e3ec3e0176e07c1aa73c348c55bc0a65aeb01). Each chosen line of band \(i\) switches exactly \(q\) arcs of that band, so the scalar drift of the quotient Hamilton cycle is
\[
 |Q|w+q\sum_i m_i a_i,
\]
where \(m_i\) is the number of chosen line switches of that band. There are exactly \(M_r\) line switches because the incidence graph is a tree.

If two active bands have different marks, there are two such trees with different scalar drift:

* For bands of the same projected direction, choose a spanning incidence tree containing a line of that direction and relabel just that line by the other band. A tree containing the line is obtained by saturating its direction in all its cosets, then joining the quotient with a basis of the remaining directions.
* For distinct projected directions \(u,v\), take their plane \(W\) and a third available direction \(z\) in it. In one \(W\)-coset take all \(q\) lines parallel to \(z\). A single line in direction \(u\) meets all these lines, as does one in direction \(v\). Add either one as the sole transversal. The two incidence trees differ by precisely one line, so their scalar drifts differ by \(q(a_u-a_v)\). The other \(W\)-cosets and the quotient \(G/W\) can be glued identically in both constructions: install trees in all plane cosets, and lift any spanning tree of available quotient lines. The star joining argument ensures compatibility even when the bands occur in an arbitrary order.

Thus one of the two drifts is nonzero, sufficient to lift the cycle. The third direction matters if \(p\mid q-1\): exchanging the entire parallel class of a two-direction comb would multiply the mark difference by \(q-1\), which could vanish. The one-line exchange avoids that loss. Even without complete coverage, if the difference directions span \(G\), this argument works whenever the unequal marks sit in the same projective direction or a plane with a third available direction.

## 2. Rebasing either separates the marks or changes the sole drift

Rebase any visible band by exchanging its base and alternative. Its \(u_i,a_i\) are negated and \(c,w\) increase by their old values. A projective direction is unchanged; the active set may change because \(\langle c\rangle\) may change. By strong connectivity, \(w\) and the \(a_i\) cannot all be zero.

When the active marks already differ, use the preceding exchange. If all \(a_i=0\), the term \(|Q|w\) is nonzero and already suffices. If active marks are all zero but some visible mark is nonzero, its direction lies in \(\langle c\rangle\) with \(c\ne0\). Rebase one active zero-mark band. The old \(c\)-direction and the rebased band both become active and have unequal marks.

It remains that all active marks have a common nonzero value \(a\). For \(p\) odd, the sign reversal can be made visible:
* If \(c=0\), rebase two bands in independent directions \(u,v\). Then \(c'=u+v\), and \(u\) is still active. There is an untouched band in the plane \(\langle u,v\rangle\) outside the three projective directions \(u,v,c'\), since an odd-prime line has \(q+1\ge4\) projective points. This gives active marks \(-a,a\).
* If \(c\ne0\), rebase an active band \(u\notin\langle c\rangle\), so \(c'=c+u\). An untouched direction in \(\langle c,u\rangle\) outside the three directions \(c,u,c'\) gives the same separation. This works already at \(d=2\).

For \(p=2\), any band with the common nonzero mark has mark 1. If the next frame has unequal active marks after rebasing, the exchange again suffices. Otherwise the active marks still all equal 1, and the sole minimum-tree drift is \(w+r\bmod2\) because \(q\) is odd and \(M_r\equiv r\bmod2\). If \(c\ne0\), rebase one active band; \(c'\ne0\), so \(r\) stays fixed while \(w\) flips. If \(c=0\), rebase two independent bands; \(c'\ne0\), so \(r\) falls by one while \(w\) does not change. In either case the drift flips, and at least one of the two frames has a nonzero drift. This finishes the proof.

## 3. Replay and sharpness

Take \(A=\mathbb Z_2\times\mathbb F_3^2\), four zero bases, and the four projective directions with scalar mark 1 (e.g. \(e_1,e_2,e_1+e_2,e_1-e_2\)). All original minimum trees have four line switches and drift \(3\cdot4=0\bmod2\). Rebase the first two bands. For the actual edges, use the \(e_1\) alternative at band zero iff the second quotient coordinate is nonzero, the \(e_2\) alternative everywhere at band one, and base at the other two bands. The quotient lap order at layer zero is
\[
 (0,0),(0,1),(1,2),(2,0),(2,1),(0,2),(1,0),(1,1),(2,2).
\]
The scalar toggles three times in that 36-step traversal, so its lift closes after 72 distinct vertices. Direct edge replay verifies this.

For \(d=1\) take \(A=\mathbb Z_2\times\mathbb Z_3\), three bands, base return \((1,0)\), and just one switch difference \((1,1)\). It generates \(A\) and covers the only projective direction. Its band has just one translation orbit, so the only full matching choices give return \((1,0)\) or \((0,1)\), neither generating the deck. Hence the strongly connected 18-vertex digraph has no forward Hamilton cycle, though this does not obstruct an undirected Hamilton path.

## Three old-session transfers

* [June's full signed tournament pencil](https://github.com/eliottcassidy2000/math/commit/1aeb87fe0beebf0d38eadd24acd4e34aed16014f) warned that a signed family may preserve less than one hopes. We bypass the ternary Pfaffian sign problem by exhibiting two unsigned geometric trees directly.
* [July's Gregory–Newton row-filter audit](https://github.com/eliottcassidy2000/math/commit/2fc531771a33021c6974859b665bb6d2a19cfd67) distinguished necessary partial constraints from a sufficient full witness. Here the prime drift is tested on literal trees, not inferred from a list of putative direction profiles.
* [October's prime-power Paley pencil gluing](https://github.com/eliottcassidy2000/math/commit/4ff64c524c0fbd5813f1679ff1a2a4e77c1b311c) retains a marked seam through combining local solutions. We leave all the other affine cosets and quotient gluings unchanged, so the changed line's scalar survives exactly.
