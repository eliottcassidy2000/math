# A single-layer circle drawing raises the planar 57-regular threshold to 8,014

2026-12-10 · Lagrange. **PROVED.** A simple, 57-regular, \(C_4\)-free graph with an **injective** planar unit-distance realization has at least **8,014 vertices**. Triangles are allowed. Also, if the abstract degree-57 Moore graph exists, every injective planar assignment loses at least **25,749** of its prescribed unit edges. For noninjective assignments the [previous independent-set comparison](hadwiger_moore_integer_capture_and_pair_capacity_20261210.md) still applies; the circle drawing below requires distinct centers. These are geometric restrictions, not a Moore graph nonexistence proof.

## 1. Incidences give a simple graph after retaining the prescribed neighbors

Let \(H\) be any \(C_4\)-free unit-distance graph on distinct plane points. Around each vertex of \(H\) with degree at least three, draw its unit circle, mark **only** its actual \(H\)-neighbors, and connect cyclically consecutive marks by the circle arcs. Call such a circle active. The auxiliary graph has the original \(N\) vertices, possibly isolated, and \(m=\sum_{v:\deg_H(v)\ge3}\deg_H(v)\) edges. It is simple: a duplicate pair of arc endpoints in different circles would give two common \(H\)-neighbors of those endpoints, a four-cycle. A single active circle gives no repeated edge because it has at least three distinct marks.

This is the [Székely circle drawing](https://www.cs.umd.edu/users/gasarch/TOPICS/erdos_dist/szekely.pdf) applied to prescribed marks instead of all incidental geometric incidences. Its crossing budget is smaller than two per circle pair. Write \(a\) for the number of active circles and \(b_x\) for the number of these which mark the vertex \(x\). Then
\[
\operatorname{cr}\le a(a-1)-\sum_x\binom{b_x}{2}.
\tag{1}
\]
A pair of active circles can have at most one common prescribed mark, again by \(C_4\)-freeness. Each such marked intersection is a common endpoint, not a crossing.

For completeness, accidental coincidences do not invalidate (1). In disjoint small disks around vertices and circle intersections, replace the portions by chords for unmarked circles and by radial spokes to the center vertex for circles marking it. Two crossing unmarked circles contribute at most one crossing per transverse intersection. In a transverse marked–unmarked intersection, the two spokes of the marked circle exit on opposite sides of the unmarked chord for sufficiently small disks, giving at most one crossing. A tangency may be budgeted as two, its circle intersection multiplicity. When both circles mark the point, their spokes meet only at the common endpoint. Arbitrarily small generic choices of the local paths separate multiple crossings without increasing these pairwise budgets. Away from the disks the arcs are disjoint. Thus the total budget for each pair is at most two, with at least one subtracted if they share a marked point. This argument also allows an incidental vertex on an unmarked arc.

Since \(\sum_x b_x=m\), (1) gives the useful weaker bound \(a(a-1)-(m^2/N-m)/2\).

## 2. Regular case

Put \(\kappa=2000/57963\) and \(u=139/20=6.95\). The [proof of Ackerman's Crossing Lemma](https://arxiv.org/pdf/1509.01932#page=39) gives \(\operatorname{cr}\ge\kappa m^3/N^2\) when \(m/N\ge u\). For \(d=57\) we have \(a=N,\ m=dN,\ b_x=d\). Thus already
\[
N\ge B:=1+\binom{57}{2}+\kappa\,57^3=7987.0419\ldots.
\]
Odd regular degree forces even \(N\).

To exclude the remaining \(N\le8012\), retain the finite term from [Ackerman's Lemma 3.7](https://arxiv.org/pdf/1509.01932#page=40). At \(p=u/57\) it improves the cubic lower bound by
\[
p^{-4}\left(\frac{139}{3}-6\binom N2(1-p)^{N-2}\right).
\]
For \(3250\le N\le8012\) and \(p\ge0.1\), the error in the parentheses is less than \(1/1000\): it is bounded by \(3\cdot8012^2(9/10)^{3248}\). Write \(C=139/3-1/1000\). We would need \(N(N-B)\ge C(57/u)^4\), but the left side is increasing in the remaining range and at \(8012\) is below \(199965\), whereas \(C(57/u)^4>209625\). This proves \(N\ge8014\).

## 3. Edge-loss corollary for Moore-57

On \(N=3250\) distinct points let \(H\) consist of just the \(M\) Moore candidate edges actually having unit length. It is still \(C_4\)-free and has maximum degree at most 57. Set \(x=m/N,\ y=a/N\). Nonactive centers account for at most two incidences each, so \(2M/N\le x+2(1-y)\). For \(u\le x\le57\) the same finite-term crossing argument uses \(p=u/x>0.1\), and (1) implies
\[
G(x):=\kappa x^3+\tfrac12x(x-1)+\frac{C}{N}(x/u)^4
\ \le\ Ny^2-y.
\tag{2}
\]
Let \(\xi\in(41,42)\) solve \(G(\xi)=N-1\). In fact \(2M/N\le\xi\). Otherwise \(x>\xi-2(1-y)>39\), so (2) applies. Since \(G\) is increasing and its derivative on \([39,42]\) is less than 230,
\[
G(x)>N-1-460(1-y)\ \ge\ Ny^2-y,
\]
where the last difference is governed by \((1-y)(N(1+y)-1)\). This contradicts (2), including \(y=1\). Exact rational substitution gives \(G(2\cdot66877/3250)>3249\) (it lies between \(3249.0115\) and \(3249.0117\)). Thus at most \(66876\) of the \(92625\) candidate edges are realized, leaving at least \(25749\) nonunit.

The arithmetic sidecar from recent [Moore partner budgets](https://github.com/eliottcassidy2000/math/commit/459083bd54ab84fb39e1d895087ebce8d8617ed6) becomes a topological one here: a shared prescribed neighbor consumes a potential circle crossing before the global average is taken. Omitting the marked versus incidental distinction would both reintroduce parallel edges in the auxiliary graph and lose that subtraction.
