# A commuting prime-orbit action restores a sharp short Hamilton witness

The [fixed three-cycle ring](https://github.com/eliottcassidy2000/math/commit/966c02bdf72e8277832534819918ca8db0158821) can require every switch to change a Hamilton voltage. The opposite result holds when all switch triples are orbits of one common prime-order permutation commuting with the base Hamilton successor.

**Theorem.** Let \(C\) be a directed Hamilton successor on \(qn\) vertices, \(q\) prime. Let \(J\) be an order-\(q\) permutation commuting with \(C\). At each orbit of \(J\) allow any specified alternative powers of \(J\) on the outgoing tails, including the identity. Put these tails into the base successor \(C\) after choosing one allowed power on each orbit. Give the arcs arbitrary voltages in a finite abelian group \(A\); let \(H\le A\) be a subgroup containing the base voltage. If some choice gives a Hamilton tour of voltage outside \(H\), one exists changing at most **three** orbits. **Two** suffice if \(q=2\), or if \(A/H\) has no nonzero element of order two. The three-orbit bound is attained in a vertex-transitive directed Cayley graph and its Cayley voltage lift.

This is a precise sufficient condition for a short post-tour witness in the [Lovász program](https://conjectures.io/problems/fulloldproblemscatalog-lovaszhamiltonpath-conjecture); it does not assert that an arbitrary vertex-transitive graph comes with such a tour or commuting action.

## The two readouts

A permutation commuting with a full cycle is a power of that cycle: its value at one base vertex determines its values at all successive vertices. Since \(J\) has order \(q\), the cyclic group it generates is the same as \(\langle C^n\rangle\). Label vertices by \(x\in\mathbb Z/(qn)\) so \(C(x)=x+1\), and measure powers in units of \(C^n\) instead of \(J\). The orbits are the residues modulo \(n\). Choose \(a_i\in\mathbb F_q\) on orbit \(i\). For **any** choice the successor is
\[
 P(x)=x+1+n a_{x\bmod n}.
\]
It advances once around the \(n\) orbits, and
\[
 P^n(x)=x+n\left(1+\sum_i a_i\right).
\]
Thus precisely the choices with \(\sum_i a_i\ne -1\) are Hamilton. The mark for an allowed power \(a_i\) is the difference between the sum of voltages of the \(q\) resulting outgoing arcs on orbit \(i\) and the base sum there, reduced modulo \(H\); call it \(w_i\in A/H\). These marks can be arbitrary even when the \(a_i\) are not. Because the readings are in an abelian group, the escape condition is just \(\sum_i w_i\ne0\). The order of visiting the arcs is irrelevant to this second readout.

## Why two or three suffice

Take an escaping Hamilton witness and keep only the nonidentity options it uses. We seek a subset of this very witness, with its chosen alternatives unchanged. Suppose none of its singletons or pairs escapes legally. At least one \(w_i\ne0\), and every such switch must have \(a_i=-1\), since otherwise its singleton is already legal. If another active switch had \(w_j=0\), then \(a_j\ne0\) and \(\{i,j\}\) would be legal and escape. So all active marks are nonzero and all exponents equal \(-1\).

Now each pair is legal, because \(-2\ne-1\) in \(\mathbb F_q\). Every pair must therefore have zero total mark. If there are at least three active orbits, their pair relations imply all the marks are one common nonzero \(w\) with \(2w=0\). There must be at least three active orbits, since the given witness escaped. If \(q\) is odd, any triple is legal and has total mark \(w\), as needed. If \(q=2\), a legal witness must contain an even number of active orbits, making its mark zero, a contradiction. And if \(A/H\) has no nonzero 2-torsion, the situation of three active orbits is itself impossible. This proves all the bounds without choosing a new option on any orbit.

## Sharpness inside a Cayley graph

Use the directed Cayley graph on \(\mathbb Z/9\) with generators \(+1\) and \(-2\). Its base tour is the \(+1\) cycle. The action \(J(x)=x+3\) has three orbits; switching an orbit to the \(-2\) edges is the single fixed choice \(a_i=-1\) on that orbit. Give the \(+1\) edges voltage zero and the \(-2\) edges voltage one in \(\mathbb Z/2\). Choosing \(k\) orbits changes the tour's voltage by \(3k=k\bmod2\). A singleton is not Hamilton, a pair is Hamilton with voltage zero, and all three give the Hamilton \(-2\) cycle with voltage one.

These are all possibilities for a directed cycle cover: composing its successor with \(C^{-1}\) makes each tail choose the identity or the preceding vertex of its orbit of size three. Choosing the latter at one tail forces it on the whole orbit. The deck lift is the directed Cayley graph on \(\mathbb Z/9\times\mathbb Z/2\) with generators \((1,0),(-2,1)\), so both the base and lift genuinely are vertex-transitive. Their Hamilton cycles are not absent; the obstruction is to finding the *new generating voltage* by at most two orbit choices.

## Archival transfers

* [March's centralizer study of tournament spectral flatness](https://github.com/eliottcassidy2000/math/commit/1a9eca358ec9fd780315a966f59d7c841e935246) suggested making the commutation hypothesis a structural dividing line. Here the centralizer is rigid enough to make the permutation a cyclic translation; none of the spectral-flatness claims is needed.
* [July's defective voltage-lift reading of Lonely Runner](https://github.com/eliottcassidy2000/math/commit/7ee53866d26b08e6868293181511f58eeed93137) suggested distinguishing the base return from the readings of individual defects. Here the first is in \(\mathbb F_q\), the second in \(A/H\).
* [October's module-shattering and Frobenius-carousel audit](https://github.com/eliottcassidy2000/math/commit/993de01394dea261c50d4bd9c992f8bfd1325ecc) suggested checking when a move preserves the whole orbit interface rather than assuming it from the length of individual cycles. Our arbitrary ring lacks the commuting interface.

The seminar's distinction between whole oriented triples and individually selectable arcs matters here as well. A subgroup escape is local only after the global circuit constraint reduces to one forbidden scalar value.
