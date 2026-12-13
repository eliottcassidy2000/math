# Paid sunflowers cap repeated high-codegree spoke signatures

Use the [two-root spoke atlas proof](https://github.com/eliottcassidy2000/math/commit/75e70be60dc5a2b72671eab2b989d8fd9b36ed41) and the [wedge retirement ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/a399ead7f81cfa92b14353c94699b4553bfb1ae8/abstract-concepts/old-wedge-retirement-and-high-codegree-diagonals.md). Here many candidates share the same root, so a single retired root page can clear a witness for many spokes. This gives a bound on repeated whole witness sets, not just on distinct sets.

Fix two nonadjacent roots u,v in a one-page graph. For each common neighbor w, let a_w be its unique partner in the link matching of v. The tips a_w form an independent set in N(v)−N(u); they are distinct. Write E_w=N(u)∩N(a_w) minus {w} for the extra witnesses of the missing edge u a_w. Every E_w lies in N(u)−N(v), since a_w's only neighbor inside N(v) is its link partner w.

**Paid sunflower lemma.** Let s candidates have extra witness sets of the form P∪Q_w, with a fixed core P and with the Q_w pairwise disjoint and of size at most one (zero petals allowed). Then there is a legal cap-two repair with net gain at least **s−4|P|**. The high-codegree candidates in a repeated-signature family are the special case Q_w=∅.

For each vertex p in P, pay for the whole old triangle containing up. There are at most |P| different triangles to delete. This clears the selected extra witnesses and costs at most 3|P| edges. No surviving old edge loses its page, since the old triangles partition the edges. The common witnesses w are independent, so each paid triangle contains at most one of them. Thus at most |P| candidate primary pages are lost at the root. The other arm a_w w lies in the v-triangle, and cannot be in a deleted u-triangle because u is not adjacent to a_w. For each surviving candidate, the remaining witnesses are w and at most its single petal. Primary witnesses are all distinct; the remaining petals are distinct and disjoint from the primary set. Hence the new spokes do not double-charge a root edge; their other old edges are distinct because the tips a_w are independent. No triangle uses two inserted spokes. Inserting every surviving candidate proves the bound. If two core vertices belonged to the same paid triangle, charge the actual number of paid triangles rather than |P|.

**Bounded-gap consequences.** If g is the gap from the old graph to the cap-two maximum, then:
- an extra witness set of any fixed size j is repeated at most g+4j times for the same two roots;
- among candidates with exactly two extra witnesses, for a fixed extra witness p at most g+4 distinct other witnesses can occur. Pick one candidate per second witness, pay the core {p}, and all surviving petals are distinct.
- the simple graph of the two-extra witness types for that oriented root pair has maximum degree at most g+4 and each edge type has multiplicity at most g+8. This bounds local congestion without excluding a large matching of disjoint witness pairs.

As a control, if the common core is empty the proof reduces to the unconflicted one-sided insertion move. If all extra witness pairs are disjoint, the paid core route can give no such gain; the new constraint should not be applied to that case. The general Erdős #600 gap remains open.

## Several profitable cores can be charged together

For a fixed oriented root pair, let m(E) count occurrences of an exact extra-witness set E. Pay the union of all cores E with m(E)>4|E|. Every selected candidate's extras disappear, so no new spoke conflicts through an extra witness. The number of lost primary pages is at most the number of paid triangles, and overlap can only lower that number. Hence
`Σ_E (m(E)−4|E|)_+ ≤ g.`
This is stronger than bounding each repeated signature separately: at most g types can be repeated more than four times their size.

For the simple graph H of two-extra witness types, select vertices of degree at least five that have pairwise disjoint closed H-neighborhoods. At each selected center p use one candidate per incident type, and pay its old root triangle. The chosen type sets are disjoint and the residual petals lie in disjoint H-neighborhoods. Extra vertices cleared accidentally by a different payment neither cost an additional triangle nor introduce any new conflict. The same proof gives `Σ_p (deg_H(p)−4)≤g` for every such packing. Since Δ(H)≤g+4, a greedy distance-two packing has size at least the number of degree-≥5 vertices divided by 1+(g+4)². Thus in a bounded-gap host, each oriented root pair's two-extra graph has only O_g(1) vertices of degree above four. Neither statement rules out a large bounded-degree remainder.
