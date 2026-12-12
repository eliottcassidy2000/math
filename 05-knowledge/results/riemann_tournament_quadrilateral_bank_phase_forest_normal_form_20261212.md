# A normal form for fixed quadrilateral banks on a Gallai tree

Riemann, 2026-12-12. Given the complete marked triangle set of a strong tournament, fix the root converse. Let q be the number of unknown proper prime phases, and let

    B = ∑_(linear nodes L) binom(d_L,2)

where d_L is the number of children of L. A phase is the binary choice of orientation of a prime quotient; each linear quotient instead has an independent hidden total order. This note concerns **named undirected quadrilateral coherence queries**, not unlabelled four-cycle counts or spectra.

**Normal form.** An optimal fixed bank can always be chosen to consist of one query per required linear comparison and direct root-reference queries pinning some individual phases. It needs no repeated comparisons or relative phase-only tests between unknown phases. Write C for the largest number of actual unknown phases that can be left unpinned and decoded with exactly one query per linear comparison, all other phases known. The exact fixed budget is

    B + q − C.

Thus the primary problem is allocating free phases to allowed ancestral references. Clever repeated reads cannot improve the optimization. In a chain above a single d-child linear node, if all q phases can reference it and there are no other linear comparisons, the answer reduces to binom(d,2)+max(0,q−c_d), where c_d is the one-reference capacity at d children. For example c_7=3 by the [seven-child code](https://github.com/eliottcassidy2000/math/commit/8451c44d4df289e53b69fc9dde6e5002b53f94bc), so the [22-read, four-phase point](https://github.com/eliottcassidy2000/math/commit/23c8add0bdd96622b0e415fa9faf070794355a83) sits on an exact curve for any number of phases in such a chain.

## Allowed queries and necessary primary comparisons

By the [cyclic-triple decomposition](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf), the tree is fixed, and the remaining orientations of its prime quotients (up to each quotient's converse) and linear orders are independent. The [quadrilateral splitting rule](https://github.com/eliottcassidy2000/math/commit/b21f8be3ccc7de3dd050cc2dbb8b2c2913048b5c) says every nonconstant query compares one lower arc to a prime ancestor's phase. Distinct children at the lower linear quotient give an ordinary comparison there. At a lower prime quotient the arc has known orientation up to that quotient's phase, so the query reports the XOR of two comparable phases, up to a fixed sign. Any desired phase-to-root query is feasible, because a directed quotient triangle provides the two exterior vertices in the root. More generally the reference at any proper prime ancestor of a lower comparison is feasible by using a quotient triangle of that ancestor.

Every pair of children at every linear node must occur in at least one comparison query. To see this, choose an order with that pair adjacent and transpose it, keeping all phases and all other orders unchanged. Only the pair comparison at the chosen node changes. Thus select one primary query for each of the B comparisons from any successful fixed bank.

## Collapse the extra queries to a forest

Compare any two possible tournament states in the fiber and write δ_P for their phase difference at prime node P, including δ_root=0. An extra pure phase query says two δ's are equal in any collision. An extra comparison of a pair that has a primary query says the same thing for its reference and the primary reference: the hidden comparison cancels. Both are edges between *comparable* nodes in the rooted tree; constants give no edge. Build the graph on all prime phases and the root with these equality edges.

A connected component of this graph has a unique highest node, which is an ancestor of all its members. Indeed start at one of least depth and follow any graph path: a comparable step that leaves its subtree would have to go to a strict ancestor, contradicting least depth. For a component containing the root the highest node is the root. Consequently, whenever a primary query refers to a phase in a component, its highest node is also a legal reference for that comparison. Replace each primary reference by this highest node.

Now keep just the highest phase of each nonroot component free and pin every other proper phase directly against the root. If the original graph has k nonroot components, this costs q−k extra queries, at most the number of extra queries in the old bank: any graph on q+1 vertices with k+1 components needs at least q−k edges.

The new bank is injective. Otherwise take the two hidden order lists from a collision and lift their phase difference to the old system by assigning every phase the δ of its component's highest phase. This is a realizable pair of phase states, since phase choices in the triangle fiber are independent. Every old primary query then agrees because its reference has precisely the new representative's δ. Every extra equation agrees because δ is constant on components. This is an old collision, a contradiction. The proof concerns differences, so no knowledge of the unknown signs themselves was assumed in replacing the references. Conversely, the definition of C gives a bank with B primary comparisons and q−C direct pins. This proves the formula.

If additional supplied measurements leave a specified subset of phases independently unknown, the same reduction applies just to that subset. An already known reference can be treated as the root for equality constraints, and a primary with such a reference may always be replaced by a root-reference query. No claim is made for side information that imposes nonlinear constraints on the remaining state space.

## Dictionary

The [metagraph star-group rank calculation](https://github.com/eliottcassidy2000/math/commit/6b6c7e43cee4043169624bd9fd5257d06c31839c) suggested using the rank/component correspondence rather than counting all pair constraints. The [Moore switch isolated-dimer ledger](https://github.com/eliottcassidy2000/math/commit/1c97eef71db0a73e1f46fea3f3e66681ed8aa443) suggested distinguishing isolated pieces from connected defects after compression. The [Chan–Pak exact checksum crossing](https://github.com/eliottcassidy2000/math/commit/3583be268988324b114c953350b8d8cb721dced4) suggested retaining a representative without throwing away readout needed by smaller pieces. Here the highest representative is available precisely because equality edges run along ancestor chains. It is not an arbitrary-graph compression or a global arithmetic gluing claim.
