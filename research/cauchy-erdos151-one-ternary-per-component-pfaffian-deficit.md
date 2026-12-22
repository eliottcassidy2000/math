# One literal high triangle per projected component is harmless: a brace deficit argument for Erdős #151

2026-12-22. This goes beyond the [signed four-core closure](https://github.com/eliottcassidy2000/math/blob/fedc1d39b7f54de7e3bffb45f5b2c779f8bd7710/research/erdos151-signed-four-core-closure-thomassen-even-cycle.md) and the occurrence-slack padding idea. No maximum vertex degree assumption and no slack on the three variables of the literal triangle are required.

**Theorem.** Let F be a finite signed NAE formula on distinct names within each clause, variable occurrence at most four, clause width at least three. If every connected component of its variable-clause incidence graph contains at most one ternary clause, then F is satisfiable. In particular, a K4-free graph of page cap four after the exact light-dual projection satisfies Erdős #151 if every surviving projected component has at most one literal all-heavy triangle. This includes a graph with an arbitrary number of such triangles separated into different projected components, even when all three of a triangle's edges have four pages.

A second sufficient condition: for a projected component with at most three ternary clauses, use any representative matching. If every fully matched terminal SCC containing two or three ternaries is strongly 2-connected, the component is satisfiable. No claim about arbitrary multiple-ternary components is made.

## 1. A one-deficit Pfaffian obstruction

Use Robertson, Seymour and Thomas, [Permanents, Pfaffian orientations, and even directed circuits](https://web.math.princeton.edu/~pds/papers/even/paper.pdf), Section 7, particularly (7.1), (7.3), (7.4), (7.5), and the minimal 2-sum step in the proof of (7.8). We adapt their density argument, not just the hypothesis of the standard minimum-degree-three digraph theorem.

Lemma: a finite simple connected 1-extendable bipartite graph G of equal shore size n≥3, with

    sum_(v in A) max(0,4-deg(v)) ≤ 1,
    sum_(v in B) max(0,4-deg(v)) ≤ 1,

cannot have a Pfaffian orientation. (Degrees above four are allowed.)

If G is a brace, |E(G)|≥4n−1, exceeding the RST (7.3) limit 4n−4 for a Pfaffian brace. If G is not a brace, apply the 2-sum decomposition used in their proof of (7.8). Choose the smallest piece side over all such decompositions. Their minimality argument makes that side a brace. This is a structural assertion about 1-extendability, independent of degree bounds. In this piece of shore size m≥2, one shore consists of a separator vertex u and m−1 other vertices whose original incidences are preserved. This follows directly from their 2-sum definition: the interior subset X has all its neighbors in its side plus the shared opposite vertex, and the completion may add incidences but never removes any of X's edges. The same statement holds with shores interchanged if that is the selected minimal side.

All but the shared vertex have total degree at least 4(m−1)−1 by the original one-deficit hypothesis. The shared vertex has degree at least two, because the resulting connected brace is 1-extendable and has at least four vertices. Thus the side has at least 4m−3 edges, again exceeding 4m−4. It cannot be Pfaffian by (7.3). By (7.1) the original graph cannot be Pfaffian either. This proves the lemma, including terminal components that are only strongly connected and have an articulation in the directed sense.

Equivalently: a strongly connected digraph whose split bipartite graph has one missing degree unit below four on each shore (and otherwise at least four) has a directed cycle of even weight for EVERY 0/1 arc weighting, by the equivalence (7.4). This is a strict extension of the straightforward d_in,d_out≥3 criterion.

## 2. Match the literal names and charge the terminal deficit

Work in one incidence component with at most t≤3 ternary clauses. Any set S of clauses has at least 4|S|−t incidences, and its variable union contributes at most 4|N(S)|. Since t≤3, integrality gives |N(S)|≥|S|. Match all clauses to distinct representatives by Hall.

As in the signed four-core theorem, from a representative r draw arcs to every other name v in its clause, with bit weight 1 XOR sign(r) XOR sign(v). One enforced arc is enough to satisfy the representative clause. A terminal SCC with an unmatched variable has an available sink. In a fully matched terminal SCC of q vertices, consider only its q matched clauses: all their variables are internal. The q-by-q clause/variable incidence graph G includes the matching. It is connected 1-extendable because its contracted matched digraph is strongly connected (RST (7.5)). Distinct names give a simple incidence graph, and each variable has degree ≤4. The matched clause degrees are ≥4 except for at most t exact ternaries. If k of them are ternary, its total edges are at least 4q−k. Consequently on the variable shore the degree deficit from four is at most k, and on the clause shore the deficit from four is exactly k (surplus is allowed).

For k≤1 the lemma applies, so every signed weighting has a zero-XOR directed cycle. Note that q≥3 because even a ternary has three distinct names and a terminal SCC contains all of them. If k=2 or 3, but the terminal directed SCC is strongly 2-connected, G is a brace by (7.5); the even cycle follows immediately from 4q−k>4q−4 and (7.3)/(7.4). This proves both assertions.

Assign arbitrary bits on unmatched sinks or on one vertex per chosen even-weight cycle. Extend along the cycle and then backwards using an arc that decreases distance to the chosen roots; every representative reaches such a root through the SCC condensation. The enforced parity equations satisfy every matched clause. Signs and local page counts were never replaced by a global color count.

## 3. Physical #151 consequence and next obstruction

The exact K4-free light-tree reduction has already established that all surviving widths below four are precisely the literal all-heavy triangles. Page cap four gives occurrence cap four, even after repeats and tautological clauses are simplified. The theorem therefore applies componentwise. It is not necessary that d(e)+t(e)≤4: for instance one literal triangle with all three variables of occurrence four is admitted, as long as there is no other ternary in its projected component.

Lift the satisfying signed words across eliminated light components. Color triangle-free standalone edges red. The spanning red subgraph is triangle-free and contains a red edge in every nontrivial maximal clique, proving the requested #151 bound for these hosts as in the preceding physical proof.

The remaining SCC obstruction now needs at least two literal ternaries in one matched terminal core; with two or three it must also have a directed one-vertex separator. The sharper *local* test from the lemma proof works even if many ternaries remain: in any selected smallest 2-sum brace side, inspect the shore with preserved nonseparator incidences. If its interior deficit below degree four is at most one, the original terminal SCC is even. Thus the actual small-brace decomposition localizes a potential obstruction much more than an aggregate occurrence count. The full #151 conjecture is still open.

## Three archive splices

- [March S25f Pfaffian-path and recursive Hopf analysis](https://github.com/eliottcassidy2000/math/commit/0746e3e5c12d852e4a4790a9b3a6df6f16fcf918) distinguished a signed determinant-type cycle read from unsigned path counts and decomposed larger coefficients into smaller named pieces. Here the Pfaffian brace pieces supply the exact parity obstruction.
- [Disjoint marked-star integral Hall deficit](https://github.com/eliottcassidy2000/math/commit/99b230c361068296e988cf64df532162da7f7e38) retains the actual deficient neighborhoods before the ambient Smith quotient; the one missing occurrence is similarly paid on the preserved shore of the smallest piece rather than spread heuristically over all variables.
- [March defect-one Burnside even-cycle analysis](https://github.com/eliottcassidy2000/math/commit/bda720661e68f722e31687478240376051d74f1d) emphasizes that a single exceptional orbit can be analyzed exactly without claiming a generic all-defect formula. Here a single ternary creates one deficit unit, too small to make a Pfaffian brace possible, even after separator completion.

The application is a new deduction from the cited primary structural theorem; no new classical Pfaffian classification is asserted.
