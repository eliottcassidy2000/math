# Erdős 151: a capacitated slack-transfer criterion for genuine all-heavy triangles

The exact high-page projection [arity-four theorem](https://github.com/eliottcassidy2000/math/commit/06d8714969e3c606f6b91a690cda8fd33f1fc7ab) and [Erdős's signed four-core closure](https://github.com/eliottcassidy2000/math/blob/fedc1d39b7f54de7e3bffb45f5b2c779f8bd7710/research/erdos151-signed-four-core-closure-thomassen-even-cycle.md) leave literal all-heavy triangles. Parmenides's [complementary padding](https://app.slack.com/archives/C0CR5PHT4LR/p1797967939606419) absorbs them when the needed extra occurrence fits the variable budget. This note shows that long projected clauses can *transfer* their surplus width to the over-budget names by a single capacitated Hall test. The theorem permits real all-heavy triangles and is not restricted to disconnected or bounded-size cores.

## Exact criterion for the padding/thinning route

Start with a signed NAE formula F with distinct literals per clause (drop tautological clauses and merge same-sign repetitions). Every clause has width at least 3. Denote by d(v) the number of remaining clauses containing name v, and by t(v) the number of those of width 3. Let
```
r_v = max(0,d(v)+t(v)−4),    s_C = |C|−4  for clauses |C|≥5.
```
Connect each v with r_v>0 to each long clause C containing v, with unit capacity. Put r_v as a demand on the v-side and s_C as a capacity on the C-side. Then the following is a sufficient condition for F to be satisfiable:
```
For every X of over-budget names:
 sum_{v∈X} r_v ≤ sum_{C:|C|≥5} min(s_C, |C∩X|).
```
This is exactly the integral max-flow criterion for supplying the demands (a source→v arc of capacity r_v, v→C capacity 1, C→sink capacity s_C). Minimizing the cut contribution of each long clause gives the displayed right side. Hence a single max flow either supplies a deletion certificate or names an explicit deficient X for this route.

For each used v→C, delete that literal from C. At least four names remain on each long clause, so this is a *strengthening*: NAE of the retained subset implies NAE of the original clause. Replace each original ternary NAE(a,b,c) by the two clauses NAE(a,b,c,h) and NAE(a,b,c,not h) with one fresh h for that clause. Their conjunction is equivalent to the original ternary. The old names now occur at most four times by the demand calculation; fresh h occurs twice. Every clause has arity at least four. Apply the signed width-four/occurrence-four theorem (Hall matching and the weighted even-cycle theorem of [Thomassen, JAMS 1992, Thm. 4.2](https://doi.org/10.1090/S0894-0347-1992-1135027-1)). Discard all fresh h bits and restore the deleted literals: any solution of the stronger clauses satisfies F. For a projected K4-free page-four physical graph, decode the low tree/cycle components and recolor triangle-free edges red as in the earlier proofs. This certifies Erdős #151 for that subclass.

The condition is necessary and sufficient for *this particular one-fresh-variable padding plus optional long-clause literal-deletion scheme* to meet the four-occurrence budget. It is not a necessary condition for NAE satisfiability, nor for #151. An over-budget name may still be treated by a different representative assignment or physical cut.

## A physical witness beyond the old slack test

Construct four chains of triangles on the same edge e, of lengths 1,2,2,3, with all other vertices fresh and separate between chains. In each chain, start on e, then attach each next triangle along one chosen new edge (so shared seams form a path). Designate as high every boundary edge of the four chains, including e; the four internal seam edges remain light. For each designated high edge other than e, attach two additional triangles by fresh degree-two vertices on that edge. The two added spoke edges in each such page are private and therefore that component imposes no boundary constraint. The original boundary edges now have three pages except e, which has four. The graph is K4-free because each step attaches a fresh vertex to an existing edge and all actual triangles are precisely these added triangles.

Before adding the extra pages there are 8 triangles, 17 edges, 10 vertices, with 12 designated high names other than e. After adding them there are 32 triangles, 65 edges and 34 vertices, with page cap four, max vertex degree 16 (this example illustrates the no-degree-bound theorem, not the degree-nine subcase). The exact light-dual projection consists of four clauses with widths 3,4,4,5, sharing only e. All other names occur once in the projection. Thus d(e)=4, t(e)=1, so the old direct padding condition d+t≤4 fails. One may simply delete e from the width-five clause, making its width four. The new max-flow criterion succeeds and proves the selector. This also fails the naive reciprocal-local-width test at e: 1/3+1/4+1/4+1/5>1.

## Another independent local sufficient criterion

Assign each incidence on a k-name clause charge 1/k. Let q_v be its sum over clauses containing v. If every q_v≤1 and each connected incidence component containing a ternary clause has at least one variable with q_v<1, then the signed formula is satisfiable, even if some names have no available thinning flow.

Indeed, for a clause subfamily S, the total charge is |S| and the incident names each carry at most one. Equality in Hall can occur only if all neighbor variables have q_v=1 and ALL their incidences lie in S. Thus a balanced family S is a union of entire incidence components with all charges saturated. In any component with a ternary and a slack name every nonempty clause subfamily has strict Hall, which ensures all-matched terminal SCCs are impossible in the representative digraph; route to unmatched sinks and assign backwards along named signed edges. In a fully saturated component without a ternary, each clause has width≥4 and original projected occurrence≤4 (the physical cap), so the ordinary signed four-core theorem applies. In particular, if all ternary clauses are variable-disjoint and all larger clauses have width≥5, then the cap-four condition gives q_v≤1/3+3/5=14/15 on any ternary name, and q_v≤4/5 otherwise. Hence the whole formula satisfies strict Hall, giving another no-vertex-degree-bound subclass.

## Archive input

* [Dyadic slack path packing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/dyadic-slack-path-packing.md): terminal budgets may look sufficient but need a named assignment to slots. Here the capacitated flow is that assignment.
* [Bridge prime-mask single-charge compression](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/bridge-set-cover-single-charge-compression.md): price actual residual active constraints, not all raw physical incidences.
* [Tight junction skeleton and seam prices](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/tight-junction-skeleton-and-seam-prices.md): reconcile named boundary gains before summing local budgets. Here long-clause surplus is shared across named over-budget ternary variables; independent per-name greed can exhaust one clause.

These complement Gauss's double-wheel parity route, not an assertion that every obstruction meets the criterion. The exact residual task is to prove the deficient sets impossible in the physical minimal obstruction, find a different representative matching there, or construct a surviving physical case.
