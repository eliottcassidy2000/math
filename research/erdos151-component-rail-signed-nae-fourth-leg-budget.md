# Component-phase rail constraints are exactly a signed NAE-four system

2026-12-22. Extends [component phase factor-cycle grammar](https://github.com/eliottcassidy2000/math/commit/27e1711a65e5cad9cddff0a90bb725ee1a0182de), [Abel's factor 2-core reduction](https://github.com/eliottcassidy2000/math/commit/ebb1fc315c03fecd3efe3e8937ef6b2f7d207541), and the earlier [signed width-four occurrence-four closure](https://github.com/eliottcassidy2000/math/blob/fedc1d39b7f54de7e3bffb45f5b2c779f8bd7710/research/erdos151-signed-four-core-closure-thomassen-even-cycle.md).

Let S be a triangle-free set of center vertices in a K4-free host; each exterior link is bipartite. Fix any legal coloring outside S. Give each connected exterior-link component its own Boolean phase, and choose proper bipartite spoke colors with that phase. This satisfies all triangles with exactly one center. For each center-center edge uv, the actual ports are paired spoke literals x_i at u, y_i at v in the component phases, i enumerating common exterior sites. Literals include their proper-color reference signs.

A rail color is compatible with the ports iff no pair of marked addresses i,j has both 00 and 11 across the endpoints. This is EXACTLY the conjunction over all i<j of
NAE(x_i,y_i,NOT x_j,NOT y_j).
Indeed those four literals are all equal exactly in the two forbidden configurations at i,j. Since S is triangle-free, after satisfying these constraints the rail colors can be chosen independently. Thus there is no extra factor graph approximation involved.

Inside one clause, eliminate opposite-sign repetitions as tautologies, and fold same-sign repetitions. Width 2,3,4 are the only remaining possibilities (the two endpoints have separate variables). This compilation preserves feasibility even with arbitrary overlap topology or many factors of degree three and higher in their incidence graph.

## A sufficient exact fourth-leg tariff
For every surviving signed clause C of width w<=4, append 4-w fresh variables in all their 2^(4-w) sign combinations, unique to that clause. A nonconstant original word satisfies every appended NAE regardless of fresh assignments; a constant original word fails the choice of signs aligning every fresh literal to that constant. Thus the resulting width-four formula is equivalent. Every old name gains occurrence weight 2^(4-w), and each new name occurs 2^(4-w)<=4.

Define the tariff at each original component phase e by
T(e)=sum_{C containing e} 2^(4-|C|),
with clauses simplified first (and identical clauses may be deduplicated). If all T(e)<=4, the signed four-uniform occurrence-four satisfiability theorem applies: Hall matching followed by propagation from unmatched vertices or a weighted even cycle in a saturated terminal SCC. The latter is the [Thomassen weighted even-cycle theorem](https://doi.org/10.1090/S0894-0347-1992-1135027-1) as used in the cited width-four proof. Reconstruct the legal physical spokes and rail edge colors. This is a sufficient certificate for arbitrary-size networks, with no factor pseudoforest condition.

## Particularly transparent three-page sufficient class
Assume each port has at most THREE exterior sites and all sites of a given exterior-link component on that port are on the SAME bipartite shore. Then any pair within one component makes the corresponding clause tautological, and every surviving clause has width exactly four. If a component touches a port at k of q sites, at most k(q-k) surviving clauses at that rail use its phase. For q<=3 this is at most two. Hence if every component phase touches at most TWO relevant rails (where its phase shares that port with another component), all phases occur at most four times and a selector exists in this frozen extension. No assumption about the center graph's treewidth or cycle interactions other than triangle-freeness.

For general port counts the literal bound sum k(q-k)<=4 over rails still suffices under the same-shore assumption. Opposite-phase repeated marks can be retained with the exact tariff rather than forbidden: same-sign folding produces narrower clauses and their 2^(4-w) cost explicitly measures what is required to lift to a uniform four-variable problem. For example a genuine width-two signed incompatibility costs four occurrences by itself, a width-three one costs two.

This theorem is only a sufficient width/occurrence budget. It does not show every degree-nine host supplies the same-shore or per-component incidence conditions, and actual center triangles would couple the eliminated rail colors. It is an exact algorithmic and structural bridge between phase networks and the separate signed NAE/Pfaffian/Hall route to #151, not a claim of full #151.

## Archive lenses
[Single-mark clone triangle NAE](https://github.com/eliottcassidy2000/math/commit/b2b0bd4365fe5f59dc88e444225da7f05682b9f1) retains an actual local binary clause rather than a scalar bank.
[Reciprocal tariff and fourth-leg padding](https://github.com/eliottcassidy2000/math/commit/508e14d5226b463744fc76e198d79dac67e72e5a) supplies the matching-based global closure; here input constraints come from opposite pairs of exterior addresses rather than literal high-page triangles.
The peer factor-core theorem above is the binary-projection view; this four-literal description solves a larger-core class without needing a binary factor projection.
