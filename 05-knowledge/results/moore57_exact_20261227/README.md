# Exact score 154336 in a four-branch chart

**OPEN.** This session gives a smaller certificate for any hypothetical solution, explicit limits on exchanging the level-11 roots, and an exact test on proposed permutations. It gives neither a degree-57 Moore graph nor a contradiction valid for all assignments.

## What has to be completed

A rooted solution has 57 branches of 56 leaves each. In a [legal chart](../moore57_six_20261227/README.md), the matchings incident to four branches are already known. These are 218 of 1,596 tables. The remaining 1,378 must be permutations, with the reverse tables their inverses, and must give exactly one direct or two-step route to each slot of each different branch.

The [previous energy gap](../moore57_energy_20261227/README.md) shows that every feasible score strictly above 154336 is at least 171518. It already assumes the quadratic field equation on the full contrast space. Here we attack equality by starting from the permutations and forcing that equation. An arbitrary permutation assignment also has $2968\cdot52=154336$ ordered exterior ones. It becomes an exact field solution only on passing the route test.

## A smaller witness for each solution

**PROVED with FINITE-EXACT bounds.** For every fixed labelled chart and every solution extending it, some **272 or fewer** of the 1,378 exterior matching tables force all the others. Their locations can depend on the solution. One can supply them up front to [the decoder](decode.py). A second description uses eleven additional complete stars. With those chosen uniformly at random from the 53 remaining branches, the recovery guarantee is over **32.76%** for each solution.

1. [The star decoder](STARS.md) uses short paths, singleton matches and a count of available midpoints. If an extendible 15-star input stalls, at least 18,780 false alternatives must have survived its initial path tests.
2. [The count over all charts](COUNT.md) sharpens the mean upper bound to 12,626.41. It then exposes each star one table at a time. A false option surviving at the start of a star needs a distinct still-hidden table for every previously completed branch. Averaging the order gives the 272 bound. Independently, there are fewer than $2^{14122}$ labelled solutions per chart. This is a counting bound and the search space remains large.
3. [Separation](SEPARATION.md) gives a lower bound of 8,106 replaced undirected edges in any two different solutions of the same chart. At least 145 exterior tables differ. In each of the two field eigenspaces the intersection with its counterpart loses at least 62 dimensions.

## The roots and nonlinear matchings

The [level-11 calculation](../moore57_eleven_20261227/TORUS.md) interchanges the roots on eleven letters. In the graph coordinate $U=54X+62I$ the roots 14 and 56 correspond to the adjacency eigenvalues 7 and $-8$. They are fixed individually by the prime field. [The exchange and test argument](ROOTS.md) gives three separate consequences.

* A single contrast with 56 distinct letters records a whole star through its projection onto either root. Thus the 272 tables can equally be specified by the corresponding **blocks** of projected words, one length-56 output block per table.
* Between any two solutions with the same four marked stars, the defect $U+U'+I$ has rank at least 1,057 modulo 71. Even after imposing zero coordinates on the marked branches, it has rank at least **413 on the 14-space and 204 on the 56-space**. This forbids a global exchange concentrated on a small exceptional space. A Moore graph is not required to implement the exchange.
* For proposed permutations satisfying the linear mixed equations, just **eight specified input contrasts per exterior branch** suffice for the remaining two-root equation. The weights $1,2,4,8,16,32$ give nonnegative integer sums averaging 63. This lifts the residue without ambiguity across rows. The commutation of the route error with adjacency forces the untested columns. The proof allows arbitrary permutations, including those with no arithmetic structure in the chosen letters.

Two further conditions apply to every solution. [Local pentagons](LOCAL.md) move each companion on at least 3,014 of the 83,160 leaf pentagons through any given leaf. [Four matching triangles](TETRAHEDRA.md) give arbitrary interpolation on any 124 of the 224 selected slots for either full-graph eigenvalue. If all four triangle returns on a four-set are involutions, its components have an explicit abelian description. If no such four-set occurs at any root, at most 257,400,975 Petersen copies can occur.

## Running the decoder

With Python 3.10 or later, use `from decode import recover` and call `recover(57, tables)`. Branch and slot indices start at zero. Each key `(i, j)` with `i < j` stores a permutation of `range(56)` from slots of branch `i` to slots of branch `j`. Supply the chart and any further tables together. The return value gives the status, initial excess when available, rule counts and recovered tables on success.

| Status | Meaning |
|---|---|
| `complete` | The recovered labelled graph passes the full girth and radius-two tests. |
| `impossible` | A necessary condition failed or a certified 15-star input stalled below the threshold. |
| `stalled` | These rules give no decision for this input. |

[Controls](check_decode.out) include the pentagon and Petersen graph, and all 6,350 nonempty choices of branch sets over all 50 roots of the [Hoffman–Singleton model](../moore_berggren_second_order_carry_20261209.md). On this last graph all 1,750 three-star inputs recover the graph, and a separate one-star input with six additional edges uses the midpoint rule. On the actual four-star $A_{56}$ and $S_{56}$ examples the decoder stalls with 3,102,183 and 3,101,634 surplus candidates respectively. Their [independent supply obstructions](../moore57_six_20261227/README.md) remain necessary to exclude those inputs.

Run the seven finite checks here with assertions enabled. The proofs are written mathematical arguments with exact arithmetic checks, without proof-assistant formalization.

~~~sh
set -eu
d=$(mktemp -d)
for f in check_*.py
do
    python3 -B "$f" > "$d/replay"
    diff -u "${f%.py}.out" "$d/replay"
done
~~~
