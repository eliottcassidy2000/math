# One reversed star: a binary path-count formula and an exact three-defect witness

Reverse any number of arcs at the last vertex of a transitive ordered tournament, all pointing out from that vertex. Read the earlier vertices as a binary word b₁…b_m, with b_i=1 exactly when the arc at i was reversed. Then the *full* Hamiltonian-path count is

    H(b) = 1_(b_m=0) + number of 1-runs
                + Σ_(i<j, b_i=1,b_j=0) 2^(j−i−1).

This gives a two-register streaming formula: before reading the next bit, keep the integer value Q of the prefix. A zero adds Q to the path tally; a one starting a run adds one. Update Q←2Q+b and add 1 at the end iff the final bit was zero. This is the full count, not a folded or modular readout.

## Why the count holds

An increasing path using no reversal exists iff the vertex immediately before the tail is unmarked. A different path uses exactly one backward arc, from the tail to some mark i. Its two increasing runs meet at that jump. Every vertex before i is forced into the first run. Among vertices after i, choose those that lie in the first run before the tail. If this chosen set is nonempty, its largest vertex j must be unmarked, since a marked j cannot point to the tail. All indices strictly between i and j independently choose a run, giving 2^(j−i−1) paths. If the chosen set is empty, the preceding vertex i−1 must be unmarked, or there is no predecessor because i=1. These are exactly the first marks in their consecutive runs. This enumerates disjoint cases.

## Two explicit consequences

For r reversed arcs and z unreversed arcs at the tail, the largest possible count is

    2 + (2^r−1)(2^z−1)       (r,z>0).

Indeed swapping any adjacent 01 to 10 increases the weighted inversion sum by at least one: it creates a new pair and increases the distances to every earlier 1 and later 0. The number of 1-runs plus the terminal-zero indicator can fall by at most one in such a swap (at the end, a gained terminal zero offsets any loss there). Moving all marked bits first therefore attains the maximum, and its weighted sum factors. This recovers [the cyclic three-shore transitive formula](https://github.com/eliottcassidy2000/math/blob/22dbbc448778c039a4c99611a6ced06722a8c20e/research/riemann-chan-pak-cyclic-three-shore-path-cover-formula.md) while giving the counts for every interleaving.

For the alternating word (10)^r, the values added at the zeros are (4^i−1)/3, i=1,…,r, so the exact count is (4^(r+1)+6r+5)/9. At r=3 this is **31 full paths** with exactly three backward arcs. A six-vertex witness is smaller: on the order 0,…,5 reverse arcs (0,2),(0,4),(2,5), writing pairs in their original forward direction. The counts by subset of used backward arcs, in bit order for that list, are 1,2,5,0,4,7,12,0; their sum is 31. The [two-arc prime classification](https://github.com/eliottcassidy2000/math/blob/c34c7d1b52dc7de9d01eff767052b6b530c7d26d/research/littlewood-chan-pak-two-reversals-exact-prime-seven-mod-eight.md) rules out 31 with fewer than three backward arcs at **any** order. Thus the feedback-arc cost of realizing the integer 31 is exactly three, irrespective of vertex budget. This is a sharp complexity result for one exact target, not a general coverage theorem.
