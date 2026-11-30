# Read closing arcs in the right order, or reroute them through two portals

November 30, 2026. Follows [the fresh closure cube](../amm_fresh_hamilton_closure_cube_20261130/README.md). Results concern prescribed Hamilton words and their closing arcs, not the total number of unmarked Hamilton cycles.

## 1. When reordering alone works

Take a compatible family of prescribed labelled Hamilton paths P_i, with distinct unordered endpoint pairs c_i. Assume none of the c_i was previously exposed. When visiting i, certify its interior arcs first, then query c_i. In the **deferred-exposure model** (where one can distinguish an unknown arc from a known but unqueried consequence), place a dependency i→j whenever c_i is an interior arc of P_j. The valid orders for querying every c_i before it is exposed elsewhere are exactly the topological orders of this graph. Necessity: visiting j before i would pre-expose c_i. Sufficiency: every other frame that could pre-expose c_i is downstream of i and therefore visited later. Repeated closing pairs cannot give two fresh queries. If all paths are promised in advance, any of their interior arcs are already known from the promise, regardless of chronological order.

For example, the words 0123 and 1302 have closing pairs 03 and 12, respectively, and each needs the other's closing pair as an interior arc. Their compulsory directions are compatible, but neither can be queried first in this model. A topological order is also weaker than genuine independent bits: if a later mandatory frame *requires* a direction of an earlier queried arc, the opposite outcome destroys the later frame. A convenient rule with menus is to use a frame that avoids all still-unqueried closers and agrees with earlier outcomes. For a fixed underlying orientation, eligibility is monotone in the revealed set, so any choice of an eligible request preserves feasibility of finishing (move it to the front of any feasible remaining order). If a schedule must work for all future outcomes, test both values of each queried bit. The next example has genuine value-dependent rerouting.

**Six-vertex fork.** With lexicographic unordered pairs on labels 0,…,5, orient all arcs increasingly except 02 and 05, and leave 13 and 25 free. The first word is 124503, whose closing pair is 13. If 1→3, use the second word 201345; if 3→1, use 203145. Both start at 2 and end at 5, their common closing pair is 25, and neither uses it. Moreover there is no single path starting at 2 and ending at 5 that works in *both* 13 branches: avoiding 13, the predecessor of 1 must be 0, and the predecessor of 0 must be 2. After 201, reaching 3 and 4 fails either on 13 or on 4→3. The replay checks this directly enumerating all 24 interior orders. The first bit therefore chooses a later witness without choosing the later bit's value or polarity.

## 2. One spine and two portals eliminate all encounter-order conflicts

**Two-portal lemma.** Suppose a partial orientation contains a directed Hamilton spine v_1→…→v_m, m≥3. Add vertices x,y with fixed arcs:

- x→v_i for i<m, and v_m→x;
- v_i→y for i>1, and y→v_1;
- x→y.

This contains the directed spanning cycle x→y→v_1→…→v_m→x. For every i+1<j, use the word

    v_j, v_(j+1), …, v_m, x, v_(i+1), …, v_(j−1), y, v_1, …, v_i.

It is Hamiltonian on the extended board. To derive it, first walk the backbone cycle from v_j to v_i through x→y, then replace x→y with the omitted interval from v_(i+1) to v_(j−1). The new entrance cannot land at v_m, and the exit cannot start at v_1, precisely the two exceptions in the portal rules. The word uses only spine arcs and portal arcs, irrespective of how any nonconsecutive pair on the spine is oriented. Its closing bit is exactly v_i→v_j. Thus all unprescribed nonconsecutive pairs can be queried in **any** order, and every outcome leaves every later frame intact. Distinct selected cycles, when present, are genuinely distinct: each uses only its own nonconsecutive spine edge.

On n=m+2 vertices without further prescriptions this gives (n−3)(n−4)/2 independent bits, leaving only 3n−6 fixed edges. The elementary upper bound is (n−1)(n−2)/2, since even one spine consumes n−1 pairs. In particular L independent Hamiltonian closing bits now need only sqrt(2L)+O(1) vertices, improving the preceding O(L^(1/4)) excess. More precisely, for L≥1, if N0=ceil((3+sqrt(1+8L))/2) is the elementary lower bound, N0+2 vertices suffice. All completions are strong.

## 3. Arbitrary requested pairs and existing prescriptions

Let D be any consistent partial orientation on a set of original vertices, and S any set of still-unprescribed pairs that must remain independent closing bits. In the safe digraph on the originals, omit both directions on S; on every other pair insert the direction prescribed by D, or allow either if unprescribed. Let k be the least size of a directed path cover of the originals in the safe digraph (singletons are allowed). The definition is exact; computing a minimum cover is not needed to run the construction with any available cover.

**Reset theorem.** At most k+1 extra vertices suffice to preserve every original prescription and give every pair in S a Hamilton frame avoiding *all of S*, independent of encounter order. To see this, concatenate the k paths, inserting a new bridge vertex between consecutive paths. Prescribe the two spine arcs around each bridge, so no requested pair was used on the resulting spine. Add the two portals. Any pair in S is nonconsecutive because the spine avoided S; apply the two-portal word. Cases with no requested pair are vacuous. If the spine has just two vertices, no nonconsecutive pair is requested; for a requested pair and at least two originals the construction's spine has at least three vertices.

Conversely, a simultaneous realization of nonempty S with t extra vertices and fixed frames valid for both values of *every* requested bit needs t≥k−1. Take any one such Hamilton frame and delete the new vertices: its pieces are at most t+1 disjoint directed paths of the safe digraph. Therefore the universal reset is within two extra vertices of the optimum under this simultaneous fixed-frame requirement. The same lower bound holds for an adaptive schedule whose first request must be witnessed without exposing any of the other requested bits: its first frame must already avoid all of S. Neither lower bound assumes acyclicity of D. Earlier prescribed arrows are untouched, although old Hamilton paths on the smaller vertex set are not asserted to stay Hamilton paths on the enlarged set.

The construction fixes the frame direction by the chosen spine order. A requested unordered edge still has either independent assignment, and the readout can always be complemented. Being required to traverse an arbitrarily preassigned path from one specified endpoint to the other is a stronger problem; this reset does not claim that.

## 4. What this buys for the guarded AMM composition

The previous model recovers exact fair outputs by ranking words within one (weight, Collatz carry) cell. That needs genuine fresh bits even when the buffer must grow and earlier bits have already been committed. The two-portal reset means that a fresh block of L such edge bits can be installed on a single spine with only constant-order overhead over the information bound; earlier path requirements can be included as fixed data when building a larger reset. The six-vertex fork is the alternative when one wants to keep the board size and can choose the witness after seeing a bit. Neither freedom erases the arithmetic carry requirement. Reordering a read schedule does not change the endpoint classes of the Collatz words; changing the parity word changes its carry and must still pass the guard.

Run node replay.js for explicit dependency witnesses, all nonconsecutive paths on sample spines and finite preassigned-pair resets.
