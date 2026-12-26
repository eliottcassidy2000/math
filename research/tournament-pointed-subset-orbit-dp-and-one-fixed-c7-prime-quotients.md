# The pointed-subset orbit DP reads H/p directly, and ten one-fixed-vertex 7p values

2026-12-26. Answer to the named noninvariant orbit read in the C7 lifting discussion. Extends the [integer invariant packing formula](https://github.com/eliottcassidy2000/math/commit/34e64e25967a2d1898993c3570f3a566dd3cf881) and the [two-fixed-vertex prime pair](https://github.com/eliottcassidy2000/each-problem/commit/7b6e5d88813cefaee7b7eb034328da23995e3b3c).

Let a tournament T on n=pq+f vertices admit the marked order-p automorphism pi (p odd prime), q free p-orbits and f fixed vertices. Assume q>=1. Its group acts freely on full ordered Hamilton paths. Rather than calculate H modulo p² and divide by p, the following DP directly counts H/p, including modulo arbitrary moduli.

## 1. Pointed subsets and exact direct-orbit recurrence

Use states (S,v), nonempty subset S of vertices and endpoint v in S, but retain ONE state per simultaneous pi orbit. For a state orbit O define D(O) as the number of pi-orbits of all ordered directed simple paths with pointed support in O. If S contains a free vertex, pi acts freely on these individual paths; if S contains only fixed vertices each path is fixed.

Initialize D=1 for each singleton state orbit. Process states in increasing size of S. Choose one representative (S,v) and transition to pointed supports (S union {w},w) for unused outneighbors v→w.
- If S contains a free vertex, use every such w once.
- If S contains only fixed vertices, use just one representative from each pi-orbit of such w (all fixed vertices individually).
In both cases add D(O) to the child's orbit-state value for each retained transition; multiple extensions reaching the same child orbit contribute separately. Sum the full-depth orbit values at size n. The result is exactly H/p.

Proof: choose one ordered partial-path representative ending at the representative (S,v) for each path orbit counted by D(O), possible by relabeling. The allowable extensions depend just on the pointed support, not on internal path order. If there is a free vertex in the path, its stabilizer is trivial; two distinct successor vertices cannot give the same extended orbit, since deleting the last site would force the relabeling to fix the original ordered path. This includes the case where the pointed support itself is fixed by pi: the support stabilizer is not the path stabilizer. If all vertices are fixed, the path stabilizer is the entire group, and exactly the successor pi-orbits must be used. Distinct parent path orbits cannot merge under extension, because deleting the last vertex of an extended path recovers its parent orbit. Induction gives the claimed count. The computation works directly over Z/MZ, without modular division, including when M is divisible by p.

The number of actual pointed-subset states is exactly
```
(n 2^(n−1) + (p−1) f 2^(f+q−1))/p.
```
Indeed the total number of pointed nonempty subsets is n 2^(n−1); for any nonidentity group element its fixed pointed subsets require the endpoint to be fixed and the subset a union of free orbits plus a subset of fixed vertices containing that endpoint. There are f 2^(f+q−1) choices. Burnside proves the formula. Each state has at most n successor transitions and only additions after canonical state preparation. In contrast the first-free-vertex marked DP restricts paths but can keep nearly the entire subset state bank. Here the point-state quotient compresses the register itself by almost p, not just its final count.

For a fixed pi action canonical representatives and successor orbit indices can be precomputed once and reused over all tournaments with that action. Build lists by subset size, not numerical mask order: canonical relabeling need not increase the integer mask across an extension. One construction scans each pointed state once and assigns all p of its translates to its representative; store the representative state per orbit and its transition list. In the free-only f=0 case the arithmetic DP has exactly a p-fold state reduction. If f>0 the displayed fixed-state correction must be kept.

## 2. Ten new strong one-fixed-vertex 7p values

Take p=7, q=2, f=1, with shores A=(a_i) and B=(b_i), indices modulo 7, and one fixed vertex c. Let c beat all of A and lose to all of B. Internal outgoing difference sets are the specified skew three-element subsets; cross arcs a_i→b_j iff j−i in S. Both shores are strong since every allowed nonzero constant step generates F7, and nonempty proper S gives cross arcs both ways. Hence the whole tournament is strong (including c via the two shores) and the simultaneous C7 translation is an automorphism.

Scan all eight skew step choices for each named shore, and the 18 nonconstant binary length-seven cross necklaces represented by their minimum cyclic rotation. There are 1,152 such normalized labeled charts. Ordinary exact Hamilton subset DP and inclusive trial division on H/7 give 90 prime hits and exactly ten distinct prime quotients. All ten listed counts are independently checked by the pointed-subset orbit DP above, with **35,112** states rather than 245,760. (15! fits in the exact integer range of JavaScript Float64 for this purpose.)

| A steps | B steps | S | H | prime H/7 | H/7 mod 7 |
|---|---|---|---:|---:|---:|
| {1,2,3} | {1,2,3} | {0,1,2,3,4,5} | 68,442,787 | 9,777,541 | 4 |
| {3,5,6} | {1,2,4} | {0,3} | 80,724,301 | 11,532,043 | 5 |
| {1,2,3} | {1,2,4} | {0,1} | 80,915,149 | 11,559,307 | 4 |
| {1,2,3} | {3,5,6} | {0,1,2,3,4} | 157,084,361 | 22,440,623 | 2 |
| {1,2,3} | {2,3,6} | {0,1,2} | 158,987,759 | 22,712,537 | 1 |
| {1,2,3} | {4,5,6} | {0,2,4} | 159,461,491 | 22,780,213 | 1 |
| {1,2,3} | {1,2,3} | {0,1,3,4} | 196,894,537 | 28,127,791 | 6 |
| {3,5,6} | {3,5,6} | {0,1,3,5} | 197,015,777 | 28,145,111 | 1 |
| {1,2,3} | {2,4,6} | {0,1,3,4} | 197,154,713 | 28,164,959 | 4 |
| {1,2,3} | {3,5,6} | {0,1,3,4} | 197,290,499 | 28,184,357 | 5 |

Every quotient prime is >15, so the entire automorphism group is exactly the marked C7: its order divides H by free action on ordered Hamilton paths, and divides 15! as a subgroup of S15. No pair with the same two named step sets and same |S| had different *prime* quotient residues in this restricted one-fixed-vertex census. The [two-fixed-vertex construction](https://github.com/eliottcassidy2000/each-problem/commit/7b6e5d88813cefaee7b7eb034328da23995e3b3c) does give such a prime pair. Independently applying the pointed-state quotient DP to those 16-vertex boards uses exactly 74,912 states and returns 143,550,679 and 143,696,731, directly modulo 7 giving 6 and 3. No division by seven in modular arithmetic is needed, and the distinction is entirely outside invariant packs.

These are ten actual further exact values of the form 7p, not prescribed coverage or infinitude. The exact scan used only the stated one-apex orientation and all cyclic rotations of S are equivalent by relabeling one shore. We do not claim minimality across other automorphism actions or core sizes.

## Archive connections

- [Integral invariant-packing polynomial](https://github.com/eliottcassidy2000/math/commit/34e64e25967a2d1898993c3570f3a566dd3cf881): the invariant portion at H is divisible by p² for two free orbits, so the quotient read needs actual free path orbits.
- [Two-fixed-vertex same-invariant prime collision](https://github.com/eliottcassidy2000/each-problem/commit/7b6e5d88813cefaee7b7eb034328da23995e3b3c): a direct modular DP verifies the missing marked displacement contribution.
- [Reflected path centralizer gate](https://github.com/eliottcassidy2000/each-problem/commit/9076fc778c67a3320f1e4110fbdf04cf3bf7661d), [fixed-center antipodal bit selector](https://github.com/eliottcassidy2000/math/commit/2ef336a84d496e5f1250702fa461a0099599f538) and [shared partial transversal read](https://github.com/eliottcassidy2000/abstract-structures/blob/aaa9141763b0972c3eb371254da5047da8360e0f/concepts/rooted-cycle-observations/fixed-center-linear-antipodal-residue.md): the actual stabilizer of a **path** and the stabilizer of its pointed support are distinct; a quotient count can share its partial supports without projecting away multiplicities.

No general Chan–Pak theorem or infinitude of 7 times prime Hamilton counts is inferred.
