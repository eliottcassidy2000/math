# Odd rotational symmetry at distance three: twist the quotient matching

Extend the [higher-distance equivariant bank](https://github.com/eliottcassidy2000/math/commit/96cf5392590548dd1baaa645df54c9db2286dd2b) to h=3 on an odd cycle of g names. Let the required rotation have odd order L≥3, with n=g/L. The exact minimum distinct address count is
```
(3g+L)/2,
```
at native rank 3gd. For **every** multiple R of L between this minimum and binom(g,2)+g, the optimal rank is d·max(3g,2R−g). This holds even for g=3 or 5 when L≥3. At trivial rotation the [odd distance-three frontier](https://github.com/eliottcassidy2000/math/commit/3c1419e2d889211db6c3c07460cf47dc5dc6cf15) applies instead.

## Why twisting removes the two-chord obstruction

Use all cycle edges as the backbone. In every block of n consecutive labels place a singleton on its last name. Pair the other n−1 residue labels on the quotient. For every pair a<b<n−1, choose any **nonzero** offset u modulo L. Use the whole orbit of pairs
```
(a+jn, b+(j+u)n)       for j modulo L.
```
This is a matching between the physical labels of the two residue classes. It is disjoint from the cycle edges: its endpoints are in different blocks and neither is the separating last name. Together the chosen orbits form a matching covering all nonsingleton names. Every name has two cycle incidences and one extra incidence.

To check distance, a full-support difference changes all L singleton reports, so it already gives at least three detections. A proper nonempty support has at least two cycle cut edges. It needs just one more detection and gets it if it contains any singleton. If it has no singleton and has only two cycle cut edges, it is a contiguous arc entirely inside one block. Every matching partner is outside that block, so some matching edge leaves the support. This avoids the full-support odd-cycle repair that is necessary when L=1.

The number of such banks, with the backbone and singleton phase fixed, is (n−2)!!·(L−1)^((n−1)/2) (one for n=1). Any matching on the n−1 quotient labels works, and every chosen residue pair can be twisted independently. If only certain pairs or nonzero phases are available, take a maximum matching in the quotient availability graph H and make every unmatched orbit a singleton. Within this backbone-and-twist family the exact address price is then 2g−Lν(H), with rank still 3gd.

## Lower bound and all address counts

Each name needs three incidences, so rank ≥3gd. Because the rotation has odd order, every singleton or unordered pair orbit has full size L: swapping the two ends would require order two, and no nontrivial rotation fixes a name. Thus address counts are multiples of L, and rounding up the incidence bound 3g/2 to such a multiple gives (3g+L)/2. At R addresses at most g are singleton, giving the second lower bound d(2R−g).

To realize the entire frontier, split any one chosen matching orbit into the two singleton orbits at its ends. This adds L addresses at the same rank without losing detections: a detected pair always has a detected endpoint. The matching covers all names still missing singletons, so this reaches 2g addresses. Then add unused pair orbits one at a time, increasing rank by exactly 2Ld. This proves the exact tradeoff.

This construction distinguishes the quotient's permission to form a pair from the named choice of a phase lift. For h=3 the nonzero phase lifts also prevent a whole small support from being internal to a single block. It is a finite Newton report code, not a claim about a global comparison or Lean reconstruction.
