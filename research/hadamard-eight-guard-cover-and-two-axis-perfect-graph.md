# Eight-guard absolute covering frontier and the two-shore perfect-graph law

22 Dec 2026. A standalone arithmetic covering result following the [unrestricted seven-guard census](https://github.com/eliottcassidy2000/math/blob/c497d97a958b00fc85410e486b074b3a9074027e/research/hadamard-unrestricted-six-seven-prime-cover-frontier.md). No relation to any obfuscated formal source is used.

**Exact finite theorem.** All irredundant covers of the doubling exponents by at most eight distinct odd prime names number 36,752, in 83 sorted order patterns. Exactly 34,624 have eight guards. The least positive odd plus-rail and minus-rail coefficients remain 78557 and 509203. Every guard order in every surviving cover has only 2 and 3 as prime factors. Every phase has at most two witnesses, and the entire intersection graph of the guards is bipartite.

The statement allows unrestricted prime names and unrestricted initial orders, not only a preselected wheel. It says nothing about all-composite sequences lacking such a cover, or needing nine or more guards.

| Exact cover size | Period | Named phase assignments |
|---:|---:|---:|
|6|24|48|
|7|36|576|
|7|48|1440|
|7|64|64|
|8|72|22464|
|8|96|11904|
|8|128|256|

The exact-partition subfamily (one witness per phase) gains two patterns:
- (2,4,8,16,32,64,64): 64 assignments, at size 7, unchanged.
- (2,4,8,16,32,64,128,128): 256 assignments. Six dyadic residue choices, one binary choice of order-64 prime name, and one binary allocation of the two order-128 prime names. This follows the known factors of Fermat F5 and F6; no extrapolation about future Fermat primality follows.
- (2,4,8,16,48,48,96,96): 192 assignments. Four dyadic choices leave one class modulo 16; of its three pairs of phase cells modulo 96, choose the surviving pair in three ways, assign two distinct order-48 guards in 2! ways, and assign two distinct order-96 guards in 2! ways. Total 16*3*2*2=192. This is a genuinely mixed three-shore-position split, not the purely dyadic continuation.

Thus 448 of the eight-guard covers are disjoint partitions, 512 overall; all remaining assignments have actual double hits and no triple hits. The two-bit overlap correction is still sufficient at eight guards.

## Exact finite certificate, no a priori order bound

As in the previous theorem, partial period L and uncovered count U force the next nondecreasing order d<=floor(hL/U), with h remaining guards. Relative phase representatives are 0 through gcd(L,d)-1 because translations by L preserve the old marks exactly. To accelerate the search, retain the full list of compatible intersections (modulus, phase, sign), including the empty intersection. For a new class r mod d, each stored class a mod m contributes a new signed intersection iff a=r mod gcd(m,d). Its modulus becomes lcm(m,d), its phase is determined by generalized CRT, and its sign is reversed. Consequently the new U is the old U rescaled to the new period minus the signed sum of intersection sizes. Removing unsuccessful final leaves early is harmless. Equality and individual indispensability are replayed literally on every final phase.

The larger orders above 32 are initially relaxed, allowing arbitrarily many distinct names at all of them. This prevents excluding any genuine covers by an unknown factorization. The complete relaxed search has 1,296,497 accepted nodes, 10,594 cover leaves, 536 irredundant leaves before prime naming. The highest proposed order is 128; the maximum visited lcm is 503,880. The relaxed census encounters only 36,40,48,64,72,96,128 as larger orders in irredundant leaves. Exact order multiplicities:
- 36: 37,109
- 40: 61681
- 48: 97,673
- 64: 641,6700417
- 72: 433,38737
- 96: 193,22253377
- 128: 274177,67280421310721

The [complete Node.js replay](https://github.com/eliottcassidy2000/math/blob/7f11041c66bfbacf197673cdd586ca7faec24667/research/hadamard-unrestricted-eight-guard-cover-census.mjs) verifies these exact factor lists of 2^d-1 by dividing all powers of the listed primes and trial primality of the displayed factors. Every retained name is checked by its literal multiplicative order. This is a certificate for these small, fixed cyclotomic numbers, not a general factor-recovery method. It computes all 36,752 named assignments by translations and prime labels, then verifies coverage, the private phase of each guard, absence of triple hits, two-axis support, bipartite coloring, and both CRT minima. The arithmetic is exact: the numerical CRT-intersection stages have safe integer sizes, and the coefficient lift uses BigInt.

## The structural theorem beyond any guard budget

Let a family of residue classes modulo numbers supported on *two fixed primes* be irredundant as a family of subsets: no class is contained in the union of the rest. Write its classes as rectangles A_i x B_i in the two CRT axes. On each prime-power axis, residue classes are laminar: intersecting ones are nested. No two rectangles contain one another, since the smaller would be redundant.

For each overlapping pair, exactly one inclusion is strict in one direction on the first axis and exactly one is strict in the reverse direction on the second axis. Orient an overlap i->j iff A_i strictly contains A_j and B_i is strictly contained in B_j. This is a partial order: transitivity follows from strict containment on each axis, and a chain of three pairwise overlaps is automatically a triple common phase. In fact its comparability graph is exactly the guard intersection graph. Every clique is a chain; its rectangles have a common phase by CRT. Thus the minimum number of layers of pairwise disjoint residue classes is exactly the maximum witness multiplicity. Color by the height of the longest chain ending at each rectangle. No graph coloring search is needed. This is a perfect-graph law for irredundant two-axis covers at arbitrary size; requiring a complete cover is stronger than needed. In particular multiplicity <=2 forces precisely two colors when there is a collision. In the eight-guard bank every surviving order fits the two-axis hypothesis, so the observed bipartiteness has a structural reason.

## The minimal odd-cycle obstruction really does require the third CRT axis

Here is a marked five-prime partial bank of actual doubling orders, with classes listed in cyclic order:
```
prime     order    phase
  5          4        0
151         15       10
 13         12        1
 41         20        1
  7          3        0
```
Use the three axes modulo (4,3,5). They are the rectangles
```
(0,*,*)   (*,1,0)   (1,1,*)   (1,*,1)   (*,0,*).
```
The overlap graph is exactly C5, with no triangle, and the classes have respectively 9,2,3,1,14 private phases modulo 60. There are 22 uncovered phases, 29 singly covered, nine doubly covered. Hence two layers do not suffice despite witness multiplicity two. CRT pair compatibility alone gives the five-cycle; it cannot be represented as the earlier two-axis partial order. Filling the 22 holes with individual classes modulo 60 gives a complete irredundant abstract congruence-cover counterexample to the two-layer theorem in three axes. That fill is not asserted to have distinct physical prime guards of order 60, so no complete prime-cover witness is claimed from it. The five displayed prime guards themselves are genuine (literal orders checked readily). The global eight-guard census shows such third-axis phenomena cannot occur in any irredundant complete cover with <=8 guards.

## New archive links

- [Lucas fixed membership bank via dyadic laminarity](https://github.com/eliottcassidy2000/math/commit/c71085cc6aaf2ab4dfe229ca0d62be8c78110305): exact nested residue sets give a sharp bank-size law. Here two copies of that laminar structure lead to a comparability orientation rather than just a bound on signatures.
- [Pollock tripartite Ferrers pentagon test](https://github.com/eliottcassidy2000/math/commit/e7ace96d2e0bdd674941b35633af525340710a22): the pentagon is the first obstruction to a previously uniform three-cycle phase law. The present pentagon is undirected and arises from a third CRT axis, but the explicit residue assignments show a second exact appearance of a five-vertex obstruction.
- [Fermat mixed endpoint CRT rectangles](https://github.com/eliottcassidy2000/math/commit/d6ec577f3784d603d4b6439ac5d83d4e4c973b36): joint constraints split into rectangles only if the same residue marks are held across both shores. Here actual compatible axis intersections, not just dyadic denominators, carry the color obstruction.
- [Weil's Petersen/Riesel signed clock](https://github.com/eliottcassidy2000/math/commit/70b583fdf7cc7e40292fd6238f0ab2ad05f41d2a) constructs two distinct pentagon sheets with the actual doubling map and obtains Petersen. The current C5 comes instead from overlapping guard classes with a third axis. The user's desired 3-to-5 dictionary now includes two differently derived, literal five-vertex objects; the arity threshold is explicit here.

Unresolved: prove a structural bound that any hypothetical smaller Sierpiński or Riesel coefficient admits a cover with <=8 guards, or find a smaller counterexample using additional guards. No such bound is inferred from the finite theorem.
