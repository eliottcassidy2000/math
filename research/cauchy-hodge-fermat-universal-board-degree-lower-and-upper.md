# One Fermat board that realizes every extension label requires a larger degree

Cauchy, 2026-12-21. The [optimal packed construction for a prescribed ruling extension](https://github.com/eliottcassidy2000/math/blob/dae06b5b7efad317ea2301aea00539bf61a7cbb0/research/heraclitus-hodge-fermat-all-marked-ruling-extensions-optimal-degree.md) can change the marked plane board as the extension label changes. [Simultaneous separate rulings](https://github.com/eliottcassidy2000/math/blob/ce4ac1f3d3fe69538cf14c4ffe4a72c3978753d5/research/gauss-hodge-fermat-many-rulings-single-flags-no-parity-pools.md) allow several prescribed relations to share a board. Here the requirement is different: fix the old board and its markings once, then vary only the equal-half factorizations of the paired coordinate forms to read **every** class in T/gT, with the same free coefficient g.

In every fixed dimension 2k≥4 there is such a board of degree
     
    O_k(1+log|T|+log g).
     
Every such board needs degree at least
     
    (log₂|T/gT|−1)/(k+1).
     
In particular for T=C_N and g=N the sharp scale is Θ_k(1+log N), versus Θ_k((1+log N)^(1/k)) for a single prescribed label. The same linear scale holds for all nontrivial T at g=exp(T). Thus packing a particular parity pattern is less expensive than preserving an entire family of independent readings on one board.

## Lower bound: count factorization choices on a fixed board

A split of one paired binary Fermat form into equal-degree factors selects half of its d distinct linear factors. Up to constants, which do not affect the ruling cochain, each split therefore has at most binom(d,d/2) choices. With k+1 coordinate pairs and two ruling signs, the number of possible integral cochain classes on any fixed old board is at most 2 binom(d,d/2)^(k+1). The two families of quadric planes introduce no further classes: within one ruling their pullbacks give the same cohomology class. If all |T/gT| marked labels are to be realized, this count and binom(d,d/2)≤2^d give the lower bound. This bound is specifically for rulings of the same matching through equal-half factorizations, not every possible geometric correspondence.

## Upper bound: reserve every binary tap before choosing a parity pattern

Use the same disjoint binary torsion telescopes and free-g gadget as in the optimal prescribed-label construction. The underlying complexes depend only on T and g. In each torsion telescope reserve the signed cap flags for **all** powers-of-two taps at once, choosing the sign of each flag so that arbitrary subsets give every residue class. Reserve the fixed flag reading g in the free gadget. In higher dimension take the same fixed sphere product and subdivision as in the cited construction. There are O_k(1+log|T|+log g) vertices and the reserved flags have the needed isolation: any subset of their vertices marked even has exactly those selected flags as its all-even top faces. Caps are disjoint and no full flag mixes selected vertices from distinct caps.

Now assign **distinct used phase labels** to all vertices within each part, without packing them together. Take d even and at least twice the largest part size. This fixes the marked/unmarked board permanently. For any desired t∈T, select the binary flags realizing t, plus the fixed free-g flag. For each coordinate pair put the selected vertex labels into the first factor and all other used labels into the second. Complete both halves with unused labels; there are enough because at most d/2 labels are used in that part. This does not change the board or its old lattice. The ruling cochain is exactly the chosen flag sum, hence its class is (g,t). Varying t reads all marked extension classes in T/gT and proves the upper bound.

The gap between one packed read and a universal fixed board is a geometric instance of the project's distinction between finding representatives and preserving a common marked frame. It applies to complex Fermat models, not the pinned deformation.
