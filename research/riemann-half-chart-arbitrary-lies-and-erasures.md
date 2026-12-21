# Half-address charts: the eventual exact budget for any fixed error allowance

Extend [Euler’s connected overlap criterion](https://github.com/eliottcassidy2000/math/blob/16d0f07c67353849b7bf83fe765e3a2269c9f9ea/research/euler-two-half-charts-k4-erasure.md) and [Neményi’s four-chart prime splice](https://github.com/eliottcassidy2000/math/blob/fcdd45ace69c323eec9a49ef9da67b6f890ad919/research/nemenyi-half-chart-one-lie-four-charts-prime-splice.md). The independent named leaf remains necessary to remove the common fractional shift. As in the [half-speed diagonal checkerboard](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/half-speed-diagonal-grids-figurate-defects-and-gilbreath.md), keeping the marked overlap is essential.

**Theorem.** Fix e wrong whole charts and s announced whole-chart erasures. For every sufficiently large dyadic leaf count n, the optimum number of charts is exactly k=2e+s+2. In fact pairwise Hamiltonian banks of k bottom matchings exist on every sufficiently large even n (with binary upper levels used only at dyadic n). No theorem on primes in arithmetic progressions is needed. At every dyadic n≥4 with n−1 prime, the optimum at *all* error budgets, with repeats allowed, is exactly ⌈(2e+s+1)(n−1)/(n−2)⌉.

## Every sufficiently large size

A bank of m charts has distance at least d precisely when any m−d+1 charts have connected sibling graph. This is Euler’s kernel criterion applied to the surviving reports; the ordinary distance threshold is d=2e+s+1. For n≥4 a surviving single perfect matching does not connect the board, so m≥d+1. If a bank of k=d+1 matchings is pairwise Hamiltonian, two survivors suffice and the lower bound is attained.

Choose any odd prime p≥k, initialize on p+1 vertices, and use any k of its p reflection colors. As in Neményi’s construction, for any odd prime q≥k we can replace a vertex by the q-vertex punctured reflection gadget and add q−1 vertices. Two chosen colors route through the gadget along their Hamilton path before rejoining the old cycle. This preserves all pairwise cycles.

To make the increments generate every sufficiently large even integer, factor the single odd number (p−1)k!−1 and take its prime divisors q, together with p itself. Each q>k. The gcd of all the increments p−1 and q−1 is exactly 2: any odd prime r in the gcd would divide p−1, and then the product of the q powers in the odd number would be 1 mod r, although it is −1 mod r. If 4 divided all increments the identical argument modulo 4 would contradict −1≠1. Divide the increments by two. Their nonnegative semigroup is cofinite: modulo any one generator, the residues obtainable by nonnegative sums form a finite subgroup (inverses are repeated sums) and hence, by gcd one, the whole group. Choose a representative sum for every residue and then add copies of that one generator. This also gives an explicit finite depth threshold from the gadget list.

For two wrong charts and no erasures (k=6), primes 7 and 11 suffice. The construction yields every n=8+6u+10v. Thus six charts are optimal on n=8 and on every dyadic n≥32. This particular construction says nothing about n=16.

## Exact finite budget when n−1 is prime

Fix one vertex. Its partner has at most n−1 possibilities, so some partner is repeated in at least ⌈m/(n−1)⌉ charts. The union of those charts has the pair as an isolated component. Therefore the distance is at most m−⌈m/(n−1)⌉, even if the charts with the same local partner have different upper levels. Requiring this bound to be at least d yields m≥⌈d(n−1)/(n−2)⌉.

When n−1 is prime, take its n−1 pairwise Hamiltonian colors and distribute the repetitions as evenly as possible. A nonempty subset is disconnected precisely when it uses just one color; the maximum size of such a subbank is ⌈m/(n−1)⌉. This attains the lower bound. In particular n=4 recovers the three-color formula, and n=8,32,128 share the same closed form with their own denominators.
