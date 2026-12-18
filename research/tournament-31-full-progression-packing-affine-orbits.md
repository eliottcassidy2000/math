# Affine census of all maximum progression packings on 31 sites

The three distance clocks admit independent maximum packs, each specified by a rainbow leave via the [all-length inverse](./tournament-mersenne-all-rainbow-leaves-closed-midpoint-formula.md). Hence there are exactly 744³=411,830,784 labeled 150-progression packings on 31 sites. Under the full affine group of the cyclic board, they form **442,888 classes**, with stabilizer strata:

| Affine stabilizer order | Labeled packings | Affine classes |
|---:|---:|---:|
| 1 | 411,805,860 | 442,802 |
| 3 | 22,940 | 74 |
| 5 | 1,860 | 10 |
| 15 | 124 | 2 |

The table concerns affine equivalence, not arbitrary vertex permutations. Different clocks never share pairs, so choosing each maximum independently is valid even if the physical leave cycles share vertices.

## Stabilizer accounting

A nonzero translation cannot fix a maximum bank: in each clock there is exactly one leave edge at each distance, and its endpoints give a unique short-arc start. Thus every affine stabilizer injects into the multiplier group C₃₀. There is no even-order stabilizer: its unique involution would be a reflection, which fixes no odd rainbow order in any clock (it sends its positive oriented cyclic order to its inverse, as in the [one-clock affine calculation](./tournament-mersenne-rainbow-leaves-affine-orbit-census.md)). Any nontrivial stabilizer has exactly one center: its subgroup is cyclic and a nonidentity multiplier has a unique fixed point over F₃₁. Conjugate that center to zero.

The three clocks are the quotient cosets of ⟨±2⟩ in F₃₁^×. A multiplier of order three cycles the three clocks and has cube 1, so a fixed full bank is determined by any one clock packing, giving 744. For order five the multiplier preserves each clock. It fixes four cyclic orders of the five step labels by the one-clock calculation. Each such order has exactly one translated leave fixed at the specified center: equality modulo translation after multiplication determines the translate uniquely since a−1 is invertible. Hence 4³=64 full banks are fixed. An order-fifteen multiplier cycles the clocks, and its cube has order five, so only four choices are compatible for the first clock, determining the other two.

For one center the exact-order counts are therefore 744−4=740 at order three, 64−4=60 at order five, and 4 at order fifteen. Multiply by 31 choices of center, and subtract from 744³ for order one. Dividing each stratum by 930 divided by its stabilizer order proves the table. In particular there are exactly two maximally symmetric classes with stabilizer 15, despite the hundreds of millions of labeled packings.
