# Table-free mixed-parity lifting for the eight-slip Roth decoder

[Kaczynski's parity-recursive decoder](https://github.com/eliottcassidy2000/math/blob/0ef7ddb18c0997c2a017d7a0f8c172e1f9b3801f/research/roth-eight-dyadic-slips-exact-parity-moment-decoder.md) uses a modulo-32 table both to decide the nonsingular branch and to find a Newton seed. [Euler's bit test](https://github.com/eliottcassidy2000/math/blob/4abbf477aeffec63943adaf1dd99f32b95635f45/research/roth-eight-slip-mixed-moment-three-bit-decoder.md) removes the lookup for decision using the table's size certificate. We can remove it for the **proof and construction**: count occupancies, use one bit of 2U−W to select the seed, and solve a three-by-three system over F₂. The all-one-parity branch remains the original exact recursion.

## Criterion and explicit residue selection

Ask for (Z,W,U) as sum, sum of squares, and sum of cubes of eight 2-adic integers with both parities. These targets have equal parity. Define

    b₀ = (Z−U)/2 mod 2,
    n = W−4b₀ mod 8, taken in 0,…,7.

A mixed lift exists **iff** the parities agree and n≠0. This is the same coarse criterion as Euler's bit test. Indeed if n is the number of odd entries, b the number of entries 2 mod 4, and d the number of entries 3 mod 4, then

    Z ≡ n+2b+2d mod 4,
    W ≡ n+4b mod 8,
    U ≡ n+2d mod 4.

For sufficiency choose 0≤b≤8−n with parity b₀, and 0≤d≤n with parity (U−n)/2. Choose them so the four occupancies (8−n−b,n−d,b,d) include at least three positive entries. Impose one additional seed bit by requiring

    2U−W ≡ n−4(b+d) mod 16.

The coarser equations already give agreement mod 8. The missing bit can always be selected. If either parity group has size ≥5, take two interior counts of the required parity differing by two (1 and 3, or 2 and 4). This keeps that parity group split and flips the new bit. The only remaining size split is 4+4. An odd count parity in either group permits the split choice 1 or 3. If both count parities are even, split one group at 2 and vary the other between 0 and 2. In every case both values of the seed bit occur with ≥3 occupied residue classes.

## Solve modulo two, then lift

Take the eight residues r_i from those occupancies, and vary only three of them drawn from distinct residue classes mod 4, writing z_i=r_i+4t_i. Relative to the moments at r, normalize their changes by

    A = ΔZ/4,    B = ΔW/8,    C = (2ΔU−ΔW)/16.

These are integer polynomial functions of the three t_i. In a column of the normalized Jacobian the entries modulo 2 are (1,r_i,r_i(3r_i−1)/2). The four residue classes mod 4 give the four points of the affine plane F₂² in the latter two coordinates. Thus any three distinct classes give an invertible Jacobian. For the values modulo 2, C has an extra term t_i² from that same column, which equals t_i as a function on F₂; therefore the value matrix differs from the Jacobian only by adding its first row to its third. It too is invertible. Solve for the desired normalized bits once, then ordinary multivariable Hensel lifting gives every exact target in the affine rectangle, holding the other five variables fixed. No mod-32 search or empirical smoothness assertion is needed.

Truncated rectangular requests need only be compatible with one coarse residue (Z mod 4,W mod 8,U mod 4). Extend the requested bits in each coordinate arbitrarily subject to that residue, construct the relevant seed as above, and lift. If the criterion fails, use Kaczynski's equal-parity step, whose precision losses are (1,2,3). In particular the constructive decoder does not grow a lookup table. The 7,168 accepted mod-32 triples and their constructed normalized mod-two seeds were independently replayed, agreeing exactly with the original finite check.

## Archive dictionary

- [Marked split-budget Hermite translation](https://github.com/eliottcassidy2000/translations/blob/9c4e9c73211b85a1acdc8a00aaa31c17f53b47d5/absolute-shtuka/heraclitus_split_budget_to_hermite_puncture_20261215.md): the unequal moment readout is a lattice of target precisions, not three independent inversions.
- [Divided-jet composition and carry atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/f520c5304bd99d2ab957ec6c452b1606902bb69b/abstract-concepts/divided-jet-composition-carry-and-outer-read.md): a first carry can be exposed as one additional named bit. Here the bit is selected by occupancies rather than by transporting a Witt operator; it is not the released Roth jet composition.
- [Roth target](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka) and [8](https://github.com/eliottcassidy2000/numerology/tree/main/8): separate the graded eight-slip model from terminal membership and arithmetic height.

## Sharp uniform result: nine variables remove every obstruction except common parity

For nine variables, the same formulas choose the odd count n as the representative in **1,…,8** rather than 0,…,7. Every residue occurs, and the two parity groups are nonempty. One group always has size ≥5, so the two interior occupancy choices used above select either extra seed bit. Exactly the same normalized three-variable lift finishes.

Consequently **every 2-adic triple (Z,W,U) of common parity is the first three power sums of nine 2-adic integers**, with both parities represented. Nine is the exact uniform number, even if no mixed-parity requirement is placed on the smaller representations. Indeed (Z,W,U)=(0,4,2) has no eight-variable mixed lift by the coarse test (b₀=1,n=0). An all-even lift would have U divisible by 8; an all-odd lift of eight entries would have W≡0 mod 8. Both are impossible. Fewer entries would pad to eight with zeros. The same obstruction and construction hold for sufficiently precise finite congruences; this is a local additive-basis statement, not a prescription to change the number of slips in the original Roth overlap.
