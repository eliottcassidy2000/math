# Counting by cycles: Zsigmondy and the forced ties of a doubling tournament

2026-12-09. Follows the [two-way clock and marked path dictionary](../zsigmondy_two_way_clock_marked_63_paths_20261208.md), [strong-component prime packets](../zsigmondy_strong_packets_square_wedge_20261208/README.md), and [marked integer group model](../absolute_shtuka_marked_integer_simple_groups_20261209/README.md). Here a *partially oriented complete graph* chooses an arrow or a tie for every pair; a tie means neither direction was chosen. These are symmetry-preserving contact states, not Hamiltonian-path totals.

## 1. Three graph readings of the same arithmetic

Use a marked directed cyclic clock with n addresses. For clocks of lengths a,b, advancing both at once decomposes their product into gcd(a,b) cycles, each of length lcm(a,b). Proof: the common return requires both divisibilities, and the full set has ab states. For odd a,b, forgetting orientation on any cycle of length at least three gives a degree-two Moore graph. On the Mersenne board M_n=2^n−1, the doubling orbit of 1 is a literal length-n clock for n≥2: smaller exponents have 0<2^d−1<M_n. A prime projection preserves its full period iff the prime is a primitive divisor, by the definition of multiplicative order. [Bang–Zsigmondy](https://zenodo.org/records/2131326) gives such a prime for n≥2 except n=6. At 63, modulo 3 and 7 one sees periods 2 and 3, whose synchronous return is 6; modulo 9 alone one also sees 6, but the prime 3 is old. Period, birth of a prime, and size are already distinct.

## 2. The precise price of preserving doubling on a tournament board

First require only that multiplication by 2 act on the arrows and ties. The unordered pair orbit can carry an arrow unless some power of doubling exchanges its endpoints: if no such power exists, choose one representative arrow and transport it. The obstructed pairs are exactly antipodal pairs in even doubling orbits. Thus the minimum number of ties is half the number of addresses in even orbits.

Now also require every translation to preserve arrows and ties, so the orientation is a skew sign function on nonzero differences d mod M. A difference is forced to be a tie iff 2^j d=−d for some j, or equivalently 2^j≡−1 modulo the additive order m=M/gcd(d,M) of d. For each prime power dividing m, the multiplicative cyclic group has unique involution −1. Thus an odd order of 2 is impossible, and for an even order o the required exponent is j≡o/2 mod o. These congruences are compatible iff all the 2-adic valuations v2(o) have the same positive value: unequal values give conflicting valuations of j; equal ones admit half the least common multiple. The valuations of the orders at p^e equal their values at p since the possible order multiplier is a power of the odd prime p.

Group the prime-power factors of M into blocks B_j, each containing the factors with v2(ord_p(2))=j. Nonzero forced differences are exactly those supported in **one** positive j block. In CRT coordinates the tied graph is therefore B_0 disjoint copies of the Cartesian product of complete graphs K_(B_j) over j>0. Edges differ in exactly one coordinate. Its degree is Σ_(j>0)(B_j−1). Every other difference orbit is disjoint from its negative, so arbitrary opposite choices on paired orbits achieve exactly the lower bound. Separately the number of odd-period addresses for the doubling-only requirement is B_0, since an active positive-phase coordinate forces an even period. Therefore
\[
  \text{doubling-only ties}=(M-B_0)/2,\qquad
  \text{translation-and-doubling ties}=\tfrac M2\sum_{j>0}(B_j-1).
\]
These minima need not have the same graph: the doubling-only minimum is just the canonical matching of antipodes.

For M=2^n−1 write n=2^a u with u odd. The factorization into the initial minus factor and successive plus factors is exact:
\[
  B_0=2^u-1,\qquad B_j=2^{2^{j-1}u}+1,\quad 1≤j≤a.
\]
These odd factors are pairwise coprime (each earlier factor makes the next relevant power of 2 equal to 1), and in a plus factor the order divides twice the exponent of 2 but not that exponent itself, giving exactly the stated valuation. Thus odd n allows true tournaments with both symmetries, and even n forces ties. If n is even and n≠6, the top block contains a genuinely primitive prime, by Zsigmondy. For n=6 its top block is 9, where a deeper copy of 3 supplies the period.

## 3. Why 63 is a clean three-way separation

For n=6 the blocks are B_0=7 and B_1=9. The two requirements cost **28** ties versus **252**, respectively. With translations the tied graph consists of seven disjoint 9-cliques. With only doubling it consists of 28 disjoint antipodal edges plus seven isolated addresses. With neither requirement one can of course orient all pairs. This compares two ways of asking the geometry to preserve the same arithmetic operation, not two estimates.

The old Chan–Pak statement is a different observer: a tournament with **63 Hamiltonian paths** must put its 7-factor in a strong component of count 63, because the only alternatives 7 and 21 are forbidden and ordered sums multiply path counts. The graph's 7 coordinate, the old factor 3 at depth two, and the physically indivisible 63-path count therefore give three separate readings, not an implication between them. A useful encoding of natural numbers keeps the labels that specify which operations are to be preserved, and which relations are merely being counted.

Replay checks the exact residue-level characterization and both minimum counts on 65,518 addresses for n=2,…,15.
