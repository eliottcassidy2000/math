# Four-vertex tests characterize an integral tournament clock

For the signed matrix K=A−A^T of a tournament define the Cayley transform Q=(I−K)(I+K)^(-1). This is always a rational orthogonal matrix; the denominator is nonsingular because K is real skew-symmetric. The [cyclic 27-clock proof](./kaczynski_collatz27_odd_cycle_smith_and_elliptic_three_way_20261212.md) made Q a cyclic permutation. Here is the exact converse and a repair bound.

## An integral clock is a signed cycle

For any integral real skew-symmetric matrix K, its Cayley transform is integral iff K is signed-permutation equivalent to a direct sum of transitive tournament skew matrices and zero singletons. A signed change of basis uses only a permutation and diagonal signs.

If Q is integral and orthogonal, each column is an integral unit vector, so Q is a signed permutation. Put V=−Q. Then I−V=I+Q is nonsingular. Consequently the sign product around each cycle of V is −1: a positive product would give eigenvalue +1. Switch signs along each cycle to make its entries positive except for the closing edge. In a block of length k, V^k=−I and
```
K = (I+V)(I−V)^(-1) = V+V²+...+V^(k−1).
```
The entries are +1 on pairs in one cyclic order before crossing the closing edge and −1 after crossing; with a consistent row/column convention this is exactly the transitive skew matrix, or its converse. A length-one block gives zero. Conversely any such block is the displayed polynomial of its signed closing cycle, so its Cayley transform is integral.

For a tournament every off-diagonal entry is nonzero, so only one cycle is allowed. In a *regular* tournament K·1=0, hence Q·1=1, and Q has no minus signs. A regular integral clock is therefore exactly an odd carousel, up to relabeling, and its signed multiplication table has unit Smith factors away from its constant kernel. This directly distinguishes the cyclic Collatz comparison from Paley(27): there is no integral change of clock with these same prescribed comparison bits.

## One anchored family of four-vertex tests suffices

For tournaments the known local-order condition is switching-equivalence to transitive, or equivalently absence of diamonds; see [Boussaïri, Ezzahir, Lakhlifi and Mahzoum](https://doi.org/10.1016/j.disc.2023.113552). The extra criterion here is precisely integrality of the Cayley transport. It has a direct four-vertex proof. Choose any apex v and switch diagonal signs so that v is a source. Every remaining cyclic triangle then forms with v a principal 4×4 skew matrix of Pfaffian ±3. If none occur, the remaining tournament is transitive and apex-first gives a transitive order. Conversely a transitive ordering gives every principal even-order Pfaffian of absolute value 1 by the elementary recurrence expanding in its first row. Since a diagonal sign switch can only change a principal Pfaffian's sign, the following are all equivalent:
- the Cayley transport is integral;
- all four-vertex principal Pfaffians have absolute value 1;
- the same test passes just on those quadruples through one chosen apex;
- one switch and a vertex order turn the comparison into a transitive table.

In particular the four-vertex arithmetic is a complete *integral gluing test* for this finite class, not merely an observed correlation at 27.

## How many flips repair a nonintegral tournament?

Let D count four-vertex principal Pfaffians of absolute value 3 in an n-vertex tournament, n≥4. The smallest number d of arc flips to make its Cayley transform integral obeys
```
D / binom(n−2,2) ≤ d ≤ 4D/n.
```
One flip can only change the quadruples that contain both of its endpoints, proving the lower bound. For the upper bound choose an apex contained in at most 4D/n bad quadruples and switch it to a source. The remaining tournament has at most that many cyclic triangles. Repeatedly remove a maximum-outdegree vertex u and put it next in an order. Every remaining incoming edge v→u has a triangle v→u→w→v: otherwise v would dominate u and every outneighbor of u, contradicting maximality of u's outdegree. The selected triangles are distinct within a removal step (a directed triangle has only one incoming neighbor at u) and across steps (their first removed vertex differs). Hence the number of backwards edges in the resulting order is at most the number of cyclic triangles. Flip them, then undo the initial switch. The number of flips is unchanged.

The [four-vertex Pfaffian overlap](./gauss_catalan_pfaffian_overlap_all_prime_3_5_7_20261212.md), [Neményi switching context](https://github.com/eliottcassidy2000/math/commit/2c37f8915b80e52e98e432bdb6aade735175fb24), and [old oriented-matroid comparison](https://github.com/eliottcassidy2000/math/commit/3dacf5b0db2479a0ff966df31e8d1c1a04a281eb) motivate preserving the signed closing edge rather than the determinant alone.
