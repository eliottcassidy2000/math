# One prime per order suffices for the optimal mixed Kummer sign bit

The [mixed-order kernel theorem](https://github.com/eliottcassidy2000/math/blob/23bae6b34d01ea4afaec10ac89ea9a99c132ecdc/research/riemann-gilbreath-kummer-mixed-order-bank-repairs-quadratic-loss.md) initially lets each chosen order contribute a complete bank. That is unnecessary for one marked coordinate: **one auxiliary prime per chosen order attains the best possible mixed-bank sign readout**. Selecting the fewest orders from an input menu is nevertheless NP-complete, even with a fixed three-prime support and only odd squarefree character orders.

## Compress each allowed row module to one named row

Fix selected orders m_i and L=lcm m_i. Embed an allowed character vector v_i modulo m_i into the common order L by multiplying it by L/m_i. Call its allowed embedded subgroup A_i. All possible reports of the full bank have row span A=sum_i A_i. In the perfect finite pairing between exponent vectors and rows modulo L, the annihilator of the observation kernel equals A. Consequently the largest detectable 3-coordinate quotient order D is the order of the cyclic subgroup
```
A ∩ <e_3> = <(L/D)e_3>.
```
Indeed pure 3-coordinate characters are exactly the characters that ignore every unmarked coordinate, so they are the dual of the visible quotient of the 3-column by the other columns.

By the definition of a sum of subgroups, write (L/D)e_3=sum_i w_i with **one** w_i in each A_i. Each w_i is one allowed character vector, attainable up to a common unit on that row by the original Kummer/Chebotarev selection. Multiplying a row by a unit is invertible in the report alphabet, so costs no information; undo it before summing. The selected rows now contain that pure character, attaining D with at most one prime per chosen order. Zero rows may simply be omitted. Conversely no larger D can be obtained, even with arbitrarily many primes at the same chosen orders. This proves compression for the signed face predicate, not for the entire exponent register.

For support (3,7,11) and orders 42 and 66, one valid decomposition is
```
e_3 = 11 (2,0,7) + 7 (63,0,55)   mod 462.
```
The order-42 row has equal parities at 3 and 7, and the order-66 row has equal parities at 3 and 11, as their respective quadratic relations demand. The combined ordered report can read 3 modulo 462 even though neither row is an isolated primitive 3-character on its own. This gives a row-level explanation of the [concrete two-prime repair](https://github.com/eliottcassidy2000/math/blob/3bd6cb640bab93426bff72ad9df50acb7495fee5/research/gilbreath-mixed-order-kummer-bank-parity-repair.md).

## Choosing orders from a menu is set cover

Input: a binary list of allowed orders and a budget on the number of auxiliary primes. Ask if the best joint order available from the whole menu can be attained using that many primes. In the odd-order case there are no quadratic relations, so a selected subset attains D=lcm of its orders. It can do so by isolated rows, one per order. Repeating an order does not increase this value.

Reduce [Karp's Set Covering problem](https://www2.seas.gwu.edu/~simhaweb/champalg/tsp/papers/KarpOriginal.pdf) as follows. Label the ground elements by distinct small odd rational primes outside the fixed support {2,3,5}. Label each offered subset by the squarefree product of its primes. The selected orders have full lcm precisely when the original subsets cover every ground element. A polynomial supply of small primes can be produced by sieving, and all products have polynomial bit length. A chosen subset and its lcm are a polynomial certificate. This gives NP-completeness in the specified odd squarefree subclass. It is a design-complexity result for the permitted character orders, **not** a lower bound on the sizes of the auxiliary primes or a separation of complexity classes.

For full exponent recovery modulo the lcm, rather than one pure coordinate, the odd-order menu is a multicover. Each prime-power tag at its maximal exponent must occur on at least k selected rows: reductions of lower-order rows vanish in the corresponding mod-prime full-exponent test, and fewer than k top rows cannot span k support coordinates. Conversely assign a coordinate basis to k top rows separately for each tag. The assignments on different prime factors combine independently by CRT within each character row, and a full-rank mod-prime submatrix at the top exponent generates the entire prime-power module. Thus the transition from one marked readout to a full register is exactly the transition from covering each tag once to covering it k times. This reuses the singleton multicover structure in a Kummer model, without claiming that its physical prime locations or numerical gaps are the same.
