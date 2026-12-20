# Exact opposite-sign holes after a complete critical Riesel cover

Take a critical wheel of length $2^a q$, now with $q$ any odd prime, exactly $q$ mixed guards of orders $2^{b_j}q$, and one dyadic guard of each order $2,\dots,2^a$. Assume one mixed guard has full order. The same coefficient is used on both signs. A guard of odd order cannot serve the opposite sign.

Write the marked CRT coordinates as $(x,y)$ in $\mathbb Z/2^a\times\mathbb Z/q$. In a full minus cover, the critical-wheel theorem forces the dyadic hole $h$, and one mixed guard per column $y$, with minus dyadic phase (h\bmod 2^{b$y$}).

**Opposite-sign law.** The plus sheet is covered exactly on the rows with $x\equiv h\pmod 2$, together with the entire columns whose mixed order is $2q$. Put $c=\#\{j:b_j=1\}$. The exact number of plus holes is $2^{a-1}(q-c)$.

Proof: the dyadic order-two guard flips onto the parity of $h$. The higher-order dyadic guards originally have phases $h+2^{i-1}\bmod 2^i$; reversing the sign sends them to $h\bmod 2^i$, inside that already covered parity. A mixed guard with $b\ge2$ moves its dyadic phase by the even quantity $q2^{b-1}$, so it is also redundant there. A guard with $b=1$ moves into the other parity and contributes every row of that parity in its own column. Odd-order guards contribute nothing. This gives the exact cellwise rule, not just a capacity estimate.

| period | odd axis $q$ | $c$ | plus covered | plus holes |
|---:|---:|---:|---:|---:|
| 24 | 3 | 0 | 12 | 12 |
| 80 | 5 | 1 | 48 | 32 |
| 112 | 7 | 1 | 64 | 48 |

On the bit-reversed dyadic axis the uncovered parity forms one contiguous block. The odd axis is cyclic, so the plus holes are connected in all three examples: the column factor is the entire odd cycle or the path obtained by removing one column. More generally it is exactly the run topology of the complement of the order-$2q$ columns.

This extends the [period-24 opposite-parity calculation](https://github.com/eliottcassidy2000/math/commit/3626533e) using the [critical factorial-cover theorem](./shannon-riesel-nested-wheel-exact-max-factorial-covers.md) and its [mixed-order data and erasure topology](./riesel-critical-factorial-covers-erasure-and-hole-topology.md). It concerns only the slice with a **full minus cover**. It is neither an unconstrained two-sign optimum nor a statement about primality on a hole.
