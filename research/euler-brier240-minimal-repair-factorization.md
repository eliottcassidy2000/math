# All 24 minimal binary repairs of the six-hole template

Use [Shannon's fixed period-120 template](./shannon-brier240-single-binary-refinement.md), with minus holes 23,39,63,71,119 and plus hole 78. Each hole lifts twice to period 240. The six possible new guards have orders 16,48,48,80,240,240. A guard of order d receives one residue r for the minus sign and r+d/2 for the plus sign.

**Every minimal repair uses five primes; there are exactly 24 minus-phase assignments.** The count factors as 2×2×3×2, and the underlying guards split into a forced three-prime minus kit and a choose-two plus kit.

* Minus holes have exponents congruent to 7 modulo 8; plus holes have exponents 6 modulo 8. Every new order is divisible by 16, and half-order sign shifts fix residues mod 8. Thus no single new prime can hit both signs.
* On the minus side the order-16 prime covers at most five holes, each order-48 prime at most three, the order-80 prime at most two, and each order-240 prime at most one. Three guards are necessary for the ten holes. A five-guard repair must devote two to plus; the only minus triples with enough capacity include the order-16 prime and either two order-48 primes or an order-48 and the order-80 prime. The latter has capacities exactly 5+3+2, but every order-48 and order-80 minus footprint is in a single mod-16 row, and the rows contain five holes each. After using order 16, the uncovered row has its five holes at columns 2+2+1 modulo 48. An order-48 prime can cover at most two holes in that remaining row, so a minus repair with three guards must use both order-48 primes.
* The order-16 phase is 7 or 15. If it is 7, the phases on the two order-48 primes are 15 and 47 in either order; if it is 15, they are 23 and 39 in either order.
* Only orders 80 and 240 are now available for the two plus holes. These holes differ by 120, so neither order can cover both with one phase. Every pair of the three remaining primes can cover them, in exactly two assignments.

Hence each of the three minimal prime sets has eight phase assignments. The unused prime is either the order-80 prime 4278255361, or one of the two order-240 primes 394783681 and 46908728641. By CRT they give 24 distinct progressions, each with its own selected modulus; these are not a global classification of Brier covers.
