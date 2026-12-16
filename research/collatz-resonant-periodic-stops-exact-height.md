# Exact height cost of periodic resonant stopping aliases

2026-12-16. [The resonant duration construction](https://github.com/eliottcassidy2000/math/blob/b996dd1114a5ea1a30fa010278d55784b676fa4e/research/collatz-floating-ternary-resonant-duration-exact-spacing.md) realizes many admissible starting points for one exact endpoint. Here is the exact least endpoint and least first seed **for its repeated template**, not a bound for arbitrary resonant words.

Use magnitudes on both rails, sign s=±1. One block is core 1 followed by q−1 copies of core 0, q≥1. Their maps are (243x+s·1741)/2048 and (243x+s·601)/2048. Write the block map (Ax+B)/D, with A=3^(5q), D=2^(11q), Q=D−A, z=B/Q. Directly from the core maps, |z|<1 (use the fixed points for a one-core all-marked or all-neutral repetition); Q and B are odd, Q is prime to three. Put v=5q−4, the prescribed valuation of 1805x−s·601.

For K≥1, all positive odd initial seeds realizing K blocks and the valuation v, and their exact endpoints, are precisely
```
x0 = z + D^K t/Q,   xK = z + A^K t/Q,
t > 0,              t = 0 mod (2·3^v),
D^K t = −B mod Q,
1805 D^K t + 1805 B − s·601 Q ≠ 0 mod 3^(v+1).
```
The congruence on Q sets one progression with step 2·3^v·Q; the valuation rejection removes one in every three terms. Therefore test only the first positive term and, if it is rejected, take the very next term. This minimizes seed and endpoint simultaneously. The least first seed is Θ_q(2^(11qK)); the least exact endpoint is Θ_q(3^(5qK)). All K+1 boundaries are legitimate starting points if zero duration counts (K positive durations otherwise). For q=1, K=2, the positive rail's exact minimal pair is (41,422,529, 583,163); the negative rail's is (8,909,119, 125,425).

## Why these are physical paths

Subtract z and iterate the affine block. With u=Qx−B the endpoint law is D^K u_K=A^K u_0. Since A is odd, integrality forces u_0=D^K t and oddness of the start or endpoint forces t even. The imposed Q-congruence gives integral start and endpoint because A≡D mod Q; positivity is equivalent to t>0 for a positive odd seed since |z|<1.

Conversely the congruence for an integer odd endpoint is one residue class modulo 2D^K in the initial seed, because the expanded word has odd total numerator slope. The specified shortcut itinerary, expanded into ordinary shortcut parity bits with terminal odd bit, also occupies one residue class modulo 2D^K, by the binary parity-word bijection. All seeds of that class satisfy the odd-endpoint congruence, so the classes coincide. Taking the positive representatives gives actual positive paths on both signs: (3x−1)/2 and the allowed halvings preserve positivity when the itinerary calls for them.

Center the block at the neutral fixed point using W=1805x−s·601. The fixed point of this centered block is γλ^(q−1)/(1−λ^q), where λ=243/2048 and γ=1805s·1140/2048. It has valuation v, so 1805B−s·601Q has valuation v. In QW_0=1805D^Kt+(1805B−s·601Q), a t of smaller valuation cannot work; at v or greater, exactly one of the three possible next trits is forbidden. After one block, the old seed contribution has gained 5q factors of three while the mark still has valuation v, so all later boundaries have the same valuation.

## Scope and archive bridges

[Table overlap atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/dc22090e964f01ccc1abbcad9f5743a145bdef58/translations/collatz/one-bit-geometric-seam-and-dyadic-orbit-cost.md): distinguish the dyadic trajectory cost from the static overlap. [Shortest power-of-three marks](https://github.com/eliottcassidy2000/math/blob/6ca75f062fe2af3982102bedf3431bd9aa8745a3/research/collatz-exact-shortcut-spacing-three-power-table-marks.md): a local valuation clock gives spacing, not physical height. [Capped inverse folds](https://github.com/eliottcassidy2000/math/blob/bb9160b9879c5cc2dbdd00229c51f981eeddbfef/research/gilbreath-exact-00100-reflected-bounded-sixteen.md): the Gilbreath reflected lift keeps the terminal row bounded at arbitrary reverse depth, whereas this periodic Collatz template cannot keep the common terminal height bounded. These are different systems, not a reduction.

BigInt replay checked both signs for 1≤q,K≤9 against all prescribed odd hops. The next question is whether varying the nonzero cores between equally spaced starts beats the periodic endpoint scale. This does not prove a bound across such nonperiodic words, a general stopping decoder, or Collatz.
