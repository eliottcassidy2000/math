# One joint budget for the mod-five and mod-nine Collatz seams

Take positive odd heights x_i on either signed shortcut rail s=±1. Let h_i≥1 be the number of shortcut steps to the next odd height, and m_i=4x_i+s. A p-mark means p divides both endpoint tables. The [individual deeper-mark result](https://github.com/eliottcassidy2000/math/blob/8bd77dd766db17ec9657e53e3fef7e8325b6779f/research/collatz-persistent-mod-three-occupancy-and-deep-mark-losses.md) charges each modulus separately. Here is the exact joint charge and its limit.

## Marks share one time budget and cannot fire together

The endpoint relation is
```
2^h m' = 3m + s(2^h+1).
```
So a 5-mark requires h≡2 mod 4; a 9-mark requires h≡3 mod 6. Those time classes are disjoint. For counts A_5,A_9 in N hops, total shortcut time is at least N+A_5+2A_9. Meanwhile the odd-height product gives
```
sum h = N log₂3 + log₂(x_0/x_N) + Σ log₂(1+s/(3x_i)).
```
On a nonrepeating infinite orbit the last sum is bounded by the [signed reciprocal budget](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md). Consequently
```
A_5 + 2A_9 ≤ (log₂3−1)N + log₂(x_0/x_N) + O(1).
```
In particular at least (2−log₂3)N−O(1) hops lose both marks, and if each is retained equally often, each can be retained on at most (log₂3−1)/3 ≈ 19.50% of the hops in the limit. These are one joint constraint, not independent probabilities. Define lost marks L_p=N−A_p: the weighted loss is at least (4−log₂3)N−O(1).

There is a directed exclusion too: a 5-mark cannot be immediately followed by a 9-mark, because h even forces m'/s≡2 mod 3, whereas a 9-mark must start at zero modulo 3. The reverse is allowed: normalizing r=m/s modulo 45, the path 0 → 18 → 26 with clocks 3,2 carries a 9-mark then a 5-mark. (The endpoint 26 is the residue 1+(3·18+1)/4 mod 45.)

## Why the residue machine alone cannot improve the limiting joint inequality

Keep r modulo 45 with transition r' = 1+(3r+1)2^(−h) mod 45. The whole clock class is read modulo 12. It has three exact minimal-cost cycles:
* r=42 with h=1 stays at 42, retaining neither mark.
* r=5 with h=2 stays at 5, retaining only the 5-mark.
* Starting at r=0 and repeatedly taking h=3, r stays zero modulo 9 and advances by 3 modulo 5, returning after five hops. Every hop retains only the 9-mark.

Bounded connecting paths exist: from 5 to 0 use clocks (1,9), from 0 to 5 use (10), from 42 to 0 use (3), and from 0 to 42 use (1,7). Thus arbitrary limiting proportions p_5,p_9 with p_5+p_9≤1 can be approximated by concatenating long tours, with average duration tending to 1+p_5+2p_9. In particular every point in the joint time-budget triangle is approximable by finite cylinders, approaching its growth boundary from below if needed. Actual finite realization follows from the fixed parity-word residue and CRT with 45. Any prescribed finite odd-hop word is a shortcut parity word obtained by writing 1 then h−1 zeros for every hop, with a terminal 1 to mark the last odd height. The legal seed set is one dyadic class; the named residue r imposes an independent odd congruence. One can additionally avoid finitely many seeds giving repeated heights (different times have different bare slopes). This is not the claim that the tours occur on one infinitely escaping orbit. A stronger asymptotic restriction needs more than the residue machine and its average time.

## Exact natural-density controls on the finite-prefix language

Under the limiting uniform distribution of odd seeds, the finite gap list has independent marginals Pr(h=j)=2^(−j), by the dyadic cylinders just described. The initial mod-45 residue is independent of these clocks. After two hops, the mod-9 state no longer depends on its starting value, because two transitions have linear factor divisible by 9. Conditional on all clocks and on the starting mod-9 state, the current mod-5 state is still uniform (every mod-5 transition is a permutation).

In this stationary finite-prefix calculation, a 5-mark has mass (1/5)(4/15)=4/75. The mod-9 start is zero with probability 16/63: the preceding r modulo 3 is zero with probability 2/3 (odd preceding clock), or 2 with probability 1/3 (even preceding clock); entering zero modulo 9 requires, respectively, h≡3 or h≡1 mod 6. Thus the 9-mark has mass (16/63)(8/63)=128/3969. Conditional on a 9-mark, the next 5-mark still has probability 4/75, whereas conditional on a 5-mark the next 9-mark has probability zero. This asymmetry is arithmetic, not a mixing assumption. Enumerating the 12 clock classes with exact weights 2^(12−h)/4095 independently reproduces the 16/63 mass. Do not read these natural densities as empirical frequencies on an individual escaping orbit.
