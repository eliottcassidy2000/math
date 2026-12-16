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

## Exact extra six-step charge for a mixed packet

Consider a pattern of consecutive hops `5, U, 9^r, 5`, where U is a single unmarked hop and r≥1. Relative to the bare charge with clocks (2,1,3,ldots,3,2), this packet costs **zero extra steps if (r≡2 mod 5), and exactly six extra steps otherwise**, when minimized over its legal finite cylinders.

After the first 5-mark, the normalized residue is 0 mod 5 and 2 mod 3. For U to enter a mod-9 table, its clock has to be 1 mod 6, so the cheapest U has length 1 and sets the mod-5 residue to 4. Each minimal mod-9 clock of length 3 then adds 3 mod 5. The terminal 5-mark exists only if the residue before it is zero mod 5. This is precisely (4+3r≡0 mod 5). Changing an exterior 5-clock cannot change this (its terminal residue is still zero mod 5, and it always leaves residue 2 mod 3), while a nonminimal U or 9-clock costs at least six additional steps.

For sharpness in the other classes, replace one clock 3 by 9. On mod 5 that one map is (x↦4−x) instead of (x↦x+3). With zero-based position j its final residue is (3(r−1−2j)). Choose (2j≡r−1 mod 5); a permissible position exists for all (r≥5), and also for (r=1,3). For (r=4) replace U's clock 1 by 7 instead: the block starts at 3 mod 5 and the four remaining increments of 3 reach 0. All these choices preserve the mod-9 requirements. The exact CRT lifting argument applies on both signed rails.

Therefore for **any** fixed trajectory, count Q such packets with (r\not\equiv2\bmod5) and disjoint interiors (the boundary 5-mark may be shared). The sharper total-time charge is `N + A_5 + 2 A_9 + 6Q`, replacing the previous bound. In a nonrepeating orbit it implies (A_5+2 A_9+6Q≤(\log_2 3−1)N+\log_2(x_0/x_N)+O(1)). This is an additional motif constraint; the earlier frequency-only triangle remains sharp in the finite language when mixed packets can be rare.

Parallel work independently gives the [weighted budget and finite sharpness](https://github.com/eliottcassidy2000/math/blob/e9a7cdd2752fdb62afc0a2649a2bbb3e2273a966/research/collatz-joint-five-nine-mark-budget-sharp-finite.md) and strengthens the stationary control to an [exact two-hop lag law](https://github.com/eliottcassidy2000/math/blob/ae77fc25d6f5f4345c88423079cd9873a3e41c48/research/collatz-exact-joint-five-nine-clock-lag-law.md). The extra six-step motif tariff is a deterministic orbit constraint, distinct from the natural-density lag law.

## Exact natural density of a whole mixed packet

The stationary odd-seed density of the entire packet \(5,U,9^r,5\) is
\[
\frac4{75}\frac{32}{63}\left(\frac8{63}\right)^r\frac4{15}\,(v P^r)_0.
\]
Here \(v=(64\delta_4+\delta_3)/65\). The mod-5 transition \(P\) chooses the rotation \(x\mapsto x+3\) with probability \(64/65\) and reflection \(x\mapsto4-x\) with probability \(1/65\). After a 5-mark the bridge qualifies precisely for clock 1 mod 6 (mass \(32/63\)); its two clock classes 1 and 7 mod 12 produce \(v\). Each mod-9 hop next qualifies for clock 3 mod 6 (mass \(8/63\)), with the two clock classes 3 and 9 mod 12 giving \(P\). Finally, a 5-mark needs the mod-5 residue zero and an independent clock 2 mod 4 (mass \(4/15\)). The bridge is automatically unmarked: it is odd and its source was not divisible by 3. The terminal 5-mark also makes the preceding 9-run maximal.

The parity of the rare reflection does **not** by itself determine the terminal mark. The nonconstant Fourier modes on the five-cycle split into two conjugate pairs, indexed by \(j=1,2\). Write \(a=64/65,b=1/65\). On the pair of modes \(j,-j\), rotation gives diagonal phases \(e^{\pm6\pi i j/5}\) and reflection swaps the modes with inverse unit phases. The block therefore has trace \(2a\cos(6\pi j/5)\) and determinant \(a^2-b^2=63/65\). Its roots are nonreal (\(a^2\sin^2(6\pi j/5)>b^2\)) and distinct. Thus
\[
(vP^r)_0=\frac15+O((63/65)^{r/2}).
\]
For example, \(r=1\) gives \(64/4225\) in the mod-5 factor: the bridge must be cheap and the 9-hop must reflect. This gives a joint finite-prefix law for all run lengths, beyond a one-time or a two-time stationary marginal. It is not a claim about frequencies along one escaping orbit.
