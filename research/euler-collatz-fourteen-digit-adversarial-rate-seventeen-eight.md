# Exact fourteen-digit Collatz inverse rate with sharp terminal-unit overhead

Extend [Gauss's thirteen-digit full-vector clock](https://github.com/eliottcassidy2000/math/commit/20c4b772e81c3404cc67f7e032752cfbbc5ba136) to read depth k=14. Use exactly its paired-shore corrected cost V and terminal-unit initial vector. The half-table has 3^13=1,594,323 entries. Exact comparison of all entries gives
```
V_116 = V_108 + 17.
```
This is a proof by full vector equality, not by a hash or an apparent recurrence of maxima. Translation invariance propagates it to every later time. Thus the exact adversarial digit-reveal rate at depth fourteen is 17/8, and the sharp terminal-unit bound is floor((17h+34)/8). The maximum charge 8*(max V_h+1)−17h through h=116 is 34 at h=6; address 2023 mod 2187 really requires 17 steps in the unrestricted terminal-unit problem, so the additive numerator cannot decrease. The same bound is an unconditional upper bound for actual fixed positive unit endpoints; optimality of the leading rate concerns only the finite-information game.

Replay the cited thirteen-digit code with k=14, replace the normalization multipliers 104,223 by 8,17, replace the vector increment 223 by 17, and execute only verify(true,108,116,34). The recurrence and paired quotient are otherwise unchanged. A projective rolling hash was used solely to find the candidate lag; the certificate uses exact entrywise difference comparisons. Depth phase 8 after time 108 replaces the 104-phase clock at the previous precision, another example that adding residue digits need not lengthen the auxiliary time axis.

Archive roles: the Berggren circle at 27 motivates the unit-table orbit ordering, the Pisano full-vector return demands exact equality of the whole named clock, and the compact folded-horizon policies separate memory from the period of the optimal rate. No unverified ordinary-terminal equality or forward descent result is asserted.
