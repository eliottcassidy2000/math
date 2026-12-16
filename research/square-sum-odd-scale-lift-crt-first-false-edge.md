# The alternating square-sum lift sees roots of ±1 at odd scales

Extend the [ternary sharp window](https://github.com/eliottcassidy2000/math/blob/5c5f434a9993243e296f15a6e3d0e0b604b53cfe/research/square-sum-ternary-alternating-lift-sharp-induced-window.md) to any odd m>1. Use F±(x)=m²x±(m²−1)/2. The two shores stay disjoint and every cross-shore incidence or nonincidence remains exact. Same-shore edges occur at precisely the following positive source sums s≥3:
```
 plus:  s=(z²+1)/m²−1    with z²≡−1 mod m²;
 minus: s=(z²−1)/m²+1    with z²≡ 1 mod m².
```
This comes directly from the shifted square equation. The minimum on each shore is obtained by taking the least positive admissible z producing s≥3, or infinity if none. Once s_min is the minimum across both shores, the largest full induced window on both copies of 1,…,H is floor(s_min/2), because the largest sum of distinct labels ≤H is 2H−1 and every integer from 3 through that maximum occurs. This is exact also for small m.

The plus shore has no edges at any size precisely when some prime divisor of m is 3 mod 4. Indeed modulo an odd prime, −1 has a root exactly in class 1 mod 4; such roots lift uniquely to prime powers by the unit derivative 2z, and CRT combines them. If m is a prime power, the minus shore has only roots ±1 mod m², hence s_min,minus=m²−1, independently of the residue class of its prime. In particular **every power of an odd prime 3 mod 4** has the original sharp window, not just powers of 3. For a composite with several prime types the minus shore keeps independent ± signs at each prime power, so the earlier cutoff need not survive.

Two exact hostile examples:
* m=5: z=7 has square −1 modulo 25 but produces s=1, which is not a physical pair. The next root z=18 produces s=12, the actual first plus edge. The minus shore first gives 24, so the window is H=6 (first false pair 5+7).
* m=15: the plus shore is empty; the least positive nontrivial root of +1 modulo 225 is z=26 (−1 modulo 9, +1 modulo 25). It produces s=4, so the full induced window collapses from the prime-power prediction 112 to 2. The first false edge is between source labels 1 and 3 on the minus shore: their images are 113 and 563, summing to 676.

Thus the graph-lifting symmetry holds for all odd scales *across* the cut, while on one shore the first lost mark is a quadratic split/inert sign and on the other it is a collection of independent local choices. This is a literal CRT distinction akin to the marked modular wedge, not a statement about Hamiltonicity of the full square-sum graph.
