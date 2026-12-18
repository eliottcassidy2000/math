# An exact crossover at every integer height of the totient tail

The [fixed-height tail law](https://github.com/eliottcassidy2000/math/blob/c762f82e92bec3f55b58eaa23e84fd8da1b00973/research/erdos50-fixed-height-tail-and-exact-endpoint-second-order.md) above a cutoff uses m=floor(s)+1 independent prime jumps on the scale of that cutoff. At an integer height j, there is a sharp transitional window where **j almost maximal jumps** and **j+1 ordinary jumps** contribute comparable probability. For each fixed integer j≥1, set A=log Y, V=T_Y/w_Y as in the fixed-height law. Uniformly for z in any fixed compact real interval,
```
 A^(j+1) P(V > j−z A^(−1/j))
   → I_(j+1)(j) + (max(z,0))^j / (j!)² .
```
For j=1 the crossover is the linear ramp π²/12+max(z,0), on the exact 1/log Y scale. It is a finite-core input for Erdős 50, not a bound at arbitrary moving centers.

## Distinguish the two ways to exceed

Use the same truncation at jump size ε=A^(−K), with K large in terms of j, and bound the discarded sum by δ=A^(−3) except for o(A^(-(j+1))) probability. This follows from its O(ε/A) expectation. At least j+2 retained selected primes have probability O((log A/A)^(j+2)), negligible. Fewer than j retained selected primes cannot get close to the threshold. For exactly j+1, the limit is I_(j+1)(j) by the same product-intensity approximation, after dividing by (j+1)! for ordering. The near-zero singularity remains harmless even below the integer threshold by O(A^(−1/j)): when one coordinate tends to zero, the other j deficits from 1 have total at most that coordinate plus O(A^(−1/j)). The added bound is O(A^(-1) log(1/ε)) and tends to zero uniformly for bounded z.

For exactly j retained primes and z>0, their deficits d_i=1−u_i are nonnegative and must satisfy Σd_i<z A^(−1/j). Each is therefore close to zero, where the jump intensity is (1+o(1))du/A, uniformly on these windows by the quantitative prime count (partial summation over relative polynomial-size intervals). The volume of the deficit simplex is z^j A^(−1)/j!, and dividing by another j! removes ordering. Thus this contribution is A^(-(j+1)) z^j/(j!)². For z≤0 it is zero since each retained jump is strictly below one. A threshold perturbation of size δ from the discarded tail changes the scaled z by o(1), so it does not affect the uniform limit, including at z=0. Absence of any other retained success costs 1+o(1) as usual.

The scale A^(−1/j) is forced: the j-th power of the deficit width supplies the one missing factor A^(-1). It differs from the tilted logarithmic width in the [large-height saddle](./erdos50-prime-core-tail-second-order-saddle.md), because here only finitely many near-cutoff jumps are being coordinated.
