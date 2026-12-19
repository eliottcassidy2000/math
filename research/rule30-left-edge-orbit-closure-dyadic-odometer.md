# The Rule 30 moving edge closes to a dyadic odometer

Write the single-seed Rule 30 row at time t in moving coordinates b_j(t)=F^t(seed)_(j−t), j≥0. Set negative indices to zero. Then exactly
```
b_j(t+1)=b_j(t) XOR (b_(j−1)(t) OR b_(j−2)(t)).
```
This uses the same left-permutive frontier as the [moving-trace inverse](https://github.com/eliottcassidy2000/math/blob/63272b57adbaf25c2a53a4423d1faa6122440789/research/eca-left-permutive-moving-trace-exact-completion.md), but captures a different view of the *single* orbit.

Each finite leading prefix evolves by a triangular permutation of binary words. Its period P_m on this orbit, counting indices 0 through m, is a power of two: if a prefix repeats after P steps, the next bit is translated by a fixed XOR on each P-step lap, so its period is P or 2P. Here P_0=1. The periods are unbounded. If they were bounded they would stabilize, giving an actual return of the entire infinite moving row to the seed. But the largest nonzero moving index is exactly 2t, by the rightmost advance of one at each ordinary time step: outside the old support the new rightmost site has inputs (1,0,0) and outputs 1.

It follows that the orbit closure in the space of moving rows, in the finite-prefix topology, is topologically conjugate to addition by 1 on the 2-adic integers. Indeed the allowed prefixes are exactly the prefix orbits Z/P_m, their forgetful maps are reduction, and the inverse limit is Z_2 since the powers P_m are unbounded. This gives a periodic time register for every fixed edge-relative site, but the original center reads b_t(t), whose observation index moves with time. The result does not show eventual periodicity or nonperiodicity of that diagonal.

There is an exact dyadic finite certificate for comparing the edge period profile: P_m divides 2^m, and the smallest m with P_m>2^j is exactly the smallest positive occupied moving index at time 2^j. To prove the latter statement, a prefix agrees with its initial state at 2^j iff its period divides 2^j. This turns the first location where a clock doubles into an orbit-only observation, not an ensemble argument.
