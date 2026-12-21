# Exact terminal clock at all powers of three

Extend the [mod-3 reset jump law](./collatz-reset-jumps-fixed-wheel-equidistribution-with-mod3-clock.md). Start at 1/2 and let N_t be the reduced odd numerator after t bits, conditional on the final bit O. The numerator updates are E: N↦N, O at time j: N↦3N+2^j. Let j₀=t>j₁>⋯ be the times of the final odd steps, counted backwards.

Modulo 3^k, truncating after k odd operations gives the exact readout
```
N_t ≡ sum_(i=0)^(k−1) 3^i 2^(j_i)   (mod 3^k)
```
provided at least k odd steps occurred. Otherwise keep the initial 3^o term and all o odd positions. Thus the 3-adic readout forgets everything before the k-th last odd, but it does not forget the actual distances between those final odd positions. Taking each j_i modulo 2·3^(k−i−1) suffices, since that is the order of 2 modulo the corresponding power (the standard order lifting follows from 2²=1+3). As one consequence, the stationary leading term at 3^k can be studied on a finite clock with time period 2·3^(k−1), rather than as a time-homogeneous residue chain with state independent of t.

At k=2 the final gap G=t−j₁ has geometric law Pr(G=g)=2^(−g) under the fair tail, up to the exponentially rare event that no earlier odd exists. Therefore
```
N_t ≡ 2^t + 3·(-1)^(t−G)  (mod 9),
Pr(G odd)=2/3,  Pr(G even)=1/3.
```
At a fixed time phase t mod 6 there are exactly two mod-9 labels, with masses 2/3 and 1/3. Over a full six-phase average they become uniform among the six units: each parity class of t runs through its three possible leading powers, and addition by ±3 permutes that class. This last assertion is for the plain terminal distribution only; a simultaneous real-height weight can correlate with G and needs to be retained in the finite clock separately.

This is a local arithmetic refinement of jump marks, not a statement about actual primes.
