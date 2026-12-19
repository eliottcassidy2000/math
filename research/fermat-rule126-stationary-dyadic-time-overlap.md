# Exact same-column time overlap in the Rule 126 reset panel

Use the public single-cell orbit, the [domino factorization](https://github.com/eliottcassidy2000/math/blob/4f89d723af2c0f4973e2b7d87807706725ab80c0/research/rule126-domino-pascal-exact-single-seed-and-fixed-columns.md), and the [folded Stern–Pascal panel](https://github.com/eliottcassidy2000/math/blob/6a7178df851dde9cfe1102a85e9a227a5e03ef0b/research/littlewood-rule126-dyadic-live-measure-stern-pascal-duality.md). Let K=2^m, take columns 0≤x<K within any dyadic block of length L≥K, and number rows backward from its final row. Let N_m(h) count pairs of live cells at the same x and offsets d,d+h. Then

    N_m(0) = 3^m,
    N_m(1) = (3^m−1)/2,
    N_m(2^k) = 3^(m−1)−3^(k−1)       (1≤k<m).

For h≥K the overlap is zero. From a uniform live cell lag-one survival tends to 1/2, whereas every fixed even dyadic lag tends to 1/3. At the center every positive within-block lag instead has zero overlap, since only the final row is live there. The aggregation does not estimate the fixed-center statistic.

## Proof

The unfolded panel represents a live cell uniquely by x=d+2q+ε for disjoint-bit m-bit d,q and ε∈{0,1}. At each d its live set is invariant under x↦2K−1−x, hence so is the intersection of any two time rows. The intersection inside x<K is exactly half the unfolded count.

To keep x fixed at offset d+h, take d'=d+h and q'=q−b with b=floor((h+1−ε)/2); the corresponding ε' is uniquely determined. Require d',q' to remain m-bit nonnegative integers and to have disjoint bits. Under a uniform unfolded live cell the bit pairs (d_i,q_i) are independently uniform on (0,0),(1,0),(0,1).

If h=1 and ε=1, increment d and leave q unchanged. Read digits from the right: (1,0) continues, (0,0) stops successfully, (0,1) fails. Reject overflow. If ε=0, increment d and decrement q together. Now (1,0) continues both, (0,1) stops successfully, (0,0) fails. In both cases success probability is (1−3^(−m))/2.

For h=2^k≥2, subtract 2^(k−1) from q regardless of ε. At bit k−1, (0,1) stops the borrow, (0,0) continues it, (1,0) fails. Each surviving case uses the corresponding preceding test on m−k bits. Thus the probability is (1−3^(−(m−k)))/3. The unfolded count is 2·3^m times success probability; folding divides both numerator and denominator by two.

## Exact arbitrary lag and replay

For each ε start with carry c=0 and borrow u=0. At bit i try the three allowed digit pairs (d_i,q_i). Set a=d_i+h_i+c, v=q_i−b_i−u. Reject when both a and v are odd, otherwise pass to (floor(a/2),1 if v<0 else 0). Keep only the final zero-state count. Add the two ε counts, then halve. These four states count all pairs in O(m) arithmetic operations for every 0≤h<K. Direct Rule 126 simulation, using (left OR middle OR right) XOR (left AND middle AND right), agreed for all 1,022 lag/panel-size choices with m=1,…,9 and L=K. The closed dyadic formulas were also checked from the mask through m=10.

A working nonlinear reset yields exact *joint* observations, not just the Stern and Pascal margins. The [inherited-clock identity for Rule 30](https://github.com/eliottcassidy2000/math/blob/e0c6002c1e53f7201a529536c2057043eebffb6d/research/fermat-rule30-stationary-dyadic-forcing-clock.md) supplies no analogous control on the actual forcing or on the prize center. No Rule 30 or integer Gilbreath conjecture is resolved.
