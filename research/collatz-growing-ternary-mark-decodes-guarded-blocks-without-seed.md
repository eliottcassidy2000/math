# One growing ternary mark reads the entire guarded-block ledger, without the seed

Answer the growing-wheel question for the [independent guarded intervals](https://github.com/eliottcassidy2000/math/blob/1ef01c68469cba7a4f1a8da5c2efd9fb9ff91a9d/research/collatz-fixed-wheel-interior-queries-linear-gap-loss-lower-bound.md). Keep the named guards and lengths, and let each core be either A^R, A=(1,3), or B^R, B=(2,2), giving one unknown bit per block. The proof applies to both signs and to actual distinct finite seed realizations. No residue of the initial seed is supplied.

In odd-height coordinates the two cores have the same slope (9/16)^R. The intercept difference is
```
(s/8) * sum_(j=0)^(R-1) (9/16)^j
```
for sign s. It is a 3-adic unit, since the geometric sum is 1 modulo 3. The common prefix guard does not alter an intercept difference between equal-slope maps. A common suffix of s_i unit odd hops multiplies it by (3/2)^s_i, so the intercept difference at the end of block i has exact valuation s_i. Let H_i be the number of odd hops in block i, including its guards; H_i>s_i.

At the end of block r, expand the affine composition as
```
endpoint = U·initial_seed + V + sum_(i<=r) b_i D_i,
v_3(U) = H_1+...+H_r,
v_3(D_i) = s_i + H_(i+1)+...+H_r.
```
Here V is the known all-A intercept; changing the known sign applies a unit. These valuations strictly decrease with i, because the difference between consecutive ones is s_i+H_(i+1)−s_(i+1)>0. Each is also strictly below v_3(U). Working with table labels rather than heights only multiplies the differences by the unit 4 and changes the baseline.

**Exact decoding at precision 3^P.** A single marked boundary read identifies precisely the block bits whose valuations are <P. These are a suffix. To recover them, subtract V and read the lowest marked digit modulo 3: the latest visible bit is 0 or a known nonzero trit. Subtract its exact contribution and proceed toward earlier bits. The unknown initial seed is invisible to every digit used in this process. Conversely if a bit is outside the visible suffix its contribution vanishes modulo 3^P. Even across different seeds the endpoint cannot distinguish that bit as long as P is at most the oldest slot one is attempting to read: the whole initial-seed coefficient then vanishes too, irrespective of how CRT supplied the seed. In particular the least precision for one read to decide intact-versus-one-break in this named family equals the least precision for it to reconstruct all r bits:
```
P_min = 1 + s_1 + H_2+...+H_r.
```
At P_min the input seed still disappears, since H_1>s_1. Dropping one digit leaves the isolated break in block 1 invisible.

When all final guards have the common length s, precision P<=s sees no block bit. For P>=s+1, a bank restricted to block boundaries can cover up to floor((P−1−s)/H_max)+1 blocks per read by grouping into consecutive chunks and reading at their right ends. Any one such read covers at most floor((P−1−s)/H_min)+1, so the orders of these upper and lower observation budgets agree. Thus an increasing ternary mark trades linearly increasing precision for a wider observation window, while a fixed wheel cannot do so. This extends the [local suffix reading](https://github.com/eliottcassidy2000/math/blob/595f032d0548a42157e6793d244cd3d45c1306a4/research/collatz-interior-ternary-checkpoints-exact-gap-bit-slots.md) to the guarded repeated cores and removes the need for an initial residue in the reconstructed frame. It is not a fixed-seed Collatz descent certificate.
