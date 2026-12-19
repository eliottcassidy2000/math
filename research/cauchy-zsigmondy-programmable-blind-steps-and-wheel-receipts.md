# Zsigmondy, the 2 and 6 blind steps, and the marked wheel receipt

This extends the [archived 7·3^j ladder and its clock at 49](https://github.com/eliottcassidy2000/math/blob/f269760db473b7b86fad1edb769ba7021eb509a5/research/collatz-seven-ternary-ladder-square-sum-births-and-zsigmondy-clock.md), [the prime-power clock atlas](https://github.com/eliottcassidy2000/math/blob/f269760db473b7b86fad1edb769ba7021eb509a5/05-knowledge/results/zsigmondy_clock_geometry_natural_numbers_20261209.md), and [the marked 18,540,463 wheel trace](https://github.com/eliottcassidy2000/math/blob/51e3e151495469a9a1c75b526718cd4913fa2e87/research/cauchy-gilbreath-wheel-free-turns-and-symmetric-towers.md).

For any positive odd seed M, use paired consecutive endpoints (M·3^j−1)/2 and (M·3^j+1)/2. At fixed starting rung j their **doubled** within-rail displacement at lag d is

    D_d = M·3^j(3^d−1).

Thus (3,4),(10,11),(31,32) is seed M=7, and Zsigmondy concerns differences across rungs, not primality of the endpoints or their Hamilton-path counts. Track the union of prime divisors of D_1,...,D_d. Call a step d>=2 blind if no new prime is added. Track also the stronger receipt L_d=lcm(D_1,...,D_d).

## Exact steps at seed 7, and an inverse theorem

By [Bang–Zsigmondy](https://webhomes.maths.ed.ac.uk/~chris/papers/n_squared6.pdf#page=6), 3^d−1 has a primitive prime for every d>=3; d=2 is the exception because 3+1=4. An odd prime q other than 3 is primitive exactly at d=ord_q(3). A primitive prime becomes invisible in the union precisely when already loaded into M. For M=7, the only such lag is 6: 3^6−1=2³·7·13, and 13 had appeared at lag 3. Thus the blind set is **exactly {2,6}** on the doubled ladder.

The coincidence with the symmetric-group indices is seed-dependent. In fact **any finite set S of integers >=2 containing 2 is the exact blind set of some odd seed**. For each d in S excluding 2, put every primitive prime divisor of 3^d−1 into M, once. These sets are finite, nonempty and pairwise disjoint by their distinct orders. No other d>=3 loses any of its primitive primes. Conversely every seed realizing S must contain all those primes, so their squarefree product is the least positive seed. For example M=35 makes exactly {2,4,6} blind; its minimality uses the exact primitive primes 5 for lag 4 and 7 for lag 6. The small-seed cases 1,5,7,11,13,35,385 were checked by exact trial division through lag 22.

## The stronger receipt never stalls

For every M,j and d>=2,

    L_d/L_(d−1) = Φ_d(3).

To see this, for an odd prime q not dividing 3 write r=ord_q(3), e=v_q(3^r−1). The running maximum valuation of 3^k−1, k<=d, jumps by e at k=r, then by one at k=rq^a, a>=1, by lifting the exponent. The valuation of each individual term is the sum of precisely those jumps whose indices divide k. For q=2 the jumps occur at 1 (one), 2 (two), and 2^a for a>=2 (one), since odd k gives valuation one and even k gives 2+v_2(k). By 3^k−1=product_{u|k} Φ_u(3), these jumps are exactly the valuations of Φ_k(3), by uniqueness of divisor-sum inversion. The fixed scale M·3^j cancels in all running-lcm ratios after lag 1. Each quotient is bigger than one: there is a primitive prime if d>=3, while Φ_2(3)=4.

At seed 7, lag 2 multiplies the running lcm by 4, lifting the exponent of the already-present prime 2 from one to three. Lag 6 multiplies the lcm by 7, adding precision 49 without adding a prime name. The factor of 2 in the displacement convention matters: if one uses undoubled displacements D_d/2, the lcm quotients are the same for d>=2, but **prime 2 first appears at lag 2** rather than lag 1, so only lag 6 is blind for seed 7 in that convention. Separately, in the classical binary example 2^6−1=63 the old primes are 3 and 7 and the new precision is 9, not 49.

## What the analogy does and does not say

For the wheel, the marked height stayed 3 as holes went 2→6→11, but the boundary changed. The simplest distinguishing probe is the same next left input 18,540,437: it charges 2 before the free right turn and 1 after. For Zsigmondy on the seeded ladder, the prime set stays fixed at lags 2 and 6, but the prime powers distinguish both steps. For the automorphism tower, S2 has a kernel in the conjugation map; S6 has a proper image of index two. These are opposite changes of the actual group map, not a genuine two-cycle or a transition between 6 and 2. The parallel is exact at the level of **which reading can miss a change**. It does not identify wheel payment with the cyclotomic multiplier, and the inverse seed theorem shows explicitly why the shared numerals are not a universal mechanism.
