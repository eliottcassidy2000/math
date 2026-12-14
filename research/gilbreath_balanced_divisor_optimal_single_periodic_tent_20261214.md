# The exact balanced-divisor cap for a single periodic tent

Start with [Weil's periodic tent from height 1](https://github.com/eliottcassidy2000/math/blob/1215566594ea878eb8f79b5a8a5865fc53cad54d/research/gilbreath_bounded_periodic_two_toll_tents_for_every_fixed_prime_wheel_20261214.md) and [the six-prime exact walk frontier](https://github.com/eliottcassidy2000/math/blob/68eec972cdc05dda6197b9a10d533adcb6a46777/research/gilbreath_joint_depth_one_wheel_five_six_prime_frontier_20261214.md). Moving the floor as well as the cap makes a uniform, much smaller construction. The optimization here is over *single tents*, not all admissible unit-step walks.

Let W be a nonempty squarefree product of odd primes, and let Q be the largest divisor less than sqrt(W). Set R=W/Q. The minimal cap of a single ascending–descending unit-step tent whose period closes on the wheel is

    K=(R+Q)/2,    with floor L=(R−Q)/2.

At this cap there are arbitrarily many admissible laps on the entire wheel using one common phase. The path on the normalized gaps repeats (L,L+1,…,K,K−1,…,L+1). To have matching starting and ending gap heights on the two ribs, append L after any number of periods. Each rib then pays L+1 (in normalized units), not necessarily two. This tradeoff is essential.

**Lower bound in the tent class.** The mass of a period is K²−L². If a periodic tent avoids a wheel prime on arbitrarily many laps, its period mass must vanish mod that prime, since otherwise the lap starts eventually hit zero. Thus W divides (K−L)(K+L), and we can assign each wheel prime to one of these two factors. The resulting complementary divisors Q',R' satisfy K≥(Q'+R')/2. Among divisor pairs that sum is minimized closest to sqrt(W). The displayed L,K make the mass exactly W; Q,R are coprime, so L is coprime to W.

**Simultaneous local phases at this optimal cap.** Write T_j=j(j+1)/2. At prime p|W the two sets of cumulative positions are contained in the values T_j−T_(L−1) and T_L−T_j, since full-period mass is zero. With shift s, they avoid zero if the two discriminants

    1−8s+8 T_(L−1),    1+8s+8 T_L

are both nonsquares. Their sum is c=2+8L². At p=3 the unit L gives c=1, with pair (2,2); at p=5 it gives c=0 or 4, with pairs (2,3) or (2,2). At p≥7 and c≠0 the same quadratic character count as in Weil gives (p−2+2χ(c)−χ(−1))/4 positive pairs. If c=0 then (2L)²=−1, so −1 is a square and any nonsquare and its negative work. Thus there is a phase at each prime, and CRT combines them. Normalized positions can be transferred to physical prime candidates modulo the wheel when the gap multiplier 2m is a unit there.

**Scale.** Every closing one-tent construction satisfies K≥sqrt(W+1). By multiplying a subset of primes until just before the product crosses sqrt(W), one gets Q>sqrt(W)/p_max, hence K≤(1+p_max)sqrt(W)/2. In particular the optimal cap is W^(1/2+o(1)) along initial segments of the odd primes or after omitting a fixed finite initial set: Bertrand's postulate bounds p_max exponentially in the number of prime factors, whereas their product grows at least factorially. The square-root exponent is therefore optimal within this class.

| Wheel | Floor | Tent cap | Period mass |
|---|---:|---:|---:|
| 5,7 | 1 | 6 | 35 |
| 5,7,11 | 12 | 23 | 385 |
| 5,7,11,13 | 6 | 71 | 5,005 |
| 5,7,11,13,17 | 82 | 303 | 85,085 |
| 5,7,11,13,17,19 | 37 | 1,272 | 1,616,615 |

For the last wheel the best floor-one tent instead has cap 16,016, while the unrestricted walk frontier is already 29. A modular tent is not a consecutive prime run: any further prime not dividing its physical period mass eventually kills that particular repetition.
