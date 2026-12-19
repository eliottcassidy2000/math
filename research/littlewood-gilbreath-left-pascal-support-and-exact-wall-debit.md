# Left Pascal support and the exact anchored-wall debit

The [right-edge annulus certificate](https://github.com/eliottcassidy2000/math/blob/41687579f318080982e4c11b93888a40460c3c00/05-knowledge/results/gilbreath_prime_pascal_annular_support_erdos_20261212.md) gives arbitrarily many odd right-edge centers at every sufficiently late prime endpoint. For the separate problem of recovering the wall *after* a possible hot input, it is the **left** apex stream that drives the wall. Its parity also has unbounded support, with a simpler annulus argument because the origin is fixed. In particular, for actual primes, eventual binary bulk cooling is equivalent to an eventual unit wall. Neither eventual statement is proved here.

Write the odd primes q_0=3,q_1=5,… and half gaps g_j=(q_(j+1)−q_j)/2. Let h_n be the apex from the first n half gaps (n≥1). The ordinary Gilbreath wall starting with first gap 1 has w_0=1 and w_n=|w_(n−1)−2h_n|. This does not assume earlier wall values are 1. Compare the [next-gap capacity](https://github.com/eliottcassidy2000/math/blob/e546daf18f3cafd1fb93c335e7c52a7e66d23001/05-knowledge/results/ramanujan_gilbreath_next_gap_pascal_capacity_20261212.md), which asks whether a *fixed right boundary* allows a safe next input.

## Genuine primes supply infinitely many nonzero left apices

Set x_j=(q_j−1)/2 mod 2. Define y=P x on nonnegative indices, where P[n,j]=binom(n,j) mod 2. Every finite leading truncation satisfies P²=I by the Boolean-subset formula (count intermediate masks). Also y_n=h_n mod 2 for n≥1, because the prime half-gap parity is the first difference of x.

Given any k, use [Shiu, Strings of Congruent Primes](https://doi.org/10.1112/S0024610799007863) to choose two genuine consecutive-prime runs of length 2^k, one in each unit class modulo 4. Each run contains a site at an index t divisible by 2^k. Choose K so both sites are below 2^K. Their x values are opposite. By x=P y, some y_b must contribute to exactly one of their sums. Because the low k bits of both t indices are zero, b is a multiple of 2^k; because both indices are below 2^K, b<2^K. The b=0 term is common and cannot distinguish them. Thus some h_b is odd with k≤v_2(b)<K. Starting the next application at k=K gives arbitrarily many disjoint valuation bands; it does not give a useful rate or assert which individual valuation is hit.

If all sufficiently late h_n are 0 or 1, infinitely many are 1. After that time h_n=0 holds the wall and h_n=1 subtracts two until the wall reaches 1, where it stays. Conversely, if the wall is eventually 1, the displayed recurrence forces h_n∈{0,1} eventually. Thus there is no separate problem of guaranteeing recovery from a finite early failure once eventual genuine bulk cooling is proved. Guaranteeing **all** wall values are 1 would still require ruling out every hot input, not just eventual cooling.

## Exact debit on the active clock

Keep only updates with h>0, since h=0 fixes the wall. Let y=(w−1)/2 denote the current nonnegative integer excess, and y'=max(y−h,h−y−1) the next excess. Define the one-step loss
- L=2h−2 if h≤y;
- L=2y−1 if 0<y<h;
- L=0 if y=0.

The two branches give the identity
    h−1 = (y'−y) + 1[y>0] + L.
Thus with initial wall 1 and terminal excess Y the number B of bad post-update reads on the active clock satisfies the exact balance
    B = sum(h−1) − max(Y−1,0) − sum L.
This refines the [sharp active-clock upper bound](https://github.com/eliottcassidy2000/math/blob/64060070b7f110b083454ac3fb2ae6453af1ebf1/research/hadamard-gilbreath-sharp-active-clock-wall-budget.md). A new hot input while the wall is already bad costs at least one unit of the worst-case bound. Unit inputs cost no loss. Equality holds precisely when no hot input arrives before the previous one has cooled and at the terminal time the excess is at most one. An isolated input h=m+1 followed by enough ones attains B=m.

For a lower bound, a step with h≥2 cannot have both y=0 and y'=0. Each bad read can account for at most two such steps, so starting at wall 1 gives B≥ceil(number of hot inputs/2). Consecutive inputs h=2 attain this lower bound: the excess alternates 0,1,0,1,… . Zeros between active steps add physical time and no debit. To translate the bound to ordinary depths one needs the following zero-run lengths; the parity support proof does not bound them.

These are exact structural statements and an unconditional parity supply for actual primes, not an estimate on their hot apex stream.
