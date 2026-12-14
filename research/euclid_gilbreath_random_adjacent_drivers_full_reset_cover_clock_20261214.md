# Exact full-bank reset time for random adjacent drivers

The [single-midpoint absorption law](https://github.com/eliottcassidy2000/math/commit/ebdf5de61e9a119e14ee3d3337b05e2db376ea3d) has a joint upgrade. Take independent drivers N and N+1, with probabilities p and q=1−p, 0<p<1. Start with all heights 0,…,N+1, and ask that each input parity rail has separately collapsed (not that the two parity outputs coincide). The exact expected number of physical folds is

    N/p + N(N−1)/(2pq).

For fair drivers this is 2N², not an N² log N coupon-collector bound. The shared words correlate the midpoints. For N=9, the worst individual mean is 90 while the whole bank has mean 162. This is a supplied iid alphabet, not a prime-gap model assertion.

## The jointly killed midpoints give a cycle cover

Order midpoint labels as 0,N,1,N−1,2,…, with 0 the absorbed state. Now extend the two *unkilled* moves to involutions A and B of this path of N+1 labels: A swaps positions (0,1),(2,3),…; B swaps (1,2),(3,4),…; both fix unmatched endpoints. On a live midpoint these agree with the physical move until absorption. For each initial label its killing time is exactly the first time the corresponding unkilled trajectory visits 0. Hence the set of initial labels killed by time t is the set of preimages of 0 under the successive products of A and B, including the initial 0.

D=BA is an (N+1)-cycle (its orbit moves through the even positions and then back through the odd ones). Each involution conjugates D to its inverse. Also B fixes 0 and A(0)=D^−1(0). If P_t is the product of the first t moves in physical order, its inverse preimage P_t^−1(0) stays put when the next letter is B, and when it is A moves one D-edge in direction (−1)^(t+1). Thus the entire killed set is the visited set of one cycle walk: with independent probability p it takes a step in the alternating deterministic direction; otherwise it holds. Lifting this nearest-neighbor walk to the integers, covering all cycle labels is equivalent to the running range first reaching N. The original parity rails collapse exactly when all their adjacent pairs (midpoints 1,…,N) have merged.

## The range growth clock

After a new extreme is reached, the next direction points inward, because direction reverses on every tick, including holds. At range r≥1, between the two extremes relabel positions 0,…,r and by symmetry start at the right boundary r with next sign minus. Denote mean exit times by T_+(j) and T_−(j), with next attempted directions indicated. With n=r+1,

    T_+(j)=1+q T_−(j)+p T_−(j+1),
    T_−(j)=1+q T_+(j)+p T_+(j−1),

using T_+(-1)=0 and T_−(r+1)=0. The first equation after elimination gives centered second difference −2/(pq) through j=r−1; the right boundary gives T_+(r)=1+q T_−(r). Solving yields T_+(j)=(j+1)(n+q−(j+1))/(pq) and T_−(r)=r/(pq)+1/p. The initial range-zero waiting time is geometric with mean 1/p, fitting the same rule. Sum the increments for r=0,…,N−1. The increment laws are also independent by the strong Markov property: the current extreme and its inward phase give the same law after reflection, so no earlier orientation or location remains.

The exit-time formula was checked by directly solving the finite linear equations for ranges 0 through 8 and biases 1/5,1/2,4/5. The walk reduction gives the exact result for every N and p. This does not assert that consecutive primes produce independent drivers.
