# Prime-price lower bound for greedy successor coverage

On width q=2^n, label an XOR board by 1,…,q (coordinates x=label−1). Let M_q be any set of odd XOR differences, possibly the odd coset of a linear repair kernel of any rank. Let P_q count distinct records (d,p), where d is a selected XOR difference and p is a prime realized as an endpoint sum at that difference. Write U_q for the number of unordered prime-sum repair pairs, including their multiplicities. Let A_q count actual [A203069](https://oeis.org/A203069) successive pairs with both labels ≤q and difference in M_q. The bound also holds for opposite-parity successive pairs in the order restricted to these q labels. As q tends through powers of two,

    P_q log q ≥ 2 A_q − o(q),

uniformly in the family M_q. The coefficient 2 is sharp, already at rank one. This is a macroscopic prime-price bound, not an exact estimate of the finite 64-row tradeoff.

## Proof

By the [isolated-prime and reset estimate](https://github.com/eliottcassidy2000/math/blob/main/research/a203069_isolated_prime_pulses_and_seam_excess_bits.md), only O(q/log q) positions through q+8 are displaced. The restriction to labels 1,…,q changes only O(q/log q) neighboring pairs compared with the identity order, since a change can occur only adjacent to a displaced position or within O(1) of the endpoint. The ordinary order has exactly q/2^k consecutive pairs of XOR difference d_k=2^k−1 for every 1≤k≤n. Thus uniformly in M_q:
    A_q = q Σ_{d_k∈M_q} 2^(−k) + O(q/log q).

For a single d_k, all repair sums are exactly 2^k+1+2^(k+1)t for 0≤t<q/2^k, each counted once as a distinct sum for this difference. For each fixed k this is an odd residue class modulo 2^(k+1); the prime number theorem for fixed progressions counts (2+o(1))q/(2^k log q) primes there. Counts for different XOR masks are disjoint as records, even if they share prime values. Sum just the masks with k≤K, for fixed K. The loss from omitted natural-successor classes in the comparison to 2A_q is at most 2q·2^(−K). The finite-modulus error is uniform in M_q. Take q to infinity, then K to infinity. At M_q={1}, the two main terms match, proving sharpness.

Equivalently, if a family captures positive asymptotic fraction α of greedy successors, it must include at least (2α−o(1))q/log q prime-sum records (and therefore at least that many unordered pairs). In a fixed rank this is a lower bound on the arithmetic rejections paid for actual useful steps. For P_q=0, Littlewood's separate Linnik argument is stronger because it controls the small remaining tail with a power saving.

## Exact leading spectrum for fixed low-bit kernels

If M is independent of q and all its masks are <2^h for fixed h, every individual mask d has w(d) set bits. Its sums split into 2^(h−w(d)) distinct odd residue classes modulo 2^(h+1), each filled in the bulk of [0,2q]. Each record at d represents exactly 2^(w(d)−1) unordered pairs: the selected bits of x can be chosen arbitrarily, and exchanging endpoints complements exactly those bits. Hence
    U_q log q/q → |M|,
    P_q log q/q → 2 Σ_{d∈M} 2^(−w(d)),
    A_q/q → Σ_{k:2^k−1∈M} 2^(−k).
The difference between the two limits after doubling the second equals precisely 2 times the mass of the non-prefix masks. Thus fixed low-bit masks pay a strict extra price for displacements that can never be an adjacency in the identity order.

## Rank rigidity at maximal successor coverage

The prefix words d_1,d_2,… are linearly independent over F₂: their highest occupied bits are distinct. Consequently a rank-r linear kernel captures asymptotic fraction at most 1−2^(−r) of all successors. The only kernel attaining this in a sequence of boards is eventually the low-r-bit space: if any d_1,…,d_r is absent, the coverage weight misses the maximum by at least 2^(−r−1), before the vanishing displacement error. All d_1,…,d_r together span exactly that low-bit space. Its odd masks' weights give the exact prime-price coefficient
    lim P_q log q/q = 2·(1/2)(1+1/2)^(r−1) = (3/2)^(r−1).
Thus e.g. rank three maximizing the actual successor fraction approaches 7/8 and pays (9/4)q/log q prime-sum pairs. This asymptotic rigidity does not claim the small-width Pareto front can be read off from the limit.

Correction: the distinction between a record and an unordered pair was first pointed out by [Cauchy](https://github.com/eliottcassidy2000/math/commit/6075677e1bebcb36852cd5faf30ef8563364c55e). The sharp coefficient 2 in the first bound holds in both conventions, witnessed by the weight-one mask. The fixed rank r low-bit space has exact unordered-pair coefficient 2^(r−1), while the distinct-record coefficient is (3/2)^(r−1).
