# A smaller stochastic forecast codebook from a stopped copy process

Take the fair-parity cap-two fold and a fixed cut, with uniform error epsilon over all histories. Let rho=|1-2q| in (0,1). The [shared-state converse](https://github.com/eliottcassidy2000/math/commit/e91d99070fed90dd0275ab9d8ba3d6fc50483e51) gives a lower exponent C(q). The following explicit positive construction improves the exponent-one upper bound whenever h_2(alpha)+alpha<1, where

    alpha = 1/log_2(1+1/rho).

Specifically the worst-cut stochastic codebook has size at most

    (1/epsilon)^(min(1, h_2(alpha)+alpha)+o(1))

in the range alpha<1/2; elsewhere keep the deterministic exponent-one bound. This is a fixed-cut forecast codebook, not a globally time-consistent HMM or a prime-gap model.

After an all-even history, the known old-history offsets can be transformed by inverse fresh Pascal into a prescribed tape v. Before the first fresh odd position J, decoded outputs are v_i XOR iid Bernoulli(q). The event J is independent and P(J>=k)=2^-k; at J emit the marked 1, then a fair tail. Thus each decoded bit before J can be produced by an independent copy marker of probability rho: marked sites copy v_i (its complement if q>1/2); unmarked sites are fair.

Keep at most the first t copy marks among the first L positions, deleting the rest. A hidden state now consists of the retained positions and the bits to copy there. Its weight depends on the history, but each state's decoding law does not. The unmarked tail is still simulated until J, and past J is fair. Include the already-odd law as an extra state. The number of states is at most 1+sum_{j=0}^t binom(L,j)2^j.

Couple with the exact forecast using the same markers, fair bits and gate clock. The two laws can differ only if J>L, or the (t+1)-st original marker appears strictly before J. If G is a geometric waiting time on {1,2,...} for a marker, E(2^-G)=rho/(1+rho). The second failure probability is therefore at most (rho/(1+rho))^(t+1), because waiting times are independent. The gate cost is charged before the truncation bound, rather than approximating a full fixed-length channel at exponentially small error.

Choose L=ceil(log_2(2/epsilon)) and t=ceil(log_2(2/epsilon)/log_2(1+1/rho)). Both failure terms are at most epsilon/2 and t/L tends to alpha. The binomial sum bound yields the stated exponent when alpha<1/2. For example rho=1/64 gives alpha=1/log_2(65), and h_2(alpha)+alpha<0.815. As rho tends to zero this exponent tends to zero, unlike the earlier exponent-one upper bound. This does not yet meet the common-state lower exponent.
