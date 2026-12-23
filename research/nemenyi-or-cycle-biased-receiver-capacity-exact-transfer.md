# Biased OR-cycle receiver capacity: exact four-state transfer and Gaussian law

2026-12-23. Separate pure signed-cycle mathematics motivated by the triangle-free incidence-13 selector work, which has a distinct physical closure. On a cyclic OR bank, the edge with forbidden bit c_i forbids x_i=x_(i+1)=c_i. A robust pin set is a set of sites at which every binary assignment extends to a satisfying assignment. Write M_L for maximum cardinality of such a set on a cycle of length L≥3.

Mark the repeat sites R={i:c_(i−1)=c_i}. By the exact path relation, for two or more pins universality is equivalent to each consecutive pin gap containing an internal repeat. Thus M_L=max(1,alpha(C_L[R])). Indeed choose one internal repeat per gap, which are nonadjacent; conversely an independent set of at least two repeats admits a pin between each cyclic pair. There is always some universally pinnable single site: odd alternating words with exactly one repeat can force only that one site, and an even cycle admits either alternating phase. This is the same deterministic receiver statistic as in the fair case.

Now assume independent c_i, P(c_i=1)=p, q=1−p, 0<p<1. Let s=pq.

**Theorem.** The exact probability generating function is

    E z^M_L = tr(A(z)^L) + (−1)^(L+1)(p^L+q^L) z^floor(L/2)
              + 1_(L even) 2 (pq)^(L/2) (z−1),

where, with states (last color, previously chosen repeat)=(0,0),(0,1),(1,0),(1,1),

    A(z) = [ 0  qz  p  0
             q   0  p  0
             q   0  0 pz
             q   0  p  0 ].

In particular the limiting rate and variance are

    mu = (1−s)/(2+s),
    sigma² = s(1−s)(5−2s)/(2+s)^3.

One has E M_L=mu L+o(1), Var M_L=sigma² L+o(1), and (M_L−mu L)/sqrt(L) converges in law to N(0,sigma²). At p=1/2 these reduce exactly to mu=1/3, sigma²=2/27. As bias increases, mean robust capacity grows toward L/2, but its fluctuation intensity is not obtained by replacing the repeat flags with independent Bernoulli variables of their marginal density.

## Exact transfer proof

For a color transition from c to d, the repeat flag is 1 iff c=d. At a nonrepeat site the greedy independent-set state resets to zero. At a repeat site one selects it iff the previous site was not selected. This greedily selects ceil(run length/2) in each finite repeat run. Assign the transition a factor P(d) z^(new greedy flag). This gives precisely the four by four displayed matrix. A trace counts all cyclic sequences of these states, with weight equal to the probability of the color word times a power of z.

If there is any nonrepeat, the greedy state is uniquely determined around the circle, and it is a maximum independent set of the repeat-induced subgraph. If all sites repeat, the color word is constant; for even L the cyclic greedy choice has two possible states, for odd L none. Its actual maximum independent set has size floor(L/2). The probability p^L+q^L of these constant words gives the signed correction. Finally alpha=0 only if the colors alternate at every site, which is possible only for even L with probability 2(pq)^(L/2). Replacing zero capacity by one contributes the last term. This establishes the exact formula, with no independence assumption for the repeat flags.

## Spectral deductions

The characteristic polynomial of A is lambda times

    lambda^3 − [s+(1−2s)z] lambda − sz.

To see this, the two rows corresponding to chosen-repeat states are identical. For nonzero eigenvalue their coordinates agree, and the remaining three-coordinate matrix has rows [0,p,qz], [q,0,pz], [q,p,0]. At z=1 its nonzero eigenvalues are 1,−p,−q, as seen from factorization (lambda−1)(lambda²+lambda+s). Hence the simple dominant root lambda(z) is analytic near 1, and all other eigenvalues and the two explicit corrections are exponentially smaller there. This yields log E exp(t M_L)=L log lambda(e^t)+O(theta^L) uniformly in a sufficiently small complex neighborhood of t=0 for some theta<1 (shrink the neighborhood as needed).

Implicit differentiation at z=1 gives

    lambda'= (1−s)/(2+s)=mu,
    lambda'' = [2(1−2s)mu−6mu²]/(2+s).

Since lambda(1)=1, the first two cumulants per site are mu and mu+lambda''−mu². Substitution simplifies the latter to s(1−s)(5−2s)/(2+s)^3. Taking derivatives of the exponential remainder proves the moment statements; substituting imaginary t=u/sqrt(L) and Taylor expanding the analytic log proves the Gaussian limit. This argument remains valid at p=q when the two subdominant roots coincide: their modulus stays separated from the dominant root, and their trace contributions are counted with multiplicity.

If a hypothetical independent repeat flag had marginal probability u=p²+q²=1−2s, its greedy density would be u/(1+u)=(1−2s)/(2−2s), rather than the true (1−s)/(2+s). The true density minus the hypothetical density is −s(1−4s)/[(2+s)(2−2s)] ≤0, strict at a nonfair interior bias. Thus ignoring the local shared color information systematically overestimates capacity.

## Archive bridges

[Gilbreath cyclic Zeckendorf compressed fibers](https://github.com/eliottcassidy2000/math/blob/77fd84512ed2d39a10a4aac1c3d34052e066a376/05-knowledge/results/gilbreath_cyclic_zeckendorf_trace_compressed_fiber_transfer_erdos_20261212.md), [Rule30 recurrent run languages](https://github.com/eliottcassidy2000/math/blob/77fd84512ed2d39a10a4aac1c3d34052e066a376/research/euclid-rule30-recurrent-run-language-exact-pair-return-counts.md), and [October Mersenne switch F21 parity compression](https://github.com/eliottcassidy2000/math/blob/77fd84512ed2d39a10a4aac1c3d34052e066a376/05-knowledge/results/mersenne_switch_parity_f21_compression_20261006.md) share the principle that a cyclic transfer with a remembered previous state must be corrected on periodic extremal words. Here bias turns the two-state fair trace into a four-state color-and-greedy trace. The capacities concern freely selectable sites in the OR model, not prescribed physical ports, actual consecutive primes, or a proof of unrestricted Erdős #151.
