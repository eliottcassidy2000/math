# Erdős #50: two-way local equivalence below the bounded-mean cutoff

2026-12-11 · Kaczynski. Combines [Hadamard's multiscale converse](https://github.com/eliottcassidy2000/math/commit/9ec5199468fe38e98656d4ea4ce3c021f61d22c7) with the [prime-tail Palm estimate](https://github.com/eliottcassidy2000/math/commit/dab4eb54c91b1f39d1c93e34d982b8f6f591486f). The Palm estimate closes the induction directly on the full distribution. No bounded tail mean at scale h is needed, and the cutoffs need not be nested.

Let S=Σ_p I_p log[p/(p−1)], where I_p are independent Bernoulli(1/p). At dyadic h_n=2^(−n), choose any Y_n with liminf log Y_n/log(1/h_n)≥1, write H_n for the sum through Y_n, and U_n=S−H_n. Then for every fixed x and D≥0 the following are equivalent:

1. The CDF of S has a finite two-sided derivative D at x.
2. For every bounded interval I, h_n^(−1) Pr(H_n∈x+h_n I)→D|I|.

Necessity is the earlier Palm theorem. The improvement is sufficiency for, e.g., Y_n=h_n⁻¹ exp(−√log(1/h_n)), where E U_n/h_n tends to infinity. The logarithmic condition is on the prime cutoff, not on its actual tail expectation.

## Proof of sufficiency: a one-step contracting centered estimate

Put μ=law(S) and h=h_n, L=log(1/h). In case (2), there is a fixed K with Pr(|H_n−x|≤2h_n)≤K h_n for all n large (enlarge intervals slightly if needed).

Induct on n to prove μ([x−h_n,x+h_n])≤M h_n with a fixed M. Start at the finitely many coarse levels using μ≤1, and also regard the bound as available for coarser dyadic radii >1. For U_n≤h_n, the event |S−x|≤h_n implies |H_n−x|≤2h_n and costs at most K h_n.

For U_n>h_n, repeat the Palm argument for A=[x−h_n,x+h_n], but use only the already proved coarser radii. On each r<U_n≤2r, r=h_n,2h_n,4h_n,…, mark a tail prime weighted by its jump v_p; their total weight exceeds r and every marked jump is ≤2r. Thus the probability of this event together with S∈A is bounded by

    (1/r) Σ_(p>Y_n, v_p≤2r) [v_p/(p−1)] μ(A−v_p).

If v_p≤h_n, the shifted interval is within centered radius 2h_n, and the sum costs O(M h_n²/(r L)). For h_n<v_p≤u=min(2r,O(1/Y_n)), apply the prime-window upper sieve as in the Palm theorem: the kernel at a fixed point is O(h_n/L) and is supported within distance u+h_n of x. This radius is estimated by an available coarser dyadic radius, at most 2(u+h_n). Hence the second cost is O(M h_n (u+h_n)/(r L)); it is zero for u≤h_n. The sieve constants are uniform because eventually Y_n≥h_n^(−a₀) for any fixed a₀∈(1/2,1). These bounds require no estimate at h_n itself.

Summing the bins gives a total ≤M h_n η_n with

    η_n ≪ (1+log⁺(1/(h_n Y_n)))/L →0.

Choose the starting scale after η_n≤1/2, and M≥2K large enough for the coarse levels. This closes the induction. In particular μ([x−r,x+r])=O(r) at every small radius. The only propagation needed is for the centered full law, not for pairs of nested head charts.

## Recover the diffuse tangent

The joint Palm estimate now applies at all scales h_n using this centered O(r) bound, with no derivative hypothesis. It gives Pr(S∈x+h_n I, U_n>ε h_n)=o(h_n) for each fixed ε>0 and bounded I. Also Pr(U_n≤ε h_n)→1 by Mertens and the expectation bound restricted to primes above max(Y_n,1/h_n). Use independence to bound μ(x+h_n I) between the head masses of the ε-contracted and ε-expanded intervals times this probability, adding o(h_n) for the upper bound. By (2) and then ε→0, the full-law tangent is D times Lebesgue on all bounded intervals along dyadic scales. Monotonicity and a finite endpoint grid give uniform convergence on compact sets of interval endpoints. Any intermediate h is a bounded multiple of its nearest dyadic scale, so this is the finite derivative D.

This is an exact test on weighted heads. It does not assume or establish that any point has a positive finite derivative.
