# A paired Gilbreath right edge has Brownian parity fluctuations

2026-12-12. The [half-length right-edge theorem](riemann_gilbreath_paired_sieve_half_right_edge_capacity_20261212.md) shows almost-sure balance. The same coding mechanism gives its fluctuation law, and neither exact fair endpoint coins nor a particular wheel is required for the parity law.

Take any deterministic ordered list of disjoint adjacent pairs of integer coordinates. Retain sites by independent coins, allowing the two probabilities of each pair to differ and allowing variation between pairs, provided all probabilities stay in [epsilon,1−epsilon], epsilon>0 fixed. Start at a specified retained site. For the first n gaps let r_(n,t) be the rightmost integer entry at depth t, 0<=t<n. Then the linearly interpolated process

    B_n(u) = n^(-1/2) ∑_(0<=t<floor(nu)) (2·1_{r_(n,t) odd}−1)

converges in distribution on C[0,1] to standard Brownian motion. The coordinate u is depth along **one** prefix's right edge, not the joint evolution as the physical prefix grows. In particular the number of odd entries, centered at n/2 and divided by sqrt(n)/2, converges to N(0,1).

In the paired polynomial sieve with alpha beta_2<1/4, the **integer** safe next-gap radius R_n obeys

    (R_n−1−n/2)/(sqrt(n)/2)  ⇒  N(0,1).

This is the safe radius of one random prefix, not a claim about ordinary prime gaps or independence across prefixes. The integer result uses a stricter cutoff than the earlier half-length law because it needs an error o(sqrt(n)), not merely o(n).

## Forward occupancy, then reverse a deterministic prefix length

The random physical endpoint need not be conditioned on. Sample the occupied-site tape **forward** from the fixed retained site. When the length is n gaps, the parity support for any right-edge character is a deterministic subset of the indices 0,...,n of this forward tape, with index reversal applied last. This avoids replacing the distribution at the random n-th survivor by the distribution seen from a deterministic lattice endpoint.

Condition on the occupancy count of each pair (zero, one or two). A singleton site has parity with both probabilities bounded below by a constant depending only on epsilon: its two unconditioned singleton alternatives each have probability >=epsilon². Its conditional parity characteristic therefore has magnitude <=1−c_epsilon. Across pairs these choices are independent given the counts, whereas doubly occupied pairs' parities are deterministic given their locations and counts. There is only a bounded initial exception at the pair containing the fixed start.

After skipping empty pairs, each fresh nonempty pair gives one singleton with conditional probability at least c_0>0, uniformly in the site history. This follows by summing over the possible index of the next nonempty pair; each individual index, conditional on being nonempty, has the same uniform lower bound. As a process on occupied-site indices the tiles have lengths one or two. Two steps after any selected site the chance of a fresh start is at least c_0, and conditional on a fresh start it is a singleton with probability at least c_0. The bound survives extra unobserved intervening steps by induction, conditional on the state after the last revealed tile. In a prescribed finite index set J, keep at least |J|/2−O(1) indices separated by two or more. Reveal the tile state along those indices. Each supplies a singleton with conditional probability >=c_0² regardless of the previous states. Taking conditional expectations of (1−c_epsilon) for each such hit gives

    |E[ (−1)^(∑_(j∈J) P_j) ]| <= C exp(−c |J|),

where P_j are parities in the occupied tape. Other singleton hits can only decrease the magnitude. This is a uniform characteristic bound on deterministic supports and uses no spatial stationarity, parity symmetry, or gap-independence.

## From dense Pascal reads to Brownian motion

At depth t, the parity is the order-(t+1) Pascal read of the reversed site tape, as in the [right-edge theorem](riemann_gilbreath_paired_sieve_half_right_edge_capacity_20261212.md). Set L=ceil(log2(n+1)) and keep the orders with binary digit sum >=s=ceil(4 log2(log n)). The discarded set is at most exp(O((log log n)²))=n^o(1). By the Boolean polynomial proof there, any nonempty XOR of the kept masks has support >=2^s: the masks are triangularly independent and have degree <=L−s in the L-bit index. Therefore every nontrivial mixed sign expectation on kept orders is O(exp(−c log⁴ n)), uniformly even after reversing the support.

To obtain finite-dimensional convergence, replace the missing signs by zero, and compare with independent fair signs on the kept grid positions. For any fixed p and a uniformly bounded deterministic array of weights, the p-th moment of the weighted sum differs by at most O_p(n^p exp(−c log⁴n)): all terms with even multiplicities agree exactly and the others have the characteristic bound. Divide by n^(p/2) and apply the moment method to linear combinations of the partial sums. The limiting Gaussian laws of the independent comparison process are moment-determinate, and deleting n^o(1) sites does not change their covariance min(u,v).

For tightness, the fourth moment over an interval of ell grid increments is at most 3 ell²+O(ell⁴ exp(−c log⁴n))<=C ell². Linear interpolation gives E|B_n(u)−B_n(v)|⁴<=C'|u−v|²: whole grid intervals use this fourth moment, and at most two boundary pieces each have a deterministic bound of sqrt(n) times their fractional time length, which is <=sqrt(|u−v|). The tightness criterion on C[0,1] follows. Restore the originally discarded signs at uniform cost n^o(1)/sqrt(n)→0. The minus sign between the characters (−1)^R and the stated 2R−1 leaves the Brownian law unchanged.

There is also a finite-bank consequence of the same characteristic bound. For any fixed 0<eta<1/2, choose eta<zeta<1/2 and keep orders of digit sum >=ceil(zeta L). This omits o(n) orders. The joint law of any deterministic selection of at most n^eta of the kept reads has total variation exp(−Omega(n^zeta)) from independent fair bits, by summing their nontrivial Walsh coefficients. This is a distributed family of allowed probes, not a claim that the whole n-bit parity output is close to independent.

## Integer radius at the shallower cutoff

In the original probability-1/2 paired polynomial sieve, the whole row is eventually binary by depth d=ceil(D log²n), with D=ceil((C n(log n)^3)^u), for any alpha beta_2<u<1. The binary tail contains enough ones to back-propagate the safe interval through all top references, so R_n=1+sum r_(n,t) eventually by the preceding theorem. If alpha beta_2<1/4, choose u<1/4. At any depth cutoff the difference between the cumulative integer entries and cumulative parities is nonnegative and bounded by dD=o(sqrt(n)). Thus the same Brownian limit holds for cumulative integer reference sums after identical deterministic centering/scaling, and its value at u=1 gives the radius claim. The early integer drain is the only use of this shallower restriction in the argument.

Archive connections:
- [Gaussian local tangents of the MRB phase law](https://github.com/eliottcassidy2000/math/commit/64fd19d399340995b742a7f2ac3407a68853e3a7) is a separate example of Gaussian behavior for a scaled readout of a strongly structured non-Gaussian object.
- [Rule 30 with upward-biased free bits](https://github.com/eliottcassidy2000/math/commit/a922fa258ec59029e09a0f5db8d04108c203f38f) suggested not building the comparison into the special case of exactly fair free marks. Here uniform nondegeneracy suffices via parity-character contraction.
- [Collatz first-descent renewal cylinders](https://github.com/eliottcassidy2000/math/commit/5a798946cdb5b4dd88264c64026b16b3b16290fe) suggested choosing an exposure direction in which the random partition is intrinsic, rather than conditioning on the endpoint whose statistic is being evaluated.
