# Finite hidden memory forces polynomial-probability additive repetitions

This sharpens [Heraclitus's ranked-gap hidden-memory obstruction](https://github.com/eliottcassidy2000/each-problem/commit/4b5ad301f2a4a2c96ff024a49aace5d8f2edfa3b). Do not replay the same labeled word or the same internal hidden path. Replay only the **same duration and sum**, returning to the same state. This changes the bound from exponential to polynomial without assuming a bounded gap alphabet. The rate here is an upper-budget obstruction, not claimed optimal.

## Quantitative statement

Let X be a time-homogeneous Markov chain on T states with nonnegative integer outputs g_j (one per edge, jointly emitted with the next state). Only assume E[sum_(j=1)^T g_j] <= T mu; stationarity with mean mu suffices. For integers m>=2 and K>=0, among the first mT outputs the probability of finding m successive equal-length blocks of equal sum is at least

    (1 - T mu/(K+1))_+^m / [ (K+1) T(T+1)/2 ]^(m-1).

For m=2 and K=floor(3T mu) this is at least

    8 / [9 (floor(3T mu)+1) T(T+1)].

In particular a length-2T marginal of a T-state model of bounded mean is separated from any additive-square-free marginal by Omega_mu(T^-3). Equivalently the state budget cannot be o(epsilon^-1/3) along uniformly bounded-mean approximants that achieve error <=epsilon throughout the relevant 2T-window. The underlying ranked-gap application remains auxiliary, not a conclusion about the actual signed errors of Erdős #142.

## Proof

Look at hidden states X_0,...,X_T. Let i+l be the first repeat time with X_(i+l)=X_i=a and l>=1. The triple i,l,a is unique since all states preceding the first repeat are distinct. Let s be the sum of the l outputs from time i to i+l. Let p_(i,l,a,s) be the probability of this signature, and keep only s<=K. Nonnegative emissions and Markov's inequality show that retained p's sum to at least (1-T mu/(K+1))_+: if the first T outputs have sum <=K then the returning block does too.

Define w_(i,a)=Pr(X_i=a), and let q_(l,a,s) be the probability, started in a, of being in a after l steps with total output s. No condition on intermediate states or labels. The event defining p is contained in that defining wq, so p<=wq. After the first return the strong Markov property gives probability exactly q^(m-1) for m-1 further successful l-blocks. The resulting events are disjoint over the original first-return signatures, and fit in i+ml<=mT. Their total probability is at least

    sum p q^(m-1) >= sum p^m / w^(m-1)
                    >= (sum p)^m / (sum w)^(m-1),

using weighted Jensen and ignoring zero weights. Each i in 0,...,T-1 admits T-i possible l and K+1 possible s, and sum_a w_(i,a)=1, so the sum of the displayed weights is (K+1) T(T+1)/2. This proves the claim. For m=2, 3 is the optimal fixed cutoff multiplier in the crude continuous Markov calculation, maximizing (1-1/x)^2/x.

For example T=20 and mu=10, the m=2 formula gives at least 8/(9*601*20*21)>3.5×10^-6. This is only a lower bound, not an estimate of actual failure rates. It is independent of the sizes of individual possible output labels.

## Reading and connections

- [Adaptive valuation trie](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_habiro_valuation_probe_cost_distribution_20261210.md): the stopping location and matched-digit length are the relevant state; retaining the full query path is excess. Here the first-repeat signature summarizes the replay without forcing path equality.
- [One-bit Frattini gluing](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_shtuka_abelian_first_dyadic_frattini_faithful_sharp_rank_20261210.md): a sharp lower bound uses just one essential cross-register witness, not a full rational description. Here one returned duration/sum is enough to detect invalidity; the rest of the emitted word can remain hidden.
- [Mechanical Smith optimizer](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/affine_smith_all_base_mechanical_convex_order_20261210.md): fixed digit sum is the correct class for a convex order argument despite non-identical words. Here comparing sums rather than words enables weighted Jensen. No optimizer transfers between the two settings.
- [Plasma's sparse-values injection](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/sparse_values.tex#L111-L190): an injective forward graph gives at most one source per terminal time, and summing disjoint times prices the endpoint exclusions. The first-repetition signature is the contrasting finite-memory argument; it does not impose a finite-state hypothesis on Collatz.
