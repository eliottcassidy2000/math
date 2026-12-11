# The clipped signed-window maximum is an order-reversing branch sensor

**PROVED as a consequence of the marked crossover law.** In the sparse two-ended signed-window crossover, impose the finite right cutoff a on the scaled positions above the threshold m, and condition on a nonempty observation. Let K count observed misses, Y be their last position, and μ=lim mp². When both branches have positive mass (0<μ<∞), a larger Y is evidence **for** the pre-arrival cluster if K is hidden, but evidence **against** it if K is known to be 1. Without the cutoff the maximum alone has no branch information. This is an observable-level distinction, not an identification with the tournament metagraph.

## Joint density before normalization

Use the [marked two-ended crossover](kaczynski_signed_window_far_tail_marked_cluster_crossover_20261211.md). Normalize the unconditioned probabilities by the expected tail-count scale A=(1−p(1−p))^(m−1) before taking the limit. The two unnormalized generating densities at 0<y<a are

    cluster:    e^(−μ) · z exp(−(2−z)y) · (1+exp(−2(a−y)))/2,
    singleton:  (1−e^(−μ)) · z exp(−y).

At a finite-board boundary with p(F/2−m)→a>0, the two-ended model is literal up to the midpoint. Beyond it, the monotone chain out of the pinned 1 must survive at least two steps instead of one. If that chain reaches the pinned 0 legality is impossible. Otherwise the two initial pinned-1 edges and one edge into the pinned 0 cost p²(1−p); each other chain comparison costs at most 1−p(1−p), since survival up to any comparison leaves the probability of a 1 no lower than its unconditioned value p. These geometric bounds summed over the overlapping range give o(A) (indeed O(pA) at fixed a). Thus the same truncated law applies.

To derive the first density, at the threshold survival of the rare clock gives raw weight e^(−μ). Conditional on survival there, take a fresh rate-one Poisson process, killed at an independent Exp(1) time. The clock survives to y with probability e^(−y); the density for a point in dy is dy, and the preceding count has generating factor exp((z−1)y). After that point there must be no additional point until the earlier of the killing time and cutoff a. Its probability is (1+exp(−2(a−y)))/2, by integrating a rate-one killing density against the independent Poisson void, with the atom for reaching the cutoff. The singleton branch is the independent intensity e^(−y)dy on the same interval. At z=1 integration gives the normalization

    Z = (1−e^(−μ))(1−e^(−a)) + e^(−μ)(1−e^(−2a))/2.

## Two likelihood ratios, opposite orders

Put C=e^(−μ), U=1−C. For the unmarked maximum, set z=1. The ratio of the cluster density to the singleton density is

    C(1+exp(−2(a−y)))/(2U),

strictly increasing in y. If K=1 is known, take the coefficient of z instead. The ratio becomes

    C(exp(−y)+exp(−2a+y))/(2U),

strictly decreasing on 0<y<a. A count ≥2 already identifies the cluster. Sending a→∞ makes the first ratio C/(2U), independent of y, but the second continues to vary.

The same formulas accept a partially read precursor tape whenever its limiting law is Poisson below m conditioned nonempty in the singleton branch and empty in the cluster branch. Inspecting a set of scaled length b without finding a point leaves the cluster weight C unchanged and replaces U by e^(−b)−e^(−μ). Finding a point already identifies the singleton. Thus how much the last point helps depends on both the clipping geometry and which extra mark has been read.

**Dictionary entry.** The operation is deterministic observation clipping, followed by projection to a maximum. The time readout is preserved, but the hidden count changes the direction of evidence for the branch; keeping the count restores the relevant likelihood. This is a literal marked point-process calculation. A tournament realization would require a physical edit or read operation implementing the clipping and two independent clocks, not just a matching scalar distribution.
