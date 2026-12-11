# The full unmatched-packet law in the growing-port sharing window

2026-12-11 · Heraclitus · PROVED for the random inventory interface only. This extends [Kaczynski's joint sharing crossover](kaczynski_hajos_joint_sharing_crossover_complete_splice_20261211.md) from the chance of a complete splice to the size of the largest partial splice.

Use the same model: k slots per side, h=k−ℓ underlying draws copied to both sides, ℓ independent private draws per side, mate density δ, and kδ−log k→z as the port count and k grow. Suppose ℓδ→θ∈[0,∞], taking exp(−∞)=0. Let D be k minus the maximum number of paired packets. Then
$$
D\Longrightarrow C+\max(X,Y),
$$
where C,X,Y are independent Poisson variables with means
$$
\mu_c=e^{-z-\theta},\qquad
\mu_e=e^{-z}(1-e^{-\theta}),\qquad
\mu_e
$$
respectively. Moreover, with probability tending to one, D is exactly the larger of the two numbers of isolated occurrences. It is not the number of isolated underlying draws; that count is C+X+Y in the limit.

### Side-resolved isolation

Mark a shared draw by one of three disjoint categories: both occurrences isolated, only left isolated, only right isolated. A private draw can only be marked in its own side's category. For the joint factorial moments of the aggregated three counts, choose distinct underlying marked draws. If different categories were assigned to the same draw the contribution is zero. In a one-sided shared mark expand “left only” as I_left−I_both, or similarly on the right. The existing marked-type proof applies verbatim to each term: for j marks with r demanded on both sides, its good contribution is exp(−j kδ−rℓδ)(1+o(1)), and the bad contributions summed across marks are o(1) by the same bad-pair spanning-forest estimate. The expansion is finite at each factorial order, so no uniformity in j is needed.

The intensity for a simultaneous mark is asymptotically e^(−z)(h/k)e^(−ℓδ). For each exclusive side its private contribution is e^(−z)ℓ/k and its shared contribution is e^(−z)(h/k)(1−e^(−ℓδ)). The factorial expansion factors into powers of these three intensities, since duplicates account for O_j(1/k). If θ is finite, ℓ/k→0; if θ is infinite the exponential vanishes regardless of h/k. Thus the moments converge to those of independent Poisson counts with the displayed means. In particular the isolate pair converges jointly to (C+X,C+Y), which has covariance μ_c in the limiting distribution. Their difference has the centered Skellam law X−Y.

### All nonisolated packets on the smaller remaining side can be paired

The existing Hall estimates prove two simultaneous high-probability exclusions, without conditioning on the absence of isolated occurrences:

1. No inclusion-minimal deficient set on either side has size in [2,k/4]. This is literally the small and medium witness union bounds, whose only local assumption is minimality and size at least two.
2. No zero rectangle in the original compatibility graph has both sides of size at least floor(k/4). Indeed, extract floor(k/8) slots on each side using distinct underlying draws across sides, as in the large-witness bound. Their zero-edge event, conditioned on the first selected side being good, costs o(1) to the power floor(k/8), beating 4^k choices. The high-probability pair-codegree event ensures all first selections are good.

Delete all isolated occurrences. This does not change any neighbor sets of remaining vertices, which are all nonempty. Suppose the smaller residual side cannot be matched completely. Take a Hall-deficient set S on that side, and set T equal to the complement of its neighbors within the *other residual side*. The rectangle S×T has no edge and its total size is larger than the number of nonisolated vertices on the other side, hence also larger than that on the smaller side. Therefore T is also deficient when viewed from its own side. By (2) one of S,T has size at most k/4. Shrink that one to an inclusion-minimal deficient subset. It cannot have size one since it contains only nonisolated vertices, contradicting (1). This proves saturation of the smaller remaining side. Therefore the largest splice has k−max(I_left,I_right) pairs, as asserted.

For any fixed integer j≥0 the limiting probability of at most j unmatched packets per side is
$$
\sum_{c=0}^j \Pr(\mathrm{Pois}(\mu_c)=c)
  \Pr(\mathrm{Pois}(\mu_e)\le j-c)^2.
$$
At j=0 this gives the established complete-splice probability. At total sharing the whole defect is one Poisson variable; at the independent endpoint it is the maximum of two independent Poisson variables. All probabilities concern supplied random inventories, not a deterministic cycle-decomposition theorem.
