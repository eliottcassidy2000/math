# Logarithmic quotas for the resolved Pell wing

Use the [independent resolved-wing coupon clock](https://github.com/eliottcassidy2000/math/blob/3c474d9a4ab2b551d05a458ac851dc750cafe05e/research/erdos367-marked-pell-wing-independent-clocks-extreme-coupon-cutoff.md) and the [varying-ratio marked coupling](https://github.com/eliottcassidy2000/math/blob/d30d313a8ed06f1b8d70cb77137e2aef34388c5c/research/shannon-erdos367-marked-pell-first-hit-unbounded-moment-transfer.md). Instead of hitting every named Pell wing once, require a quota of distinct hit times at every label. This is still the averaged marked search (ratio uniform on a compact positive interval), not a claim about a fixed arithmetic ratio or the powerful-part conjecture.

Choose a growing number m=m_e of labels that are individually resolved for every ratio in the compact interval. Each label has length 1/(4H). Let C_k be the first tick by which each of the m labels has received at least k hits. The existing labelled block coupling gives independent Poisson(μ) counts at horizon floor(4H μ), in joint total variation, throughout μ=O(log m). The proof carries over without modification: the discarded-tick, marked-rounding, multi-hit, and parameter-freezing errors in the pinned proof are polynomial in e divided by a positive power of H over this horizon. Here m is at most polynomial in e. In particular it preserves the tiny count-deficit events after aggregating over all m labels.

## Fixed quota

For fixed k≥1, put n=k−1. With natural logarithms,
```
μ_m(u)=log m+n log log m−log(n!)+u.
```
Then Pr(C_k≤4H μ_m(u))→exp(−exp(−u)). At this horizon the underfilled labels converge, after rescaling j to j/m, to a Poisson process of intensity exp(−u) on [0,1]. With probability tending to one every underfilled label has exactly k−1 hits: each lower count has an additional factor O(1/log m).

## Quota proportional to log m

Now take an integer quota k_m with n=k_m−1 and n/log m→α∈(0,∞). Define s_m>1 by
```
n (s_m−1−log s_m)=log m,
η_m=1−1/s_m.
```
The exact cutoff, including its order-one location in scaled time, is
```
μ_m(u)=n s_m + [−(log(2πn))/2 + log(s_m/(s_m−1)) + u]/η_m.
```
The cover probability again tends to exp(−exp(−u)). The coefficient η_m controls the cutoff width. Keeping the exact integer n in this formula avoids losing an order-one shift to rounding k_m. In contrast to the fixed quota case, the logarithmic correction to the leading root ns_m is **negative**.

### Proof and the leftover marks

Let N be Poisson(μ), and write μ=ns_m+y, y=O(log n). In the lower tail, the mass at n dominates up to the factor s_m/(s_m−1): the mass at n−j divided by the mass at n is (n)_j/μ^j, which tends geometrically to s^(−j), with s=lim s_m>1. It is dominated by a uniform geometric sequence. Stirling and the expansion n log(1+y/(n s_m))=y/s_m+O(log² n/n) therefore give
```
m Pr(N≤n)
 = [s_m/(s_m−1)] (2πn)^(−1/2) exp(−η_m y) · (1+o(1)).
```
At the displayed cutoff this tends to exp(−u). Independence in the Poisson model gives the cover probability and transfers through the joint total-variation coupling.

There is also a marked leftover law. Conditional on being underfilled, the deficit from n, namely n−N, tends to a geometric variable on {0,1,…} with probabilities (1−1/s)s^(−j). Counts at distinct labels are independent in the Poisson model, so for any fixed disjoint label intervals and deficit categories the missed-label counts converge to independent Poisson variables with means given by the corresponding interval lengths times exp(−u) times those geometric probabilities. This gives the spatial Poisson process of remaining labels with independent deficit marks. It uses the full marked count vector, not just the total number of Pell hits. It does not claim convergence of cover-time expectations from total variation at fixed u alone.

The logarithmic-quota window is an exact analogue of retaining the [marked first-hit side](https://github.com/eliottcassidy2000/math/blob/8e0eb2dd7ef59ffa0291113d39579163257faf87/research/collatz-fourteen-step-affine-cutoffs-one-step-potential.md) rather than just the terminal height, and of separating [several tiers of protection](https://github.com/eliottcassidy2000/math/blob/8c5fd7d49462a48d2fa82d42c58f7898306851d0/research/euler-brier240-minimum-bank-two-erasure-frontier.md) rather than counting a phase once. The sign change of the log correction comes from a Stirling density at a moving Poisson tail, not from changing the Pell interval width.
