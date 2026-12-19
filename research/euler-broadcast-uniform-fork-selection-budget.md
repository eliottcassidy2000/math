# Uniform control of favorable adaptive forks, including a chosen spine

[Hadamard's fixed-fork bound](hadamard-broadcast-favorable-fork-probability.md) pays for one named side likelihood. An exponential union over names still gives useful control, because the individual tails become superexponentially small once the budget is below the squared attenuation at that depth.

Fix a positive homogeneous binary channel, 0<λ=|1−p−q|≤ρ<1 with ρ the maximal tilted contraction, and a finite d-ary tree of height n. For a policy with at most m reads, put
```
L = ceil(log(m (n+1)^4)/(2 log(1/ρ))) + c0.
```
With probability at least 1−exp(−c n²) for all sufficiently large n, at every time and simultaneously on every named spine, every fork at residual depth h≥L has side field of magnitude at most 1/(n+1). This follows by applying the maximal fixed-fork bound with k=m and u=1/(n+1). For h≥L one has mρ^(2h)≪(n+1)^−4, so each failure has probability at most 2 exp(−c' n²). The at most n d^n named pairs are harmless. This is an event for the observed transcript prefixes, so applies also to the next leaf chosen from those prefixes.

For a chosen unread leaf, each path field H_j is its side field plus the transported downstream field g(H_(j+1)), with |g(t)|≤ρ|t|. Also |H_j|≤d B for all internal vertices, where B bounds a single child's transported log likelihood even for exactly observed children. Above the bottom L levels, the sum of absolute path fields is therefore at most (1+d B)/(1−ρ) by the geometric sum, not O(n). The log distortion of each edge's row-TV coefficient from λ is bounded by |H_j|. Remaining edges are bounded by ρ. Consequently, simultaneously for all policy steps off the exceptional event, conditional row TV is at most
```
C λ^n (ρ/λ)^min(n,L).
```
Summing the binary conditional KL bound gives total mutual information at most C' m λ^(2n)(ρ/λ)^(2 min(n,L)) plus O(m exp(−c n²)). Here m≤d^n suffices, since repeats convey no information. In particular if m=exp(αn) with α<2 log(1/ρ), the exponent in this bound is at most
```
−(2 log(1/ρ)−α) log(1/λ)/log(1/ρ),
```
up to subexponential factors. Compared with the direct bound O(mρ^(2n)), this improves the rate below the budget threshold when λ<ρ, but does not move the threshold. The deterministic bound [proved earlier](euler-asymmetric-tilt-has-logarithmic-depth-budget.md) charges worst-case tapes at L of order log(m)/log(1/ρ); the uniform high-probability cutoff halves that leading depth.
