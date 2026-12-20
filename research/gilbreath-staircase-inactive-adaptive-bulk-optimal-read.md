# The inactive fine-clock bank is optimized in the bulk, not at the edge

[Euler's adaptive active-sheet theorem](https://github.com/eliottcassidy2000/math/blob/b038c39a3666fc2617175039952f510a3e5edf9a/research/euler-staircase-active-adaptive-bank-optimal.md) finds the q longest names optimal on that sheet. The inactive sheet has a different optimum: take q names near a single **interior maximizer of a bulk profile**, and adaptivity again cannot improve the leading constant. This leaves mixed-parity feedback unresolved.

Fix λ_1<λ_2 and fine log-odds t=λ_h/m. Set
```
ν(x)=sqrt(1−x²)/2,
H(x)= [x sqrt(1−x²)/(4π)] ∫_(λ_1)^(λ_2) [sin(ν(x)s)/ν(x)]² ds,
H_*=max_(0≤x≤1) H(x).
```
The ν=0 integrand is interpreted as s². For q→∞ with q=o(m), the supremum of TV across inactive-only named q-read transcripts is
```
(1+o(1)) sqrt(2/π) H_* sqrt(q)/m .
```
A consecutive bank on that parity near any maximizer attains this. For fair versus a small positive fixed λ, `H_* ∼ λ³/(24π)` as λ→0 and every maximizer tends to 1/√2. This differs from the [longest inactive bank](https://github.com/eliottcassidy2000/math/blob/08a43d96f8fb40967bc4b9f252b5a045413f297c/research/gilbreath-staircase-fine-clock-exact-edge-bank-tv.md), whose advantage is only of order q/m^(3/2).

## Bulk profile by a bounded-time oscillator

For inactive i set x=i/m, and rescale time by s=mt. The [Cauchy oscillator](https://github.com/eliottcassidy2000/math/blob/9cde825c16d4182d52337f45c53a9645fee4ea71/research/gilbreath-cauchy-oscillator-sharp-parity-detection-scale.md) has rescaled squared frequency `Ω_i(s/m)²/m²=ν(x)²+O(1/m)`, uniformly over i and bounded s. Rescale its solution by m/u_i. It has zero initial value and derivative −1, using the [inactive cubic profile](https://github.com/eliottcassidy2000/math/blob/f7729f1c2a7eeb440a46ddccdc441b4d066e38f5/research/gilbreath-cauchy-inactive-cubic-profile-and-information-growth.md). The Volterra integral equation (or the bounded-coefficient first-order system) gives
```
m w_i(s/m)/u_i = −sin(ν(x)s)/ν(x) + O(1/m)
```
on bounded s, uniformly including small ν. The explicit u_i² formula and Stirling give `u_i²/m²→x sqrt(1−x²)/(2π)` uniformly in x: on compact interior subintervals this is the usual central-binomial estimate, and the uniform bound by Cx√(1−x²) controls both ends. Integrate `K'_ii=w_i²/2` over the two times. Thus the actual Bernoulli contrast is `(H(i/m)+o(1))/m` uniformly in the names. H vanishes at the ends and is positive in the interior. For λ_1=0 and λ_2=λ→0, expand the integrand uniformly as s²+O(s⁴), giving the specified maximum from x√(1−x²).

## Optimal named bank, including feedback

Each entire inactive sheet differs in TV by O(1/m) from its product of actual marginals: the [determinantal product bound](https://github.com/eliottcassidy2000/math/blob/4e62659ce672f299751a716533da793e13233cac/research/euler-staircase-critical-parity-tv-gaussian-profile.md) uses max bias O(1/m), sum of squared biases O(1/m), both from the same oscillator on bounded positive or negative times. This approximation is uniform over decision trees by data processing, and the error is o(√q/m).

In the product experiment, let Δ_i be the contrast of the ith bit, μ_i its midpoint, and ε=max|μ_i−1/2|=O(1/m). A symmetric sensor of contrast `b≥max Δ_i/(1−2ε)` simulates any named bit: for outcome y use conditional probability `μ_i+(Δ_i/b)(y−1/2)` of reporting one. This lies in [0,1] and reproduces both hypothesis laws. A stock of q identical independent sensors can supply every adaptive request using one fresh sensor for each unread name. Its TV is asymptotic to `sqrt(2/π) b sqrt(q)`, by expanding the two product likelihoods about fair and applying the ordinary CLT to their linear density difference (the quadratic remainder has L² norm O(q b²)). Here `b=(H_*+o(1))/m`. Conversely choose q nearby inactive lengths around any interior maximizer. Their contrasts are all (H_*+o(1))/m; the same likelihood expansion relative to fair and the uniform product approximation attain this upper constant. The [marked observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinction is that the better place to put a read depends on which sheet is being observed. This is not a statement about actual prime adjacency.
