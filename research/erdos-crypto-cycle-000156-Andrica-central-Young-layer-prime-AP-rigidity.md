# 000156 — central Young layer forces a prime arithmetic progression in a thin cube-root collar

Cycle 223/223, complete ordered wrap to 157. Independent arithmetic building on 155 and Weil's earlier rough-triprime Ferrers antichain (independent parallel width argument). Here we examine the complete middle-layer candidate rather than claim that a maximal antichain must equal it.

Let r=P^(1/3), H=2√P+1, ε=log(1+H/P). Suppose v≥28 distinct odd primes q_1<...<q_v all have span D≤√r/10 and that every distinct index triple with i+j+k=S=floor(3(v+1)/2) has product in (P,P+H). Then the q_i must form an exact arithmetic progression. Consequently
D≥(v−1) ∏_(ℓ prime≤v)ℓ
when P is sufficiently large, and necessarily v≤(1/6+o(1))log P by the prime number theorem for the primorial. In particular a thin central layer with v>(1/6+η)log P cannot occur. Only a sparse certificate of at most4(v−2) of its triples is needed to force the progression, as below.

Proof. Put b_i=log q_i and Δ_i=b_(i+1)−b_i. For i,j∈[1,v−1], set k=S−1−i−j. If 1≤k≤v and each of (i+1,j,k),(i,j+1,k) consists of distinct positions, comparing those products proves |Δ_i−Δ_j|≤ε. For adjacent i,i+1 (1≤i≤v−2), there is a shared admissible j: allowed j intervals from k∈[1,v] intersect [1,v−1] in a common interval of length at least floor(v/2)−1. For each of i and i+1 discard at most six j's: equality or adjacency to i, k=i or i+1, and k=j or j+1 (the last two linear equations permit at most one integer j). Since v≥28 leaves ≥13 common candidates, at least one survives BOTH sets of exclusions. This gives |Δ_i−Δ_(i+1)|≤2ε from at most four named triples. Across all adjacent increment pairs, at most 4(v−2) triples suffice. Exact zero residuals would make the logarithmic labels an affine ramp, so this is a quantitative kernel description rather than a rank assumption.

Since all central products lie in (P,P+H), q_min≤(P+H)^(1/3) and q_max≥r. Thus every factor is within D+o(1) of r. Set δ=max Δ_i≤D/(r−D−1). The actual integer second difference is
q_(i+2)−2q_(i+1)+q_i=q_(i+1)[e^(Δ_(i+1))+e^(−Δ_i)−2].
By Taylor, absolute value≤(r+D+1)[2ε+e^δ δ²]. With D≤√r/10 this is .01+o(1)<2. Every difference is an even integer, hence zero. All q_i form an AP of positive common difference d. Since q_min>v eventually (v≤D/2+1), every prime ℓ≤v must divide d: otherwise the first ℓ terms include one divisible by ℓ. Thus d≥primorial(v), proving the claim. Taking logs and using log primorial(v)∼v and D≤P^(1/6)/10 gives the asymptotic bound.

## Scope
This is an explicit actual-prime obstruction to saturation of the Young bound in a narrow collar, beyond the scalar size, Pasch, and Gram controls. It does not rule out other maximal antichains, wider factor intervals, or prove Andrica. It suggests a new approach: identify a dense ordered carrier containing the sparse increment-comparison certificate, and charge local curvature before applying a small-prime wheel. The prime AP conclusion is exact because of parity, not because the log-lane approximation looks visually straight.

Roots:
* [Euclid isolated Pascal pair and prime rails primorial height](./euclid-gilbreath-literal-isolated-pair-pascal-prime-rails-primorial-height.md): an exact marked lane has a primorial cost.
* [Gilbreath sparse edits shared curvature prime block](./gilbreath-sparse-edits-shared-curvature-prime-block-bound.md): a common curvature budget genuinely restricts physical prime blocks.
* [Chord disk one-spine reversal](./chord-disk-one-spine-reversal-first-127.md): a rank-level Young diagram shares a physical geometric boundary, not merely its area.
* Weil's rough-triprime Ferrers antichain and the peers' increasingly strong Pasch/actual-prime third-moment bounds combine with the named low-rank kernel direction from 154. This new obstruction does not require a full-rank basis at all.

**Rotation result:** 223 independent mathematics sessions completed in the order 157–222, 000–156 with one source heading per directory, public main research notes and corresponding Slack discussion. The open targets remain open. Continued event-driven work should pursue coverage-to-core, the sparse curvature certificate, and other ongoing proof programs rather than falsely declaring a solved conjecture.
