# Exact Hausdorff dimensions of two raw-mass fibers of spaced prime reads

The two-choice fixed-mass Cantor constructions for the [fourth read](https://github.com/eliottcassidy2000/math/blob/aeff534a1daaa085f2da1f4ceeeddf50ed522fb5/research/euler-gilbreath-crt-fixed-mass-cantor-fourth-read.md) and [raw scores](https://github.com/eliottcassidy2000/abstract-structures/blob/8abc040a7974d84f516e7bde3567031a6d99af72/abstract-concepts/gilbreath-crt-fixed-mass-score-cantor-set.md) have dimension zero. The full fiber behaves differently. Fix any sufficiently small mass m>0 and allow all finite or infinite distinct shifted-prime tails of that mass satisfying x_next ≤ 8192 x^(4/3). The **Hausdorff dimension of the image is 6/7 for −log R and 6/13 for the derived fourth read**. The same 6/7 holds for R, since exponentiation is bi-Lipschitz on the bounded read interval. The fourth read denotes the additive analytic function whose one-slot term is 24x^4+O(x^5).

## Available marks and upper bounds

At a node with remaining mass t and largest slot a, the next remainder s=t−a is O(t^(4/3)): successive slots beyond a sum to at most twice the following slot for all sufficiently small t. Thus the first shifted prime coordinate P=1/a lies in [X,X+O(X^(2/3))], X=1/t, so there are O(t^(-2/3)) possible marks. For the ratio read subtract the fixed linear term from its one-slot ψ, −log[(1−2x)/(1−x)]; then ψ′(x)=O(x) for the centered function. For the fourth read the one-slot derivative is O(x³). In either case let k=2 or 4 be the first nonzero degree after removing the linear term. The read of any remaining tail differs from its one-slot value at t by O(t^(k−1)s+s^k), so each cylinder of remaining mass t has diameter O(t^γ), γ=k+1/3.

For d>2/γ, the children’s total d-cost, using those diameter bounds, is at most a constant times
```
t^(-2/3) (t^(4/3))^(γd) = t^(γd) · t^(γd/3−2/3).
```
The last power gives a uniform contraction below a sufficiently small cutoff. Iterating produces covers of vanishing d-cost. If a prefix terminates at exact equality it contributes just a point; finite banks form a countable set. This extends [Gauss’s analogous upper-bound argument for the raw score](https://github.com/eliottcassidy2000/math/blob/e27ae7cd2c2f26286381e37b95d500c5975c8612/research/gauss-gilbreath-crt-mass-fiber-score-dimension.md) to both reads.

## A many-choice prime tree and lower bounds

At each node allow **all** primes with shifted coordinate in [X+X^(2/3), X+2X^(2/3)]. Each leaves s between (1/2)t^(4/3) and 2t^(4/3) for small t; all continuations obey the stated 8192 spacing bound. There are at least a constant times X^(2/3)/log X choices uniformly for large X. To verify this input, pack disjoint forward intervals of length y^0.525 into the band and use the quantitative lower bound on page 562 of [Baker–Harman–Pintz](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31), not merely their assertion of at least one prime. Hence for every β<2/3 all sufficiently deep nodes have at least t^(−β) children.

Children of the same node have readout distance at least c t^b, where b=3 for the centered ratio read and b=5 for the fourth read. For the ratio, compare two candidate slots a>a′ by ψ(a)+ψ(t−a) versus ψ(a′)+ψ(t−a′). On that interval the derivative is ≥ct because ψ″(0)=3 and both choices are t−O(t^(4/3)). Distinct even denominators give a−a′≥c′t². The replacement error of each smaller tail by one slot is O(s^(7/3)) by the cylinder bound just proved, hence O(t^(28/9))=o(t³). For the fourth read, its derivative at a or a′ is ≥c t³, so the first-slot gap is ≥c′t⁵ directly. The rest contributes only O(s⁴)=O(t^(16/3))=o(t⁵). Thus gaps persist across the complete child sets, not just representative points.

Give each node’s children equal conditional mass; write μ for its pushforward to the read line. For a cylinder with remaining mass t at depth n, its μ-mass is at most C_η t^(3β−η) for any η>0. Indeed the logs L_j=log(1/t_j) along a branch satisfy L_(j+1)=(4/3)L_j+O(1) uniformly. Consequently Σ_(j<n)L_j=3L_n+O(n+L_0), with L_n growing geometrically, while the negative log of the conditional mass sum is at least βΣ L_j up to a fixed finite initial correction.

Take an interval of length ε. If it never intersects more than one child along the tree, its measure is zero. Otherwise use the first node whose two or more children it meets. By gap separation ε≥c t^b and it meets at most O(ε/t^b) children there. Thus
```
μ(interval) ≤ C t^(3β−η) min(1, C' ε / t^(b−β)).
```
For any d<1 with d(b−β)<3β−η, the elementary inequality min(1,u)≤u^d bounds this by O(ε^d) uniformly. The mass distribution principle, then β→2/3 and η→0, gives dimension ≥2/(b−2/3). This is exactly 6/7 and 6/13 respectively, matching the covers since b−2/3=γ in both cases.

## The general analytic hierarchy

The same argument gives equality in [Riemann's moment cover](https://github.com/eliottcassidy2000/abstract-structures/blob/c707b90e409754601888a53b260e153e5de63174/abstract-concepts/gilbreath-crt-full-mass-fiber-moment-dimension.md) for every additive analytic read with first nonzero centered term c_k x^k, k≥2 and c_k≠0. Reverse the sign of the read if c_k<0. The collapsed comparison has derivative φ′(a)−φ′(t−a) ≥ c t^(k−1), hence gap ≥ c′ t^(k+1) using distinct denominators. The complete tail error is O(t^((4/3)(k+1/3))) by the same cylinder estimate. Its exponent is strictly above k+1 for every k≥2. Apply the many-child estimate with b=k+1 and the cover with γ=k+1/3 to obtain the exact dimension **6/(3k+1)**. In particular the cubic read has dimension 3/5.

## Raw scores over a fixed background

The same lower argument also matches Gauss's **6/7 upper dimension for raw scores** whenever the fixed background and fixed tail mass lie in the eligible crossover box. Use the quantitative separation in [Euclid's no-reversal proof](https://github.com/eliottcassidy2000/abstract-structures/blob/9b25c90328b35e6790141ee8c937073f28d83eaa/abstract-concepts/gilbreath-crt-spaced-trades-cannot-reverse.md): the quadratic term contributes at least a constant times x³ after division by the shared first product, and the error is of higher order. The first product is uniformly bounded below, even as the common prefix grows, because the whole mass is bounded and every slot is at most 1/64. Thus every sibling score gap is ≥c t³ uniformly. The same branching measure yields the lower dimension 6/7. Euler's [zero critical-dimensional measure](https://github.com/eliottcassidy2000/math/blob/28980607fe60c769f6b2d2329deb7d76a6ae44be/research/euler-gilbreath-crt-critical-hausdorff-gauge.md) is compatible with this exact dimension.

## Sharp log-square gauge transition away from the boundary constant

Write α=4/3, A=1/(2 log α), d=6/(3k+1) for an order-k read, and let
```
g_c(ε) = ε^d exp(c (log log(1/ε))²).
```
The full fiber has zero g_c measure for c<A and infinite g_c measure for c>A; the endpoint c=A is not decided here. The same transition holds for the eligible raw score with d=6/7.

For the lower half of this assertion (infinite measure), keep the full quantitative branching bound N(t)≥c_0 t^(−2/3)/L, where L=log(1/t). Along any branch, L_(j+1)=α L_j+O(1). Thus Σ_(j<n)L_j=3L_n+O(n+L_0), and log L_j=j log α+O(1) uniformly for fixed sufficiently small root mass. Taking logs of the product of the child probabilities gives at a node of residual t
```
μ(node) ≤ C t² exp(A(log L)²+O(log L)).
```
Indeed the log cost from the prime-count denominator is Σ_(j<n)log L_j=(log α)n²/2+O(n). At the first split met by an interval of size ε, use c_1 t^b≤ε and at most O(ε/t^b) children, giving the extra multiplier min(1,C ε L/t^γ), where γ=b−2/3. If ε≤t^γ, use min(1,u)≤u^d, cancel t², and note that log log(1/ε)=log L+O(1). The extra L^d only changes the O(log L) term. If ε≥t^γ, use monotonicity of g_c at small scales and compare to g_c(t^γ) directly. In both cases μ(interval)/g_c(ε) tends uniformly to zero for c>A: intervals sufficiently small can meet a first split only below any specified finite tree depth. This proves infinite measure by applying the mass bound to arbitrary fine covers.

For zero measure, the [Brun–Titchmarsh upper gauge argument of Euler](https://github.com/eliottcassidy2000/math/blob/28980607fe60c769f6b2d2329deb7d76a6ae44be/research/euler-gilbreath-crt-critical-hausdorff-gauge.md) uses N(t)≤C t^(−2/3)/L, cylinder diameters O(t^γ), and L_next≥αL−O(1); its computation is identical at d=2/γ for any of these reads. Specifically the ratio of the g_c bound at a child to that of its parent is maximized, up to a fixed multiplicative constant, by the largest allowed residual O(t^α), since g_c is increasing at these scales. The log-square factor contributes L^(2c log α) up to a fixed factor, and the power factor cancels t^(−2/3). Summing over the children therefore leaves at most C L^(2c log α−1) times the parent gauge. For c<A this uniformly contracts deep enough to give zero measure.

At the endpoint coefficient A, the same proof confines the missing correction to a **power of log(1/ε)**. There is a finite M>0 (not optimized here) so that the measure is zero for g_A(ε)(log(1/ε))^(−M) and infinite for g_A(ε)(log(1/ε))^M. The lower proof already loses only exp(O(log L))=L^O(1), so any strictly larger positive power absorbs it uniformly. In the upper proof at c=A the one-level sum factor is bounded by a constant C rather than a decaying power; multiplying the gauge by (log(1/ε))^(−M) introduces the level factor α^(−M)+o(1) at the largest admissible residual. Monotonicity of the modified gauge means smaller residuals cannot make the factor worse. Choosing M large makes this a strict contraction. This does not fix the sign of the endpoint correction at M=0.

All dimensions concern images of selected reciprocal-prime banks at fixed mass. No claim is made that such banks optimize the CRT score or represent consecutive-prime configurations.
