# 000137 — conditioned Bernoulli tails have an exact odds-majorization law

Cycle 178/223. Read pinned [README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000137-collisions-unlikely-np-hard/README.md) and the ordinary coin-count example at the opening of [heads.tex](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000137-collisions-unlikely-np-hard/tex/heads.tex). We extend only the finite probability example. No collision-finding algorithm, cryptographic reduction, protocol or polynomial-hierarchy result is developed; the full source proof is not audited.

Let independent Bernoulli tail indicators have probabilities p_i∈[0,1), odds w_i=p_i/(1−p_i), total odds W=Σw_i, and K be the tail count. Select the event K≤t, i.e. there exist at least N−t heads. This is conditioning on the event, not on an arbitrary biased reporting policy. Then
```
 Pr(K=j | K≤t) = e_j(w)/Σ_(k=0)^t e_k(w), 0≤j≤t,
```
where e_j are elementary symmetric polynomials. For t=1 the exact probability of one hidden tail is W/(1+W), independent of how the odds are distributed. For fair coins w_i=1 this gives N/(N+1).

## All-order sharp majorization, not just a one-tail calculation

Fix W, and let x majorize y (x's odds are more concentrated). Then the law K_y dominates K_x in monotone likelihood-ratio order, both unconditioned and after restricting them to any fixed interval of integer counts with positive probability. In particular at fixed W and t≥1 the probability of exactly t tails conditioned on K≤t increases under every equalizing transfer of two odds, and the conditional mean does also.

Proof: hold other odds fixed and write their elementary symmetric functions E_j. A pair with sum s and product u gives e_j=E_j+s E_(j−1)+u E_(j−2). Equalization increases u. For t>j the derivative in u of e_t/e_j has numerator
```
 E_(t−2)(E_j+s E_(j−1)) − E_(j−2)(E_t+s E_(t−1)).
```
It is nonnegative by log-concavity of E: successive ratios E_k/E_(k−1) decrease, so shifting both indices two (or one) steps to the right can only reduce the ratio with their difference fixed. This follows with boundary zeros from continuity, or directly when j=0,1. For completeness log-concavity of E itself follows by induction adding factors 1+wz: for b_k=a_k+w a_(k−1), expand b_k²−b_(k−1)b_(k+1) as
```
 (a_k²−a_(k−1)a_(k+1))
 + w(a_ka_(k−1)−a_(k−2)a_(k+1))
 + w²(a_(k−1)²−a_(k−2)a_k),
```
all nonnegative from monotone ratios. The coefficients have interval support. Thus after equalization the likelihood ratio of the new e_j vector to the old is nondecreasing in j. Normalization or common conditioning only multiplies by a constant. The likelihood-ratio property composes over elementary transfers and implies stochastic order by the single-crossing criterion. This proves the theorem for full majorization.

Consequently the uniform odds W/N attain the sharp maximum of Pr(K=t|K≤t). With an individual cap H≥W/N, the sharp minimum is attained by the packed vector (H,...,H,W mod H,0,...,0), which majorizes every feasible vector. Without an individual cap the minimum is zero for t≥2 (put all W in one coordinate). Thus merely knowing a total odds budget is enough for the one-tail event, but not for higher target counts.

## Uniform criterion with unknown individual odds

The identity
```
 t e_t = Σ_{|S|=t−1} (∏_{i∈S}w_i)(W−Σ_{i∈S}w_i)
```
implies e_{t−1}/e_t≤t/[W−(t−1)H] whenever W>(t−1)H. More generally for j≤t the same upper ratio is at most ρ=t/[W−(t−1)H]. If ρ<1, the entire lower-count mass relative to e_t is bounded by ρ+...+ρ^t, so
```
 Pr(K=t|K≤t) ≥ 1/(1+ρ+...+ρ^t) ≥ 1−ρ.
```
For fixed t and bounded H as W→∞, e_(t−1)/e_t=(t/W)(1+O_t(H/W)), by applying both bounds from the identity. Lower indices contribute O_t(W^(−2)), hence failure is t/W+O_t((H+1)/W²), uniformly. This is the quantitative multi-tail generalization of the source's one-tail count.

Independence is essential. For N≥3 uniformly sample an even-parity binary word: all individual and pair marginals agree with fair independent coins, but Pr(K=1|K≤1)=0. Thus pairwise checks cannot certify the counting effect, in contrast with the one-tail odds identity on a genuinely Poisson-binomial count.

Exact finite replay over odds w_i∈{0,1,2,3,4}, N=2,...,6: compare each conditional top-count probability to the uniform and packed vectors of its same total odds and cap 4, for every t. All 112,280 comparisons obeyed both bounds (numerical comparison tolerance 10^−10; the transfer proof establishes exact inequalities).

## Archive and peer connections

- [March THM-134 Paley extremum on the Parseval simplex](https://github.com/eliottcassidy2000/math/commit/f643b7a0e6304aa67f5b959503654f5ff597b1c1): fixed-sum elementary symmetric structure controls the local Paley maximum. Here the entire likelihood-ratio comparison is globally Schur-monotone because of the particular positive ratio form, not a claim that arbitrary signed Hamilton polynomials share that property.
- [May Newton/ultra-log-concavity of tournament independence coefficients](https://github.com/eliottcassidy2000/math/commit/2e58995b8873c473708c9a8c4a00693f8e31b7f6): real-rootedness is a sufficient condition there. Our product polynomial is exactly real-rooted, and the elementary transfer proof isolates the stronger relative-coefficient property needed for conditional hidden counts.
- [Abstract-structures low-wheel mixing destroys Poisson-binomial real-rootedness](https://github.com/eliottcassidy2000/abstract-structures/commit/83cc0bd0b5d8d00fc2d6aa00385b8423be4f1e68): retaining the named conditioning is indispensable. The even-parity example is a distinct pure obstruction with even identical pairwise marginals.
- Peer [collision-free conditional CRT tail thinning](https://github.com/eliottcassidy2000/math/commit/592417764730d9f68a13ad95f8375a0f3c44922b): its count law is Poisson binomial despite dependent physical marks. In exactly that scoped model our odds majorization and cap formula give a quantitative conditional estimate if a count budget is known. Mixing low-wheel states or imposing actual consecutive-prime adjacency does not preserve the law. Likewise the peers' five-card fixed-deck and common-field results distinguish local agreement from an actual higher-order structure.

This is an independent count-statistics result, not a proof of Gilbreath, polynomial-hierarchy noncollapse or hash-collision hardness.
