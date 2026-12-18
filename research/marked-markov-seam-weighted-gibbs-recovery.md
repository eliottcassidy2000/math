# A weighted marked seam has three different recovery prices

The [exact marked lattice seam](https://github.com/eliottcassidy2000/math/blob/6ce6f673ced5304e4689f481c4368591c0f6a46d/research/absolute-shtuka-markov-seam-persistent-and-truncation-defects.md) uses a flat law on a finite subgroup or coset, where forgetting the shared label costs log |Q| in conditional mutual information. The [binary dual test and soft syndrome model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4c08a363a4092fbb2f6d02b124fe2d6b52bb8746/sources/tournament-markov-seam-dual-check-quotient.md) allow noisy syndromes on the whole glued support. Here keep the joint support **hard** but weight the allowed assignments by local energies. This is a distinct finite analogue of [Kim's Gibbs free-energy comparison](https://hexagonmath.org/pdf/2612.03328v1) and [reference-preserving patch recovery](https://arxiv.org/html/2611.39255v1#S8).

For each allowed overlap b, let U and V be the left and right fibers; the actual support is the union over matched quotient labels d of U_d×V_d. Assign a Gibbs weight proportional to exp(−E_L(a,b)−E_R(b,c)) on that support, with finite real energies. Put
```
L_d(b)=Σ_{a∈U_d} exp(−E_L(a,b)),
R_d(b)=Σ_{c∈V_d} exp(−E_R(b,c)),
π_d(b)=L_d(b) R_d(b)/Σ_e L_e(b)R_e(b).
```
The normalized left and right laws on each matched block are denoted μ_d and ν_d. At b the actual law is the disjoint mixture Σ_d π_d μ_d⊗ν_d. The energies are finite, so every nonempty label remains possible. Then the three costs are exactly:
```
relative entropy from the same-marginal Markov glue: E_b H(π(b));
total variation from the same-marginal Markov glue:   E_b [1−Σ_d π_d(b)^2];
least total variation over all B-only right repairs: E_b [1−max_d π_d(b)].
```
The first is the actual conditional mutual information and also the dimensionless free-energy decrease on passing to the same-marginal Markov glue. The second preserves both marginals. The third can be smaller, but generally changes the BC marginal. None is automatically a substitute for the others.

For the proof, condition on b. Given the label, the two sides are independent, and both sides report the same label, so the conditional information is exactly its entropy. Taking the independent product of the left and right marginals assigns mass π_d² to the matched block d and samples the same within-block law there. Since π_d²≤π_d, total overlap with the target is Σπ_d². Any right repair based only on b assigns some masses q_d to the right labels. Its mass on the target support is Σπ_d q_d≤max π_d; choosing the most probable label and sampling ν_d realizes that overlap. Finally the KL-minimizing B-only channel is the actual C|B marginal, by decomposing the KL into conditional mutual information plus the usual conditional marginal divergence. This proves the difference between KL-optimal and TV-optimal repair without a generic continuity bound.

**Tournament example.** Put a,b,c on three named chords with the parity constraint a+b+c=0. Keep b=0 marked, weight a=c=1 by exp(−β), and leave a=c=0 at weight one. The same-bit probability of the rare label is ε=(1+exp β)^(-1). The costs in the order above are h(ε), 2ε(1−ε), and ε when β≥0. An exact repair always needs a binary marked register at finite β, even as the three approximate costs tend to zero. Thus small Gibbs correlation is consistent with a nontrivial exact register. This is a finite marked arithmetic/tournament model, not a demonstration of shared-prime locality or a construction of an absolute shtuka.

The same distinction is visible in the [fixed-frame integral lift/height test](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/same_frame_integral_lift_height_dichotomy_20261209.md): using one common mark is a separate requirement from minimizing a collection of local costs. Here weights on a finite seam vary the cost without altering the exact support or the persistent/truncation separation at the level of the underlying marked module.
