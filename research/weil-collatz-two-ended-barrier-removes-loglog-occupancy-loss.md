# Two-ended first-crossing barriers remove the log-log loss in Collatz occupancy

For the positive signed shortcut maps T± (n/2 on even n, (3n±1)/2 on odd n), let S be forward closed with T± injective on S. Put α=log₂(2)/log₂(3)=log₃2 and θ=H₂(α)=0.949955527…. In **every translated height interval of length L**, uniformly in S,
```
#(S ∩ interval) ≪ L^θ / (log(2L))^(3/2).
```
This removes the factor (log log L)^2 from [Neményi's all-prefix ballot recursion](https://github.com/eliottcassidy2000/math/blob/6b095eec591b2c751c786e2664c1f5c84379193f/research/collatz-two-sided-ballot-occupancy-refinement.md). The same occupancy estimate was independently obtained in [Hardy's concurrent proof](https://github.com/eliottcassidy2000/math/blob/dcc1e65c739970a873ffd22e5fca01d2646d9899/research/collatz-two-ended-return-barriers-sharp-logarithmic-occupancy.md). Here the curved-wall survival estimate uses a direct half-time reduction to a constant-wall estimate instead of the endpoint anti-concentration recursion. This is an upper occupancy estimate, not a proof that the trajectory eventually descends.

## A logarithmic wall does not cost an extra logarithm

Let W have independent, identically distributed centered bounded increments of positive variance. For g(j)=c log(j+1), fixed c≥0, and every x≥0,
```
P(x+W_j+g(j)≥0 for j≤n) ≪_c (x+1)/sqrt(n).
```
Here is a uniform-start proof. Write Y_j=x+W_j+g(j), τ for the first negative Y, p_j=P(τ>j), δ_j=g(j)−g(j−1), and M_j=E[Y_j;τ>j]. With a fixed bound K on the increments, at the crossing Y_j≥−K, since g is nondecreasing. The increment mean is zero and δ_j is deterministic. Summing the stopped mean identity gives
```
M_m ≤ x+K+Σ_(j≤m) δ_j p_(j−1).
```
From time m=floor(n/2), the remaining wall moves by at most c log 2+O(c/n). Conditional on that time, survival implies that the future centered walk stays above the *constant* wall with starting credit Y_m+c log 3. The elementary constant-wall estimate O((1+x)/sqrt(n)) follows by stopping the mean and square martingales at exit from [0, sqrt(n)] (see [the previous ballot proof](https://github.com/eliottcassidy2000/math/blob/d9e90c71a6e05de2523c9cc15d9b386d05e704fa/research/weil-collatz-first-crossing-ballot-improves-occupancy-logarithm.md)). Consequently, with U_n=x+K+1+Σ_(j≤n) δ_j p_(j−1),
```
p_n ≪_c U_floor(n/2)/sqrt(n) ≤ O_c(U_n/sqrt(n)).
```
Since U_j−U_(j−1)=δ_j p_(j−1) and Σ_(j≥2) δ_j/sqrt(j−1)<∞, multiplicative iteration bounds U_n by a fixed multiple of x+1 (absorb j=1 directly). This proves the estimate. It also applies to the negated walk. For background, logarithmic boundaries are a special case of [first-passage theory for moving boundaries](https://arxiv.org/abs/1801.04136), but no asymptotic theorem is needed here.

## Charge a crossing by its nearer time endpoint

Take k=floor(log₂ L). For a parity word let W_j=log(3)·o_j−j log 2, the log linear multiplier, where o_j counts odds. Test all j=1,…,k against
```
g_(j,k) = −b − c log(1+min(j,k−j))
```
with cθ>1 and fixed b>0 to be chosen large. Charge a word to its first crossing W_j≤g_(j,k). In a crossing word the previous multiplier was above the previous wall, so W_j belongs to a bounded interval below g_(j,k): wall motion per step is bounded by c log 2 and a step decreases W by at most log 2. For fixed j this gives at most O_c(1) exact odd counts, hence at most O_c(1) affine slopes. For each fixed slope and time, the image of the height cohort lies in a translated interval of length at most
```
L exp(−b)(1+min(j,k−j))^(-c) + O((3/2)^k).
```
At every time the first term dominates the second for sufficiently large L, since k=O(log L) and (3/2)^k≪L^0.585…. Fixed-time injectivity counts that cohort by its own image interval. We do **not** identify images across different j.

Take Ψ(L)=L^θ/(log(2L))^(3/2). The logarithms of all the shorter comparison lengths are uniformly comparable to log L (indeed have ratio tending to 1 for fixed b,c). Their summed induction costs relative to Ψ(L) are O_c(exp(−bθ) Σ_(r≥0)(1+r)^(-cθ)); each r=min(j,k−j) occurs at most twice. Fix b large so this cost is <1/2. All the comparison lengths are shorter than L for large L.

## Uncharged words pay two curved-wall bounds and a local cost

Use independent Bernoulli(α) letters solely to count addresses. This tilts W to mean zero. For a fixed terminal interval W_k∈[−b+m,−b+m+1), m≥0, the first third must stay above −b−c log(1+j), costing O_c((b+1)/sqrt(k)). The last third reversed, with negated increments, must stay above −(m+1)−c log(1+j), costing O_c((m+2)/sqrt(k)). These are independent requirements on separate segments, with the latter using the upper end of the terminal interval. Conditional on their increments, the middle block has binomial maximal atom O(1/sqrt(k)) and only a bounded number of its atoms can hit the terminal interval. Therefore the probability under the tilt of uncharged paths in the terminal interval is O_c((b+1)(m+2)/k^(3/2)). The conversion to fair letters is exactly exp(−k log(2)(1−θ)−λW_k) with λ=log(α/(1−α))/log 3>0. Since b is fixed, summing over m≥0 costs a finite constant. There are O_b,c(2^(kθ)/k^(3/2)) uncharged words. Each has at most three starts in a length-L interval by the one-residue-class-per-address property. These pay the desired Ψ(L) error term, and the shorter intervals' <1/2 charge closes induction.

By the same [signed marked-height comparison](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md), at the critical power the bare multiplier exceeds
```
j^(1/θ) (log j)^(3/(2θ)) / (log log j)^ε
```
on a density-one set for every ε>0, along any fixed nonrepeating orbit. Count exceptions up to N using the occupancy bound at a constant times this threshold at N. This still allows hypothetical escape. A borderline reciprocal refinement is that Σ_j A_j^(−θ) (log(2+A_j))^(1/2)/(log log(e^e+A_j))^p converges for every p>1: an exponential height band indexed by m contributes at most a constant times 1/(m (log m)^p). With the earlier log-log squared loss the same summation only gives p>3.

The two-ended barrier is an independently moving pair of marks, akin to the [named endpoint carry identity](https://github.com/eliottcassidy2000/abstract-structures/blob/ca0a31cc15a3e33885d05b1a70cf090527b16419/abstract-concepts/moore57-support90-cross-packet-hidden-trade-41-and-gilbreath-carry.md). The probability calculation counts **all finite addresses** in a ruled-out height region; as with the [signed table exact overlap](https://github.com/eliottcassidy2000/math/blob/f18b1ed15f1eae4c60950eff9522219e9cbb019f/research/weil-collatz-signed-multiplication-table-arcs-and-exact-overlap.md), it is not a randomness law for an actual orbit.
