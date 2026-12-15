# The next omission band: antiGriesmer budget plus a whole-label bonus

[Cauchy's near-maximum theorem](https://github.com/eliottcassidy2000/math/blob/2aa63f81ef64ec04f2bb917832dd0de089a63a12/research/project11-hidden-polynomial-fixed-near-max-distance.md) prices loss δ<q in the full projective covector bank with h phases, nuisance degree below r≥1, and H=h−r useful phases per label. Here is the exact next band **q≤δ≤2q−1**, for d≥2 and positive target distance. Omitting effective units a_ℓ∈{0,…,H} is permitted iff every departure activates at most δ of them. Write E=sum a_ℓ and F for the number of fully exhausted labels (a_ℓ=H). Omitting this way saves **E+rF** actual reads.

For H=1 the exact savings are **(r+1)(δ+1)**. For H≥2 they are exactly
```
max{ δ + r floor(δ/H) ,  δ+1 + r floor((δ−q)/(H−1)) }.
```
In the physical range h≤q this has a useful simplification: **H=2 improves the old global-deficit formula only at δ=2q−1, and by one read; H≥3 never improves it anywhere in this entire band.** So the extra effective omission is already geometrically possible at q, but may be dominated by the calibration reads saved when exhausting complete labels.

## The omitted units form a linear anticode

Repeat covector ℓ as a column a_ℓ times. Then the maximum Hamming weight of any encoded departure is at most δ. The relevant bound is the [antiGriesmer bound](https://www.sciencedirect.com/science/article/pii/S0021869325001103):
```
E ≤ A_d(δ) = sum_{j=0}^{d−1} floor(δ/q^j).
```
A short proof works directly for these repeated columns. Take a word of maximum weight b≤δ. Restrict to its zero positions. For any other word v, average the weight of v+t u across the field on the support of that maximum word u; the average contribution is (q−1)b/q. Hence every residual word has weight at most floor(b/q). Its columns lie in one hyperplane, so induction on the ambient dimension gives the bound. In particular no pattern omits more than δ+1 effective units in the band of interest.

There are useful additional bounds for arbitrary δ. The set of fully exhausted labels separately has maximum encoded weight floor(δ/H), so F≤A_d(floor(δ/H)), as well as F≤floor(E/H). If the multiplicity cap is ignored, A_d(δ) is always attainable: write δ in base q through place d−1 (allow the top digit to be any nonnegative integer), and for each digit take that many copies of the projective simplex in dimension j+1. Each copy contributes P_(j+1) columns and has maximum weight q^j. The sum has the desired capacity. This realizes the effective omission bound whenever that digit stack respects H, but does not by itself optimize the separate bonus rF.

## Sharpness in the first band beyond q

For E≤δ, at most floor(δ/H) labels can be exhausted. Attain both limits by packing complete labels first and placing one remainder.

For E=δ+1, the support of the omitted units meets every hyperplane. Any set of at most q covectors admits a departure simultaneously active on all of them, by the union-of-kernels count. So the support has at least q+1 labels. A projective line attains this support minimum. If H≥2, each exhausted label consumes H−1 extra units beyond one per support label, so
```
F ≤ floor((E−q−1)/(H−1)) = floor((δ−q)/(H−1)).
```
Put one unit on each point of a line, then exhaust as many line labels as that formula allows, putting the residual units on one more line label. The line keeps at least one omission in every hyperplane, so the outside deficit is at most E−1=δ. If H=1, every omitted unit exhausts a label: take the line and enough additional distinct points to reach δ+1. The positive target assumption ensures enough points, including in rank two.

For the simplification set k=δ−q. If H=2, floor((q+k)/2)≥k, with equality only at k=q−1. If 3≤H≤q−1, put t=floor(k/(H−1)); then t≤q−H, since (q−H+1)(H−1)>q−1. So q+k≥q+t(H−1)≥H(t+1), and floor(δ/H)≥t+1. As r≥1, losing one full-label bonus outweighs (or ties) the extra one effective unit. This proves the stated phase transition without assuming the observed guard or Witt chart ever supplies a particular q.

Archives: [overlapping noisy-sketch punctures](https://github.com/eliottcassidy2000/math/commit/01e552a8f6ecefe1aecc4013b1c7b0b87c1b4c93) distinguish projection from deleting the whole register; [mixed depth block ranks](https://github.com/eliottcassidy2000/math/commit/88bf9cc9de6400a4ef86a4b2a0355b34cdf238b3) keep track of reuse without pooling phase labels; [relative-difference-set support defects](https://github.com/eliottcassidy2000/math/commit/4fa5fe8f58b626949c820cacd6d45bef828a084e) are another place where support arrangement changes what a remainder can hide. Here the elementary support witness is a projective line, not a source identification.

## An exact higher range when H=1: disjoint simplex blocks

For H=1 all omitted units exhaust their labels, so the only issue is attaining the effective anticode bound with **distinct** projective points. Put K=floor(d/2). For every 0≤δ<q^K, the exact number of omitted queries is
```
h A_d(δ).
``
Inside a 2K-dimensional dual subspace identify the coordinates with F_(q^K)^2. Its q^K+1 one-dimensional extension-field subspaces are pairwise disjoint off zero, and each is K-dimensional over F_q. Expand δ=Σ_{i=0}^{K−1} a_i q^i in base q. Allocate one separate spread block to each of the Σ a_i simplex copies; there are enough, since K(q−1)≤q^K−1. In its allocated block choose any subspace of dimension i+1. The simplex of all its projective points contributes P_(i+1) distinct labels and at most q^i active labels on any departure. Different copies have disjoint projective supports. Thus their union has the exact antiGriesmer size A_d(δ), while its maximum directional weight is at most δ. Also, the single-digit loss δ=q^j always attains h A_d(δ), for 0≤j<d and positive target distance, using a single j+1 dimensional subspace (even when j+1>K). This last construction needs no spread. These are distinct-label results, not repetitions of a cheaper direction.
