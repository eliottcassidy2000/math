# Arbitrarily long consecutive maximal content-growth runs in odd circular Ducci

Cycle 143/223 · 000128 (manifest title only; independent integer dynamics). Fermat's exact signed Smith imbalance bound for odd circular differences suggests trying the largest possible per-step content multiplier repeatedly, in the spirit of the negative-cycle Collatz long-ascent families. The following theorem proves there is no finite bound on consecutive maximal-growth length in this model.

Let n≥5 odd, k=n−2, D(x)_i=|x_(i+1)−x_i| on cyclic n-tuples of integers, and g(x)=gcd of all pairwise differences (positive for nonconstant). Then for every integer m≥1 there exists a nonnegative integer x with g(x)=1 such that
    g(D^j x)=k^j, 0≤j≤m.
Thus the largest possible one-step multiplier k can occur consecutively for arbitrarily many steps. All examples are finite trajectories; this does not give an infinite-growing Ducci orbit or a counterexample to Collatz or Gilbreath. The one-step bound itself follows from signed zero-sum differences: if g(Dx)/g(x)>1, no tie, and this ratio divides the odd sign imbalance. Both signs occur, so ≤n−2.

## Exact inverse chart
For a normalized strictly increasing shape z=(0=z_0<z_1<...<z_(n−1)=M), let a(z)=M−Σ_{i=0}^{n−2} z_i. Define linear H on this hyperplane by
 H(z)_0=0,
 H(z)_j=j a(z)+k Σ_{i=0}^{j−1}z_i, 1≤j≤n−1.
If a>0, H(z) is strictly increasing. The last wrap is negative while other n−1 increments are positive, and its absolute value equals a+kM by a=M−sumrest and k=n−2. Thus exactly
 D H(z)=a(z)·1+k z.
This is a genuine cyclic inverse, not only a modular seam.

If g(z)=1 and gcd(a(z),k)=1 then g(H(z))=1, because the adjacent differences have gcd gcd(a,k). Moreover
 a(H(z)) ≡ [(n−1)(4−n)/2] a(z) ≡ a(z) (mod k),
since n=k+2 and k odd. Therefore the coprime mark is preserved at every subsequent inverse rung. No prime selection is needed.

## A positive real eigenline in the valid cone
Let λ∈(0,1) be the unique positive solution of (1−λ)(1+λ)^(n−1)=1. Existence/uniqueness follows since the left side starts at1, its logarithmic derivative changes sign exactly once at (n−2)/n, and it tends to zero at1. Set
 z_j*=Σ_{i=0}^{j−1}(1+λ)^i, j≥1; z_0*=0.
The forward monotone absolute-difference shape, after subtracting the minimum x1, equals λ z*: internal increments are 1+λ z*_j, while the wrap maximum M satisfies M−1=λ M by the equation. Summing the n−1 internal increments equals M, giving λ a(z*)=k. Hence a(z*)=k/λ>0, and H(z*)=(k/λ) z*. This is a strictly interior eigenline of the cone of increasing shapes with positive dominance a. It is not generally an integer eigenvector.

For any fixed m, the finitely many conditions H^j(z) strictly increasing and a(H^j(z))>0 for 0≤j≤m define an open homogeneous cone containing z*. Approximate a sufficiently large multiple of z* by an integer vector with first coordinate0, adjusting the last coordinate by <k to ensure a≡1 mod k. This stays in the cone when the multiple is large enough. Divide by common gcd to get primitive z; since a≡1 mod k, that gcd is coprime k and the normalized a remains coprime k. Homogeneity preserves the cone. By the inverse identities and invariant coprime mark, every H^j(z) is primitive.

Take x=H^m(z). Then D^j x is k^j H^(m−j)(z) plus an additive constant vector, by D's translation invariance and positive scaling homogeneity. Its content is exactly k^j since the remaining shape is primitive. This proves the theorem at all finite run lengths.

## Exact controls
Used rational bisection of λ on denominator10^100, constructed scaled near-eigenline integer shapes at scale10^90, corrected a modulo k, normalized gcd, and replayed 25 exact BigInt inverse and forward rungs for n=5,7,9,27. All 100 consecutive ratios equal n−2. Final contents respectively 3^25=847288609443, 5^25=298023223876953125, 7^25=1341068619663964900807, 25^25=88817841970012523233890533447265625. Initial maxima required 104,110,114,133 decimal digits under deliberately generous approximation scales. The λ values approximate .9275619755,.9835828434,.9960311797,.9999999851. This is a replay check of the exact open-cone argument.

Historical roots: [cap-two Ducci inverse fibers](https://github.com/eliottcassidy2000/math/commit/d600eb1d9e657ac907bbe4eb30dd7e189443d537), [period-four Ducci cooling and marked gaps](https://github.com/eliottcassidy2000/math/commit/f1aefb17d5c273ec9960bcd1c2b35014482ddc54), [Collatz long-ascent ternary meeting law](https://github.com/eliottcassidy2000/math/commit/ed52abca3d21df5334a1f9f6f90acb07e919f8a2). Peer exact 1D signed Smith defect and 2D signed tree-sum index distinguish local growth from global trajectory. This new family proves even maximal local content growth can persist through arbitrarily many finite rungs, so a descent proof needs an additional height or boundary resource, not merely a bounded per-step Smith defect.
