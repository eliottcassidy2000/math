# Moving-chart compactness for projective determinant energy

[The primitive half-disk construction](./absolute-shtuka-projective-primitive-disk-second-order-upper.md) gives the second coefficient log(π/6)−1. That coefficient is optimal among **all** sequences of N distinct primitive integral projective directions admitting representatives of norm at most C√N for one fixed C (possibly after an N-dependent integral unimodular change of basis). In the scaled coordinates, any limiting measure that attains equality is the full primitive density on a centered half-ellipse of area ζ(2). The ellipse may be cut along any line through its center to choose one sign.

More generally, any N-frame with maximum pair determinant O(N) can be placed in a bounded real chart. In that chart, the same lower bound holds whenever the number of available lattice rows tends to infinity. The genuinely thin exceptions are frames that can be put, by an integral basis change, on a bounded number of parallel lattice rows. The criterion is proved below; it does not settle the unrestricted product M_N.

## Density cap and the equality ledger

The circle inequality and fixed-shape application were independently obtained in [the radial-shape note](./absolute-shtuka-projective-radial-shape-log-energy-gap.md). The moving-chart transfer below treats arbitrary subsets rather than just samples from one fixed shape.

Choose the upper-half-plane representatives and scale by √N. Every subsequential weak limit μ has mass one and a planar density ρ bounded by c=1/ζ(2): count primitive lattice points in each fixed scaled box via Möbius inversion, as in the half-disk note, then approximate open sets by boxes. The line used to choose signs has zero limit mass. The quantity (2/N²)log(product)−log N tends along that subsequence to E log|det(X,Y)| for independent X,Y∼μ. Indeed, the half-disk strip estimate with radius C√N bounds the normalized number of distinct pairs with |det(X_i,X_j)|≤δ by O_C(δ+N^(−1/2)). The smallest nonzero scaled determinant is 1/N. Integrating gives a uniformly vanishing tail after truncation; the diagonal of the truncated kernel contributes O(L/N) at truncation level L. The normalization loses only (log N)/N.

Let dm=dθ/π on the projective angle circle 0≤θ<π, and let f(θ)=π∫ρ(r,θ)r dr be the angular density, so ∫f dm=1. For any fixed f, the radial term is smallest by filling each ray with density c inward from radius R(θ), where R²=2f/(πc). This follows by subtracting the two radial densities, multiplying by log r−log R, and using the sign on either side of R. Equality forces this filling except on a measure-zero set. The identity ∫_0^R r log r dr=(R²/2)(log R−1/2) gives
```
2 E log|X| ≥ log(2/(πc))−1 + ∫f log f dm.
```
On doubling angles to the ordinary circle, set f̂_k=∫f exp(−2ikθ) dm. The logarithmic sine Fourier series gives
```
E log|sin(θ−φ)| = −log 2 − Σ_(k≥1)|f̂_k|²/k.
```
For the bounded f here the formula follows by L² Fourier approximation (the kernel's logarithmic singularity is in L²). Thus the full excess over log(π/6)−1 is precisely the nonnegative radial filling cost plus the circular entropy deficit
```
∫ f log f dm − Σ_(k≥1)|f̂_k|²/k.
```

## Why the entropy beats the angular concentration

Here is a coefficient proof of the needed circle inequality (the logarithmic HLS / Onofri duality). Use the ordinary circle variable z=exp(2iθ). For a power series A(z)=Σ a_k z^k, write exp(A)=Σ b_n z^n. Cauchy–Schwarz in the sum over partitions n=Σ k m_k yields
```
|b_n|² ≤ Σ_(Σ k m_k=n) ∏_k (k|a_k|²)^(m_k)/m_k!.
```
The other Cauchy–Schwarz factor is one: its generating series is exp(Σ z^k/k)=1/(1−z). Summing and using Parseval gives log ∫ exp(2 Re A) dm ≤ Σ k|a_k|². Take a_k=f̂_k/k (absolutely summable by Cauchy–Schwarz and f∈L²). The entropy variational inequality then gives ∫f log f ≥ Σ|f̂_k|²/k. For the classical setting see [Carlen–Loss, competing symmetries](https://gdz.sub.uni-goettingen.de/download/pdf/PPN359089402_0002/PPN359089402_0002.pdf#page=98).

In equality, the partition Cauchy–Schwarz relations comparing n copies of part 1 to one part n force n a_n=a_1^n (if a_1=0 they force every a_n=0). Since f∈L², |a_1|<1. Conversely the normalized boundary density exp(2 Re A) is then the Poisson kernel (1−|a_1|²)/|1−a_1 exp(2iθ)|², and attains equality. Its reciprocal is a positive constant plus a second angular harmonic. Consequently 1/R² is a positive quadratic form on the unit direction circle, exactly the radial equation of a centered ellipse. This also explains why elliptic stretches of the disk cannot improve its constant: fixed determinant-one real linear stretches preserve the pair kernel and area. Conversely every fixed centered half-ellipse of area ζ(2) is realized in the limit by taking primitive points in a growing copy, trimming o(N) points as in the half-disk note.

The [chorded Young/Gauss wedge](./fermat-chorded-young-staircase-gauss-hamilton-decoder-and-circular-collatz-wedge.md) uses radial sections for lattice counts. Here the same section-by-section reordering lets one pay for a change of angular density exactly in entropy, while the determinant remembers the sine of the angle between sections. The unresolved escape case is arithmetic: the density cap and the logarithmic-tail transfer do not by themselves apply when no bounded integral chart exists.

## Moving charts and the finite-row alternative

Let D be the largest unscaled pair determinant and assume D≤CN. Take an attaining pair u,v. Use its real basis, changing coordinates so that u and v become the coordinate vectors of length √(D/N). The transformed lattice Γ_N has covolume 1/N; every transformed vector in the frame has each coordinate bounded by √(D/N), by Cramer's rule. Determinants are the old determinants divided in absolute value by N. Sign choices can be made anew.

Write ℓ for the shortest length of Γ_N. Lines parallel to a shortest vector have spacing h=1/(Nℓ). Choose the second basis vector with horizontal projection in [−ℓ/2,ℓ/2]. Minimality gives h≥√3 ℓ/2. The primitive frame has at most one direction on the central line, while noncentral lines meet the bounded chart only at heights jh for 0<|j|≤K/h, with K fixed. In particular h≤K for N≥2.

* If h→0, the reduced basis mesh tends to zero. For each fixed finite set of primes, remove points in pΓ_N. The fraction in any fixed test box, divided by N, tends to its area times ∏(1−1/p²) over this finite set: partition into cosets modulo their product and use the vanishing fundamental parallelogram. This works with an N-dependent lattice. Take more primes **after** taking N→∞. This proves the upper density cap c without a uniform Möbius tail estimate.
* The logarithmic tail is in fact uniform for **all** these charts. For a primitive vector w and a given nonzero determinant j/N, its possible partners lie in a single coset of Zw, hence number O_K(1+1/|w|). Off the central line, there are at most O(Nr²) vectors in a radius-r disk for r≥h, and none for r<h: count up to 2r/h lines, each with at most 1+2r/ℓ points; h≳ℓ absorbs the additive term. Annular summation gives Σ_off 1/|w|=O_K(N). The possible central direction contributes 1/ℓ=Nh≤KN. There are at most 2⌊δN⌋ possible nonzero values j/N. Thus the ordered distinct pair count with |det|≤δ is O_K(δN²), even if h vanishes extremely slowly or does not vanish. This gives the needed uniform integrability directly.
* If h fails to tend to zero, pass to a subsequence with h bounded away from zero. In the integral basis furnished by the two reduced vectors, the second coordinate j ranges over a bounded set of integers. In particular no all-prime equidistribution of the rescaled planar sample is available there: the limiting support can lie on finitely many rows.

Consequently within the maximum-determinant O(N) category, an improvement over the disk coefficient along a subsequence forces a bounded-row subsequence. To settle the unrestricted problem by this route one must handle those genuine thin families and frames with unbounded D/N (the latter might need a tight bulk window, not a cutoff on all outliers).
