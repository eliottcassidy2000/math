# Exact quadratic weighted Fourier norm threshold

Inspired by the weighted Fourier norm in [note 208 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000208-polynomial-fourier-growth). This is an elementary real harmonic-analysis result for quadratic Boolean functions, not a general-degree theorem or a security analysis.

For f(x)=(-1)^Q(x) on F₂^n, Q of degree at most two, write B for its alternating polar bilinear form and r=rank B. For 0≤ρ≤1,

Σ_a |fhat(a)| ρ^wt(a) ≤ 2^(−r/2)(1+ρ)^r.

The universal threshold for this expression to be ≤1 for every quadratic is exactly ρ=√2−1. For 0<ρ<1 equality in the rank bound holds precisely when the affine Fourier support is a coordinate r-plane through zero.

Proof. Squaring each normalized Fourier coefficient, use x'=x+h. The inner average over x vanishes unless h∈rad B; on the radical Q(h)+Q(0) is linear. Thus |fhat(a)|² equals 2^(-r) on the affine coset of (rad B)^⊥ defined by that linear functional, and zero elsewhere. Choose r pivot coordinates on which this affine coset projects bijectively to F₂^r. Every lift has weight at least the weight of its pivot word. Summing gives the asserted bound. At 0<ρ<1 equality forces each lift to have every nonpivot coordinate zero, which is exactly the coordinate plane condition. For sharpness, Q=x₁x₂ has r=2, full two-bit support, so norm=(1+ρ)²/2. More generally direct sums of disjoint pairs achieve equality for every even r. Conversely any alternating form nondegenerate on a selected set of r coordinates with no affine terms on its complement attains equality.

For r=0 the support is a singleton; its norm is ρ^wt(a), with equality only at a=0 in the open interval.

This also prices one missing pivot. If the support is not a coordinate plane, write it as y→(y,Cy+d) after arranging pivot coordinates first. If any nonpivot coordinate is nonconstant, its value 1 has probability at least ρ/(1+ρ) under the independent Bernoulli(ρ/(1+ρ)) law on y. Indeed, parity on k≥1 bits has probabilities (1±((1−ρ)/(1+ρ))^k)/2. If nonpivot coordinate is constantly one its probability is 1. Consequently the fractional loss versus the bound is at least (1−ρ)ρ/(1+ρ). This is sharp: add exactly one duplicate pivot coordinate and keep the others zero. An alternating rank-r form with this image exists for even r, e.g. replace x₁ by x₁+x_(r+1) in a disjoint pair quadratic. At √2−1 the maximum for non-coordinate support is thus 1−(1−ρ)ρ/(1+ρ).

Verification: 33,866 quadratic coefficient banks (constant omitted) through n=5, fast Walsh sums, no violation at threshold (maximum excess 6.7e−16). The proof is dimension-free.

Archive bridges:
- [Binary alternating rank-two walk](https://github.com/eliottcassidy2000/math/commit/139a8f96fb745aa9f2ec88f7963d965cc5e2108c) identifies named polar rank rather than dimension.
- [Boolean moment null spaces](https://github.com/eliottcassidy2000/math/commit/6b119b2a6b43224c728b10338f1cd845b0d7a53f) use affine support with a named deletion bank.
- [Coordinate isolation in Schur squares](https://github.com/eliottcassidy2000/math/commit/6221359860c2c031bc70c57a83f7a791d5c33bce) distinguishes isolated units from merely large span; here the strict gap quantifies one extra non-coordinate mark.
- [Sensitive quadratic cube reflection](https://github.com/eliottcassidy2000/math/blob/aad46a862235b8aef7cc83a6dffc4e588cf98510/research/shannon-crypto-notes-217-quadratic-sensitive-slicing-reflection.md) retains named toggles instead of an aggregate weight. The Fourier support likewise remembers which pivot is repeated.
