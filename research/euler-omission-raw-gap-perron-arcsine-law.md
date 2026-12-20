# The raw seam minimum has an arcsine-distributed Perron correction

The [eventual raw minimum](https://github.com/eliottcassidy2000/math/blob/7a6a7aabfa46d9e2e712bb3453ec042737a76461/research/hadamard-erdos-two-eventually-exact-raw-seam-minimizers.md) is the sequence a_n with n=L−2, a_0=0, a_1=64, a_2=0 and a_(n+3)=4a_(n+1)+16a_n. Its leading approximation errs on both sides infinitely often: after scaling by the modulus of the complex carry eigenvalues, the error has an exact limiting empirical distribution.

Let P(x)=x³−4x−16; its roots are the positive real λ and the nonreal conjugates α,ᾱ. Put ρ=|α|=4/√λ, and C(z)=64z/P'(z). The generating function 64t/(1−4t²−16t³) gives exactly
```
a_n = C(λ) λ^n + 2 Re(C(α) α^n).
```
Thus the empirical law of (a_n−C(λ)λ^n)/ρ^n is the arcsine law on [−2|C(α)|,2|C(α)|]. In particular each sign occurs with limiting density one half, and the amplitude bound is sharp along subsequences. The same conclusions apply to the eventual minimum, because a finite initial segment does not affect any empirical limit.

To see the required irrational rotation, P is irreducible over Q by testing its possible integer roots, and its negative discriminant makes its splitting group S3. If α/ᾱ were a root of unity, every field conjugate would have modulus one. But a splitting-field automorphism sends α to λ and ᾱ to a complex root, and λ>3 while ρ<4/√3<3. This is impossible. Thus arg(α)/(2π) is irrational. For each nonzero Fourier mode the empirical exponential sum tends to zero by the geometric-series identity, so the phases are equidistributed. Pushing uniform phase forward by cosine proves the stated law. This prices the secondary correction in the reference carry model, not in either unrestricted Erdős problem.
