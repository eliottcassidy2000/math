# A growing window of zeros for the finite affine period sum

The [fixed-index zero theorem](https://github.com/eliottcassidy2000/math/blob/b99a5c20ce6cc997dd53d9b092eff82f4f4e9dc6/research/absolute-shtuka-critical-window-complex-zero-lattice.md) has a uniform version with linearly many indices. Use its variables a=k(γ−b)log p, z=a/k, endpoint functions L,R and h=log H. There are positive constants δ,c for the fixed local return such that, for every nonzero integer |j|≤δ k, the finite period sum has one simple zero in a small fixed disk about 2πij. Uniformly in those indices its displacement from the unique small solution of
```
a=2πij+h(a/k)
```
is O(exp(−ck)). The disks may be chosen disjoint, and the center disk j=0 contains no zero. In particular, along j/k→θ with |θ|<δ, the displacement in a coordinates converges to h(2πiθ). This recovers the endpoint function on a fixed imaginary interval, rather than just its first derivatives at the origin.

**Uniform error.** In the discrete decomposition of the [all-order endpoint theorem](https://github.com/eliottcassidy2000/math/blob/c58dda0c19610f54cf4b85fca12c4a3c9827c632/research/absolute-shtuka-critical-window-all-order-boundary-expansion.md), for the test f=1 the modulus of every complex period weight depends only on Re(a). Hence its dropped terms obey the same O(k p^(−k)) estimate throughout |Re(a)|≤1, regardless of Im(a). More explicitly the low-shell and finite-period terms are exact up to the same finite Smith errors; in the missing-tame terms, |exp(a w/k)| is bounded uniformly on 0≤w≤k and |p^(-r t)exp(−at/k)|≤p^(-r t)exp(t/k) when the geometric tail is extended. The finitely many tame coefficients are bounded uniformly for |z| sufficiently small. Thus the holomorphic approximation
```
F_k(a)=A(e^a−1)/(e^(a/k)−1)+L(a/k)+e^a R(a/k)+O(k p^(−k))
```
holds uniformly on the strip |Re(a)|≤1, |Im(a)|≤3πδ k, for small enough δ. The quotient is taken by continuity at zero.

**Uniform root control.** Shrink δ so H(z) is nonzero, h is holomorphic with bounded derivative and |h(z)|<1/10 on the relevant z disk. In each a disk of radius 1/4 about 2πij, the map a↦2πij+h(a/k) is a contraction for large k and maps the disk strictly into itself. The model e^a−H(a/k) has exactly one simple zero there: taking the local logarithm recovers the contraction equation, and its derivative at the root is e^a(1−h'(a/k)/k), bounded away from zero. On the disk boundary its modulus is bounded below uniformly, by comparison to e^a−1 with δ shrunk further. Multiplying F_k by e^(a/k)−1 and dividing by the nonzero denominator of H gives this model plus O(k p^(−k)). Rouché first on the fixed disk and then on a disk of radius C k p^(−k) about the model zero proves existence, uniqueness and the error (absorb the polynomial into c). This multiplication introduces no spurious zero on any noncentral disk, since |a/k| is small and a≠0 there. On the central disk the uniform limit of F_k/k is A(e^a−1)/a and is nonvanishing. Finally the contraction equation gives the θ-limit directly.

The conclusion concerns zeros of a finite one-prime orbit partition sum, not any arithmetic L-function.
