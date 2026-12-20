# One-bit reads exponentially hide an odd prime holonomy relation

Let p be prime and let H₁,…,H_F be uniform on the sum-zero hyperplane in F_p^F. This is the based-return law on the regular additive carousel, and also the abelian face-holonomy law of the [m-fold capped strip](https://github.com/eliottcassidy2000/math/blob/48503e02eb41ee7ec6e75f6a3efbea6e9d2df6f1/research/nemenyi-gilbreath-triangle-mask-moore-torsion.md) when p divides m, after orienting all triangles by the unglued disk. The sum cancels every interior edge and reads m times the base holonomy, hence vanishes in F_p; the one nonunit Smith entry gives codimension one, so this is exactly the image. Full named returns have total variation 1−1/p from independent uniform returns.

Assume instead that each local observer is allowed just one bit, an arbitrary membership test Hᵢ∈Sᵢ. Let V_F(p) be the maximum total variation from the product of the bit marginals. For odd p,
```
c_p = cos(π/(2p))/(p sin(π/p)),
(2c_p)^F / 2  ≤ V_F(p) ≤ (p−1)(2c_p)^F / 2.
```
The exponential base 2c_p is sharp. In particular, constant-strength dependence in the [full based returns](https://github.com/eliottcassidy2000/math/blob/f44fb21e93427d1a4de1ba46e77ef1d0337dcd10/research/lagrange-gilbreath-palette-carousel-common-quotient.md) need not survive even optimally chosen binary coarsening. This does not concern primality, nor a bound on the named nonabelian permutation returns.

## One alternating discrepancy and its Fourier control

Every proper projection of the hyperplane is exactly independent. This stays true after local coarsening. Consequently the discrepancy between the two binary laws is a single signed multiple of parity: the difference at (1,…,1) equals δ, and flipping any one bit changes its sign because the marginal discrepancy with that bit omitted is zero. Thus TV=2^(F−1)|δ|. Writing ζ=exp(2πi/p) and f̂_i(k)=p⁻¹Σ_(x∈Sᵢ)ζ^(kx), character orthogonality gives
```
δ = Σ_(k=1 to p−1) ∏_i f̂_i(k).
```
For each nonzero k, multiplication by k permutes the roots of unity. Among subsets of size a, the largest magnitude of their sum is sin(πa/p)/sin(π/p): project onto the direction of the sum and take the a roots of largest projection (a contiguous arc, with ties giving either adjacent endpoint). Maximizing over a gives c_p after normalization. This proves the upper bound.

For the lower bound choose all Sᵢ to be a maximizing arc and translate the last one by s∈F_p. By Parseval the mean over s of |δ(s)|² is Σ_(k≠0)|f̂(k)|^(2F), at least c_p^(2F). Thus a translation gives the asserted lower bound. The proof allows a different nonadaptive local map at every site.

## Exact constants in the smallest cases

For even F the optimal answer reduces exactly to one subset:
```
V_F(p) = 2^(F−1) max_S Σ_(k≠0) |f̂_S(k)|^F.
```
Hölder gives the upper bound for mixed Sᵢ; using a maximizing S at half the sites and −S at the others gives equality by conjugation. For p=5 the nontrivial sizes are 1 and 2 up to complements. A singleton has four magnitudes 1/5; a pair has magnitudes φ/5 and 1/(5φ), twice each. Their squared mean exceeds the singleton's, so power means show the pair wins for every even F≥2. Hence
```
V_F(5) = (2φ/5)^F + (2/(5φ))^F       (F even).
```
For p=3 the general upper bound is attained by singleton tests in every coordinate, so V_F(3)=(2/3)^F for all F≥2. For p=2 keeping the bit itself recovers the full parity constraint and V_F(2)=1/2. The exponential loss is therefore specific to squeezing an odd-order relation through binary local reports, not to high arity alone.
