# Every moment has its own near-full wheel crossover

The [marked TV crossover](https://github.com/eliottcassidy2000/math/commit/ad8b1b8f826f71d8ecc0135da2703d2f545cf6d5) and [exact variance split](https://github.com/eliottcassidy2000/math/commit/d234db8d12cf14d7b8c27566ddf89512176d5f20) are the first two readings of one hierarchy. Keep the same thinned-lattice notation: A=aW→0, d=φ_Euler(W), b=A/d, w=exp(−2π²/A²)/d, and independent deletion probability e. Here W may grow through squarefree odd cores, U is uniform physical phase, and Z is normalized Gaussian weight after deletion. Throughout assume e/b→0. Fix any real p>1. Then
```
 E|Z−1|^p = (2w)^p E|cos(2πU0)|^p
              + e b^(p−1) ∫ φ(x)^p dx
              + o(w^p + e b^(p−1)),
```
where U0 is uniform on [0,1] and φ is the standard Gaussian density.

Thus the pth moment first sees deletion at e of order w^p/b^(p−1). These thresholds are separated by the vanishing factor w/b as p increases. At any such crossover, TV still has its untouched leading constant, because e/w→0. Even when the normalized likelihood has the same weak limit and the same lower moments as the untouched cosine, its pth moment can register a nonzero correction.

## 1. One-hit asymptotics for every moment

Write D=(b/(1−e)) Σ_j δ_j φ(aj+U), with j restricted to eligible sites and δ_j independent Bernoulli(e). For each fixed p>1 we show
```
                E D^p ~ e b^(p−1) ∫ φ^p .
```
The case e=0 is read as zero. Restrict first to physical positions in a fixed compact interval. Uniformly in phase, the number of its eligible sites is O(1/b); this follows from counting complete wheel periods with at most two incomplete periods, since A→0. The contribution of exactly one deletion is
```
    (b/(1−e))^p e Σ_{j in compact} φ(aj+U)^p [1+O(e/b)].
```
If the number of deletions is N, its mean is O(e/b). For fixed p, E[N^p 1_{N≥2}]=O_p((e/b)^2). For instance dominate by a fixed integer power at least p and expand using factorial moments, bounding the single-hit part separately. Each Gaussian height is bounded, so the contribution of at least two deletions is o(e b^(p−1)). On bounded intervals the b-weighted eligible grid converges to Lebesgue measure uniformly over phase whenever A→0; test continuous functions by full-period Riemann sums. This gives the compact version of the desired asymptotic.

To remove the compact cutoff, split its exterior into fixed unit intervals. Each has O(1/b) eligible sites uniformly in phase, and E[N^p]=O_p(e/b) there. Minkowski bounds the L^p norm of the exterior deletion mass by a constant times (e b^(p−1))^(1/p) times the sum of the suprema of φ over those unit intervals. The sum tends to zero as the compact window expands. This justifies the full assertion, without a Poisson approximation at a nonvanishing deletion count.

We also need E D^(p−1)=O_p(e b^(p−2)). For p>2 apply the same moment estimate at order p−1. For p=2 use E D=e/(1−e). For 1<p<2 use subadditivity of x↦x^(p−1) and average Σ φ^(p−1) over full phase, giving precisely the indicated upper order.

## 2. Separate phase from rare deletions

Let G be the unthinned likelihood at the same phase. Then Z=G/(1−e)−D. The full-core Fourier estimate gives ||G−1||_∞=O(w) and G−1 equal to the first cosine + o(w) uniformly. Set X=G−1. The scalar inequality, for y≥0,
```
  ||x−y|^p − |x|^p − y^p| ≤ C_p (|x|^(p−1)y + |x| y^(p−1))
```
makes no independence assumption between phase and D. Its expected error is O(w^(p−1)e + w e b^(p−2))=o(e b^(p−1)), since w/b→0. Finally the normalization shift G e/(1−e) has L^p mass O(e^p)=o(e b^(p−1)); the L^p triangle inequality allows it to be removed at o(w^p+e b^(p−1)) cost. Compute E|X|^p from the first harmonic and combine.

For a comparison to lower moments, set e b^(p−1)/w^p→τ∈(0,∞). Then every fixed 1<r<p has e b^(r−1)/w^r→0, so its normalized rth moment retains the cosine limit. At order p there is an additional τ∫φ^p, and any fixed order >p has a diverging normalized moment. At p=2 this recovers the exact earlier variance analysis at leading order, whereas p→1 signals the separate TV transition (this proof does not claim an estimate uniform as p approaches 1).

The model here is the independent Bernoulli-thinned limiting lattice. It does not estimate finite endpoint distributions or prime gaps.
