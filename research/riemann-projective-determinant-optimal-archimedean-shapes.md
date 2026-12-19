# The half-disk coefficient is optimal among bounded continuum shapes

The [primitive half-disk construction](https://github.com/eliottcassidy2000/math/blob/fe2bbe5b57ce86bcb23b9251b133987e14af3806/research/absolute-shtuka-projective-primitive-disk-second-order-upper.md) gives second-order coefficient log(π/6)−1. No fixed bounded Jordan region in a projective half-plane gives a smaller coefficient by collecting its primitive lattice points. The equality shapes, up to null sets, are precisely halves of origin-centered ellipses. This is a continuum optimum, not yet a lower bound for arbitrary discrete minimizers.

## Radial sorting leaves an angular entropy

Let the region have area A, with angles θ in [0,π). Normalize μ=dθ/π. Define f to be the angular density relative to μ, so ∫f dμ=1. For every ray, replace its original radial support by the interval from 0 filling the same amount of radial area. In the coordinate u=r²/2, that is the initial interval of the same length. Since log r is increasing, this replacement can only lower the mean log r, strictly unless the ray is already radially filled up to null sets. The distribution of the angle is unchanged. The sorted radius is R(θ) with R²=2Af/π, so for two independent uniform points X,Y in the region:

    E log|det(X,Y)| ≥ log(A/π) − 1
                      + ∫ f log f dμ − Σ_(n≥1) |f̂_n|²/n.

Here f̂_n=∫ f exp(−2inθ) dμ. The radial contribution after sorting is log(2A/π)−1+∫f log f. The angular contribution uses log|sin(θ−φ)|=−log 2−Σ cos(2n(θ−φ))/n. Bounded f makes the angular integration legitimate by the L2 Fourier series, or by Abel summation.

## A short proof of the circle entropy bound

This is the circle logarithmic Hardy–Littlewood–Sobolev bound in Fourier form. A coefficient proof gives the normalization and equality without importing another theorem. For an analytic g(z)=Σ_(j≥1) a_j z^j, write exp(g(z))=Σ b_n z^n. In each coefficient, Cauchy–Schwarz with weights ∏(j^(-m_j)/m_j!), over Σ j m_j=n, gives

    |b_n|² ≤ Σ_(Σjm_j=n) ∏ [(j|a_j|²)^(m_j)/m_j!].

The weights sum to 1 because their generating function is exp(Σ z^j/j)=1/(1−z). Sum over n and use Parseval: log∫ exp(2 Re g) dμ ≤ Σ j|a_j|². Take a_j=f̂_j/j, with z=exp(2iθ). For bounded f the series for g is absolutely summable by Cauchy–Schwarz. The entropy inequality against the normalized density exp(2 Re g) now gives

    ∫ f log f dμ ≥ ∫ 2f Re g dμ − log∫ exp(2 Re g) dμ
                  ≥ Σ |f̂_j|²/j.

Equality implies equality in every coefficient Cauchy–Schwarz step. Compare the partitions consisting of one part n and of n parts 1: n a_n=a_1^n. The finite sum Σ j|a_j|² forces |a_1|<1. Equality in the entropy step then gives f=(1−|a_1|²)/|1−a_1 exp(2iθ)|² (with the orientation convention determined by a_1). Conversely these Poisson densities give equality. The reciprocal radial-square function of the sorted shape is therefore a positive constant times 1+|a_1|²−2 Re(a_1 exp(2iθ)), exactly the angular quadratic form of a centered ellipse.

## Return to primitive lattice points

For a fixed bounded Jordan region S of area A in the half-plane, primitive points in RS still have N~A R²/ζ(2), and their empirical distribution tends to the uniform distribution on S. The primitive half-disk note's logarithmic strip bound applies unchanged by containing S in a disk; it also controls subsets of size asymptotic to the full sample. Hence this family's second-order coefficient is log(ζ(2)/A)+E log|det(X,Y)|. The continuum inequality bounds it below by log(ζ(2)/π)−1=log(π/6)−1, with equality as above. Equivalently, a fixed affine reshaping by an area-preserving linear map cannot improve the disk because it preserves every determinant.

The continuum argument also works for bounded support densities bounded above by a fixed constant: fill each ray from the origin at the density cap before applying the same angular inequality. The open step for the unrestricted discrete optimum is a suitable compactness or tail-control theorem for minimizing configurations, not another search among fixed bounded shapes.
