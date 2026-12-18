# The correlated horizon approaches two turns at inverse-length speed

Let T_k be the infimum of δN over all positive correlated cubic clocks that exactly cancel the named spectrum {0,δ,…,kδ}. This permits arbitrary continuous laws on the time triangle, not only a fixed mesh or a fixed number of atoms. Let d=floor((k+1)/2). For k≥3,
```
4π/(k+1) ≤ 4π−T_k ≤ 4 arccos(2 cos(π/(d+1))−1).
```
In particular **4π−T_k is of exact order 1/k**. The right side is asymptotic to 8√2π/k. This does not decide the best constant or the shortest horizon at a specific small k; see the [continuous three-line bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/546165f2c80632dfd37b87c33247db518f341481/sources/artin-three-harmonic-three-edge-lower-bound.md) for a different low-order certificate.

## Missing rectangle and a localized Fourier certificate

Normalize x=δX,y=δY. For any clock with x+y≤T<4π put g=4π−T, α=g/4, c=2π−α. On the two-dimensional torus, its pushforward avoids the open square I×I with I=(2π−2α,2π). Indeed every nonnegative representative in I is at least its residue in [0,2π), and two such residues would sum to more than 4π−4α=T. The missing square is not a hole in either marginal separately.

Choose a polynomial Q on the unit circle of degree at most d−1 with mean square 1 that maximizes the constant coefficient of cos θ·|Q(e^(iθ))|². The answer is λ=cos(π/(d+1)): in coefficient coordinates the matrix has 1/2 on either adjacent diagonal, and the positive discrete sine eigenvector has this eigenvalue. This is the same arc-localizing calculation as the one-port argument in [the named-harmonic obstruction](riemann-artin-named-harmonics-shared-clock-exact-obstruction.md), but here the test is genuinely two-dimensional.

Put
```
F(x,y) = [cos(x−c)+cos(y−c)−(1+cos α)]
         · |Q(exp(i(x−c))) Q(exp(i(y−c)))|².
```
Outside I×I at least one cosine is ≤cos α and the other ≤1, so F≤0 on the clock's support. On the other hand the Fourier support of F has hex norm at most 2d−1≤k: before the cosine multipliers the two coordinate magnitudes are ≤d−1, and a cosine shifts just one coordinate by 1. All its nonconstant Fourier terms therefore vanish for an exact clock. The expectation is its constant coefficient 2λ−1−cos α. Thus cos α≥2λ−1, giving g≤4 arccos(2λ−1). For k≥3, d≥2 and the formula is nontrivial. The lower bound on g is attained as an inequality by the independent construction: two uniform (k+1)-point root grids have combined horizon 4πk/(k+1). Its order therefore cannot be improved by introducing correlations.

## Structure that transfers

The [optimal atom count](riemann-artin-named-progression-optimal-atom-count-hexagonal-codes.md) identifies the hexagon of genuinely accessible Fourier modes; replacing it by a square would overstate the available degree. The [radial-band atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/radial-band-filter/README.md) separates fixed-mode tests from a continuum band, and the [marked matrix halves atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) keeps the sum cut distinct from either port. Here that cut creates an open square disjoint from the support; a tensor-product sine eigenvector converts the missing patch into a positive mean. The proof prices only spectral readout for the named progression.
