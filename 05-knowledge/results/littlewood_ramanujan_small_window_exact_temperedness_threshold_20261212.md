# A sufficiently small Euler half-window forces exact temperedness

December 12, 2026. [Exact zero half-windows](https://github.com/eliottcassidy2000/math/commit/150cf7be0a0939d770d43f8e0d45d30a18397a59) force a simple rotated cyclic spectrum. [Riemann's quantitative reflection](https://github.com/eliottcassidy2000/math/commit/27fcffa9e17a9595c8698bfd48afe948c23bd7a1) bounds the escaping radius for a small nonzero window. Combining its reflected defect with the cyclic-root geometry gives a stronger conclusion below an explicit power-law threshold: the radius is **exactly one**.

**Theorem.** For n≥2 and B≥1 there is c(n,B)>0 with the following property. Let P(z)=∏(1−α_i z) be reciprocal-conjugate, with n factors and 1≤R=max|α_i|≤B. Let h=⌊n/2⌋ and ε be the largest absolute value of the h Euler coefficients starting at M≥1. If
```
ε ≤ c(n,B) (M+n)^(−(n−1)),
```
all the roots are simple and unit-modulus. There is a rotated k-grid with M+h≤k≤M+n−1 which injectively matches the roots of P; in angular distance the displacement is at most C(n,B) [(M+n)^(n−1) ε]^(1/max(1,n−h−1))/k. The threshold exponent is not claimed sharp. This is a local sufficient certificate, not an estimate that cuspidal representations necessarily supply such a window.

## From the reflected error to a nearly unit monomial

Write D=M+h, r=n−h−1 and truncate the Euler series before M, giving
```
F=P Q=1+z^M E+z^D T,   deg E<h,   deg T≤r.
```
Riemann's bounds give ||E||₁≪ε,
```
||TT*−z^r||₁ ≪ (M+n)^(n−1) R^M ε(1+ε),
R^M−R^(−M) ≪ (M+n)^(n−1) ε(1+ε).
```
In this notation T* is conjugate reversal padded to degree r. Thus if ξ=(M+n)^(n−1)ε is sufficiently small, R^M stays bounded and the first error is η=O(ξ).

For r>0, every root β of T inside the unit disk satisfies |β|^r≤η by evaluation of TT*−z^r. An outside root has reciprocal conjugate in the disk as a root of T*, giving |β|^(−r)≤η. Thus each root of T is either within η^(1/r) of zero or at least η^(−1/r) away. Factor the near roots as (z−β), the far ones as (1−z/β), and absorb the remaining factor in c. On |z|≤2, replacing these factors by z and 1, respectively, changes the product by O_r(η^(1/r)) by a telescoping product bound. At z=1 the modulus of T is 1+O(η), since TT*(1)=|T(1)|². Hence the absorbed c has modulus 1+O_r(η^(1/r)), and we may replace it by a unit c₀. We have
```
sup_(|z|≤2) |T(z)−c₀ z^j| ≪_r η^(1/r),    0≤j≤r.
```
For r=0 the same conclusion holds with the first power of η, since T is constant. The exact-zero case is already the unit-monomial identity.

## Match in reciprocal-invariant root neighborhoods

Put k=D+j and let ζ run through the roots of 1+c₀z^k. Around each ζ use the neighborhood `z=ζ exp(w), |w|<1/(4k)`. They are disjoint and invariant under z↦1/conj(z), because this sends w to −conj(w). On their boundaries, |1+c₀z^k|=|1−exp(kw)| is bounded below by an absolute positive constant: |kw|=1/4 and the Taylor tail after the linear term is less than 1/16. On the same boundaries |z|^M and |z|^D are bounded by exp(1/4). Thus the defect `z^M E+z^D(T−c₀ z^j)` is uniformly small, and Rouché gives exactly one zero of F (counting multiplicity) in each neighborhood.

If w₀ is a root of P inside or on the unit circle, then F(w₀)=0 and the same approximation on the unit disk gives |1+c₀w₀^k|≪ξ^(1/max(1,r)). The principal logarithm near one shows w₀ belongs to the appropriate grid neighborhood with |log(w₀/ζ)| at most that error times O(1/k). An off-circle interior root would have a distinct reciprocal conjugate P-root in the very same neighborhood, impossible by the count. Every off-circle pair has an interior root, so P is unit-modulus. A repeated unit root likewise contradicts the count. This also proves the angular estimate.

The key is that the matching disks are reciprocal-invariant: a radial displacement estimate alone would not force the radius to equal one. For rank two the threshold need not decay with M at all: an off-circle pair has a common angular phase, and the normalized Euler coefficient divided by that phase has magnitude R^M+R^(M−2)+⋯+R^(−M)≥M+1. That rules out any claim that the general threshold power is optimal.
