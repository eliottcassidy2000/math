# The second term of the box-height Clebsch-line collision count

2026-12-10. This sharpens the concurrent angular and rational-rotation leading laws for the rational lines in the cube-zero Pollock slice. The number of unordered pairs of distinct sorted lists (0,±a,±b) with each entry in [−R,R] and the same square moment is
```
(log 2/π²) R² log R + C_box R² + O(R^(3/2) log(2R)).
```
Here C_box is given below by convergent angular lattice constants and a compact integral. This is only the line/line sector, not the full cube-zero or full Pollock collision count.

## Two marked factors

For nonzero Gaussian integers z,z' of equal norm, the reduced rational rotation is
`z'/z=(a+ib)/(a−ib)`, with (a,b) primitive up to sign. Choose 0≤φ=arg(a+ib)<π. Let δ=1 for opposite parity and δ=2 for both odd. Set d=sqrt((a²+b²)/δ) and σ_1=0, σ_2=π/4. Divide numerator and denominator by 1+i when δ=2. The two Gaussian integers are uniquely these reduced factors times a common nonzero w∈Z[i]. If ψ=arg w and ρ(θ)=1/max(|cos θ|,|sin θ|), define
```
J_δ(φ,ψ)=min(ρ(ψ+φ−σ_δ),ρ(ψ−φ−σ_δ)).
```
Then the actual box condition is d|w|≤R J_δ(φ,ψ). In these scaled half-plane d-coordinates the density of each primitive parity class is the same λ=4/π². For δ=1 it is the primitive opposite-parity density; for δ=2 the both-odd density 2/π² doubles under the scaling.

Put
```
A(2φ) = (1/2)∫_0^(2π) J_δ(φ,ψ)^2 dψ,
B_δ(ψ) = (1/2)∫_0^π J_δ(φ,ψ)^2 dφ,
I = ∫_0^π A(2φ) dφ = ∫_0^(2π) B_δ(ψ) dψ =16 log 2 .
```
The first is the intersection area of two unit squares with angle 2φ, independent of δ, as in [the rotation proof](https://github.com/eliottcassidy2000/math/commit/8867ba962c2385e889e95823ca95538f430f7348).

## Renormalized constants

Use the same primitive representatives and parity conventions in each sum. Define
```
D_δ = lim_(T→∞) [∑_(d≤T, parity δ) A(2φ)/d² − λ I log T],
W_δ = lim_(T→∞) [∑_(0<|w|≤T) B_δ(arg w)/|w|² − I log T],
J_* = (1/2)∫_0^π∫_0^(2π) J_δ(φ,ψ)^2 log J_δ(φ,ψ) dψ dφ .
```
J_* is independent of δ by angular shift. The limits converge, with errors O(log(2T)/T) and O(1/T) respectively. For a Lipschitz angular weight, ordinary lattice counting has weighted error O(T) by a cell comparison (the angular gradient is O(1/r), integrable in disk area), and primitive parity-restricted counting has O(T log(2T)) by Möbius inversion over odd divisors in the respective parity cosets. The same cell estimates apply to bounded star-shaped regions with the Lipschitz radii J_δ. Partial summation gives the stated limit errors.

The second coefficient is
```
C_box = [∑_(δ=1,2) (D_δ+λ W_δ+λ(J_*−I/2)) − 32]/128 .
```

## Hyperbola split with a square-box overlap

Write H=2^(1/4) sqrt R. Because J_δ≤sqrt 2, every valid pair of factors has d≤H or |w|≤H. Count both cases and subtract their intersection. In this proof the unconverted count is ordered Gaussian pairs, with diagonal included.

For fixed d≤H, counting w by area gives R² A(2φ)/d²+O(R/d+1). Summing errors costs O(RH+H²). Thus the first count is
`R²[λ I log H+D_δ]+O(R^(3/2)log(2R))`.
For fixed w≤H, counting primitive d in the prescribed half-plane and parity class gives λ R² B_δ(ψ)/|w|²+O((R/|w|)log(2R)+1). Hence the second count is
`λ R²[I log H+W_δ]+O(R^(3/2)log(2R))`.

In the overlap d≤H, |w|≤H, count w first at a given d. Write u=d/H. The w-area, scaled by H², is
```
C(u,φ) = (1/2)∫_0^(2π) min(1,J_δ(φ,ψ)^2/(2u²)) dψ .
```
Counting w costs O(H) error per d. Then use a weighted primitive Riemann sum in d with O(H log(2H)) error before multiplying by H². The radial weight is uniformly Lipschitz on the scaled half-disk, because it is constant for u≤1/sqrt 2. This overlap is therefore
```
λ H⁴ ∫_0^π∫_0^1 C(u,φ) u du dφ + O(R^(3/2)log(2R)).
```
For fixed J between 1 and sqrt 2 the u-integral is elementary:
```
∫_0^1 u min(1,J²/(2u²)) du = J²/4 + (J²/2)log(sqrt 2/J).
```
As H⁴=2R² and log H=(log R)/2+(log 2)/4, subtraction cancels the arbitrary splitting-scale logarithm and leaves λ(J_*−I/2)R² as the overlap correction besides the lattice constants. The leading coefficient summed over δ is 2λI=128 log 2/π².

Finally the Gaussian-pair contributions where either point is on an axis or an equal-leg diagonal are Oε(R^(1+ε)): there are O(R) corresponding norms, and r₂(N)≪εR^ε per norm. For every other z exactly eight partners represent the same sorted list, so the ordinary diagonal contributes 8((2R)²+O(R))=32R²+O(R). Remove it, divide by 8² for the two orbit sizes, then by two for ordering. This gives the coefficient and error stated above. The two boundary constants use the genuine angular weight; replacing them by radial counts would lose the box-dependent R² coefficient.
