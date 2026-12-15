# The Pascal repair cusp has a nonconstant dyadic amplitude

The [continuous uniform repair curve](https://github.com/eliottcassidy2000/math/blob/90f28e0c94a2e53648cb2188bd68655b1975aa8f/research/gilbreath-pascal-repair-continuous-rate-curve.md) has a square-root endpoint cusp, already visible on the two-word repetition codes. It does **not** have a single square-root leading constant. The coefficient varies with the position inside each dyadic octave.

Write C_{N,T} for the binary polynomials of degree less than dyadic N divisible by (1+z)^T. Write f(T/N) for the normalized uniform mean Hamming repair cost, with the known continuous extension and f(1)=1/2. For dyadic ρ=t/b in [1/2,1], define
```
W(ρ) = (1/b) E max_{c ∈ C_{b,b−t}} Σ_j (−1)^c_j G_j ,
```
where the G_j are iid standard Gaussians. W is independent of the dyadic representation and extends continuously to that interval. For δ>0 small, choose the unique dyadic integer m with ρ=mδ in (1/2,1]. Then, uniformly in the position ρ,
```
(1/2−f(1−δ)) / √δ = W(ρ)/(2√ρ) + o(1)    as m→∞ .
```
The function W(ρ)/(2√ρ) agrees at the two octave endpoints and is nonconstant inside. In particular, along δ=1/m and δ=3/(4m), the limiting constants are distinct.

## Repeated blocks give soft observations

Take δ=t/(mb) with 0<t≤b and m,b powers of two. In F₂[z], writing R=1+z,
```
R^(mb−t) = (1+z^b+⋯+z^((m−1)b)) R^(b−t).
```
Every codeword is therefore exactly m consecutive copies of one word of C_{b,b−t}. (The remaining multiplier has degree less than t.) If X is the uniform input with independent bits in all m copies, put S_j=Σ_i(−1)^X_ij. Against a repeated word c, the Hamming distance is (mb−Σ_j(−1)^c_j S_j)/2. Subtracting the normalized minimum from 1/2 gives the exact expected soft-maximum identity
```
2√m (1/2−f(1−δ))
  = (1/b) E max_c Σ_j (−1)^c_j S_j/√m .
```
The S_j are independent sums of m fair signs. A scalar standardized sum can be coupled to a standard normal with E|S_j/√m−G_j|=ε_m→0: use one-dimensional quantile coupling, the central limit theorem and uniform integrability from the bounded second moment. Couple the b coordinates independently. The maximum changes by at most the ℓ¹ norm of the difference of inputs; hence the normalized width differs by at most ε_m, uniformly over b, t and the code. After division by 2√ρ, this proves the uniform dyadic asymptotic.

Under common doubling of b,t the smaller code splits into odd and even copies, leaving its Gaussian width per coordinate invariant. For ρ≤σ at common width b the Gaussian maximum over the larger code is the maximum over 2^(b(σ−ρ)) cosets of the smaller one. Each coset maximum has the same mean by Gaussian sign symmetry and is √b-Lipschitz. [Gaussian concentration in exponential-moment form](https://www.math.univ-toulouse.fr/~ledoux/matrix.pdf#page=6), followed by log-sum-exp (no coset independence needed), gives
```
0 ≤ W(σ)−W(ρ) ≤ √(2 log(2) (σ−ρ)).
```
Thus W extends continuously. The uniform dyadic estimate passes to all real δ by the continuity of f and W on each fixed octave. The endpoint values below agree on adjacent octaves.

## Two different leading coefficients

Put μ=E|G|=√(2/π). At ρ=1 the smaller code is unrestricted so W(1)=μ. At ρ=1/2 use b=2, t=1, the two-word repetition code; W(1/2)=μ/√2. Both give coefficient μ/2.

At ρ=3/4 use b=4, t=3, the single-even-parity code. The unconstrained best sign vector has fair parity independent of the magnitudes. On wrong parity it is optimal to reverse the smallest magnitude, losing twice that magnitude. Hence
```
W(3/4) = μ − (1/4) E min(|G₁|,|G₂|,|G₃|,|G₄|).
```
The half-normal survival S(x) has hazard at least μ for x≥0: writing S(x)=2φ(x)∫₀∞exp(−xu−u²/2)du makes the hazard 2φ(x)/S(x) an increasing function with value μ at zero. So E min≤1/(4μ). As 32(1−√3/2)>π, this implies W(3/4)>μ√3/2. Consequently W(3/4)/(2√(3/4)) is strictly larger than μ/2. This proves nonconstancy without numerical quadrature.

For a finite check, at m=2 the ρ=3/4 formula gives f(5/8)=33/128, the existing exact value. Under repeated doubling the same expression equals a finite binomial sum: replace |G| by |S_m|/√m and compute E min as the sum of fourth powers of its survival at the lattice levels. None of these arguments replaces the uniform measure by the actual sequence of prime gaps or certifies an incoming carry.
