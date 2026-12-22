# A Chebyshev sign change raises the cubic lower constant to 4.87446

Let L_min(r) be the shortest unrestricted signed 81/64 collision at the critical moment with r zero digit marks. The [weighted Legendre bound](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/research/principia-weighted-legendre-carry-cubic-constant.md) used nonnegative polynomial tests. Allow a signed test whose sign is fixed on the forced prefix. The first root of Chebyshev U_r sets an exact continuous half-mass cut. It gives

    liminf L_min(r)/r³ >= 4 log(17)/(π² log(81/64)) = 4.87446308…

The [all-order cubic upper bound](https://github.com/eliottcassidy2000/math/blob/8af1d4a877ac51503534496bc74d15e06121d1c4/research/principia-critical-integer-carry-cubic-upper-180.md) is independent. The bound here does not identify the integer leading constant.

## An exact half-mass cut
Put n=r+1, θ₁=π/n, x=(1−cos θ)/2, x₁=(1−cos θ₁)/2. Define the degree-(r−1) polynomial, with the removable singularity filled in,
```text
Q(x) = [U_r(1−2x)/n] · x₁/(x₁−x).
```
On x<x₁ it is positive. On the full interval [0,1], sign U_r(1−2x) is orthogonal to every polynomial of degree <r. Indeed after changing to θ the integrand expands in sin(kθ) times sign sin(nθ), with k≤r<n, because sin θ times a polynomial in cos θ is a sine polynomial. The integral over [0,π] is half the 2π integral (both factors are odd), and the 2π integral vanishes by the 2π/n periodicity of the sign. Here the standard Chebyshev identity is [U_r(cos θ)=sin((r+1)θ)/sin θ](https://dlmf.nist.gov/18.5#i).

Testing that orthogonality against Q proves integral_0^x₁ Q = (1/2) integral_0^1 |Q|: multiplying by the sign gives +|Q| before x₁ and −|Q| after. More: for every fixed ε>0 a prefix of length (1+ε)x₁ contains more than half the absolute mass *by at least c_ε/n²*, even as a signed integral. It is enough to replace ε by a smaller positive number so (1+ε)x₁ is before the second root. In the coordinate s=nθ on a fixed interval just to the right of π,
```text
Q((1−cos(s/n))/2) → (sin s/s)/(1−s²/π²)>0
```
locally uniformly away from s=π and 2π. The interval can be chosen inside the extended prefix, and the x-Jacobian there is bounded below by a positive constant times n^(−2).

## Discrete transfer
Uniformly in n, Q and |Q| have bounded total variation, and integral_0^1 |Q|=O(n⁻²). Here are estimates in θ sufficient for both statements. For 0≤θ≤2π/n, write F_n(s)=sin s/[n sin(s/n)] and G_n(s)=n²(cos(s/n)−cos(π/n)) with s=nθ. The functions F_n and G_n and their first two derivatives are uniformly bounded on this fixed s interval; both vanish at s=π and G_n(s)/(s−π) is bounded away from zero there for all sufficiently large n (it converges with derivatives to −(s+π)/2). Cancelling the common factor gives uniform sup and variation for their ratio; this part has x-length O(n⁻²). On 2π/n≤θ≤π/2 the elementary product rule gives |Q|=O(n⁻³θ⁻³), |dQ/dθ|=O(n⁻²θ⁻³+n⁻³θ⁻⁴). Integration gives bounded variation and mass O(n⁻²), using dx=(sinθ/2)dθ. On π/2≤θ≤π the multiplier x₁/(x₁−x) and its derivative are O(n⁻²). The normalized sine ratio is bounded by one and its derivative by O(n), by writing it as the average of n unit exponentials. This gives the same bounds there.

Thus the prefix signed sum and total absolute sum on the grid x=j/(L−1) differ from (L−1) times their respective integrals by O(1). Euler's earlier cubic proof ensures L/n² tends to infinity. With b=17^r and D=17b+65, that proof's forced-prefix recurrence gives e_j/D≥1−o(1) for j<κr for any fixed κ<τ=log(17)/log(81/64). If the short test prefix ending at (1+ε)x₁ lies within those forced digits, the signed weighted sum over it differs from D times its signed test sum by o(DL/n²). Outside that test prefix the worst possible cancellation is D times the absolute mass of the remainder. The strict majority makes the total positive, contradicting the marks. Consequently (L−1)(1+ε)x₁ exceeds floor(κr)−1 for large r. Since n²x₁→π²/4, let κ↑τ and ε↓0 to obtain the constant.

In the continuous box model the first-root cut is exact for these majority tests: the sign of U_r itself is admissible, has zero moments and equals +1 on that prefix. This does not by itself lift that extremizer to the integer-carry constraints.
