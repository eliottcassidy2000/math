# Reflection removes every odd correction at tangent totals

This extends the [fourth-order tangent tail](gilbreath-tangent-kernel-skew-and-fourth-order-tail.md) in the Gaussian comparison model. No prime-gap claim is made.

Let Δ be real analytic near s>0, with Δ(s)=Ms, Δ'(s)=M and Δ''(s)<0. Assume the established adjacent-count rule: on the cell U=s(k+u), 0≤u≤1, the deficit H(U)=MU−G(U) is the smaller of the costs for k and k+1 active lanes. Write n=k+1/2, z=1/n, w=u−1/2 and g(x)=Mx−Δ(x). Define analytic continuations of the branch costs by
```
L(u,z)=(z⁻¹−1/2) g(s(1+wz)/(1−z/2)),
R(u,z)=(z⁻¹+1/2) g(s(1+wz)/(1+z/2)).
```
The apparent singularities are removable because g has a double zero. Exactly L(1−u,−z)=−R(u,z). Put α=−s²Δ''(s)/2>0. The normalized difference (L−R)/z at z=0 is α(2u−1). The implicit function theorem gives the analytic switch v(z), with v(0)=1/2 and v(−z)=1−v(z). In particular the switch displacement has only odd powers of the centered reciprocal.

For real q=p+2, put W(u,z)=(1+wz)^(-q). The exact normalized cell integral for z>0 is
```
J(z)=∫₀^v(z) W L du + ∫_v(z)^1 W R du.
```
The right-hand side, not the minimum formula at negative z, is the analytic continuation. Reflection preserves W and exchanges the two integrals with a minus sign: J(−z)=−J(z). Thus J(z)=α z/12+O(z³), with only odd Taylor powers. In particular the shifted strip is already included in this symmetry; it need not be approximated by a triangle at higher orders.

For μ=dG', integration by parts at U=sk eliminates both boundary terms (H=H'=0 there). The signed weighted tail equals −p(p+1)s^(1−q) times the sum over cell midpoints n=k+1/2,k+3/2,… of n^(−q)J(1/n). Midpoint Euler–Maclaurin adds only even increments in inverse powers of k (B₁(1/2)=0 and all odd higher Bernoulli polynomials vanish there). Truncating both Taylor and Euler–Maclaurin expansions at arbitrary finite order, with the summed Taylor remainder bounded by a convergent power tail, yields
```
∫_(sk,∞) U^(−p) μ(dU)  ~  k^(−p−2) Σ_{j≥0} c_j k^(−2j).
```
This is an all-orders asymptotic claim, not convergence of the last series.

## What happens when the cutoff moves inside the cell?

Let D=sN=s(k+t), 0≤t<1, and remove the two explicit boundary terms f(D)H'(D+)−f'(D)H(D), where f(U)=U^(−p). The resulting tail is −∫_D^∞f''H, with the right derivative appropriate for the open lower endpoint even at a switch. The omitted portion of the initial cell has leading profile α min(u,1−u)²/n, uniformly including the shifted switch. Hence the boundary-corrected tail is
```
−α p(p+1)s^(1−q) [
    N^(−q)/(12q)
    + N^(−q−1) (t/12 − ∫₀^t min(u,1−u)² du)
    + O(N^(−q−2))
].
```
Indeed, subtract the partial cell contribution from the tangent integral and expand k=N−t. For 0≤t≤1/2 the displayed phase factor is t(1−4t²)/12; reflection negates it on the other half. It is nonzero at all interior phases except the midpoint. The odd-order cancellation at tangent totals is therefore not a general property of the weighted integral; it relies on alignment. Vanishing of the first odd correction at t=1/2 is not a claim that every odd correction vanishes there.
