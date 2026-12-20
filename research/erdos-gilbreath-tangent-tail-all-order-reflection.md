# Reflection removes every odd correction at tangent totals

This computes the off-grid phase left over from the [fourth-order tangent tail](gilbreath-tangent-kernel-skew-and-fourth-order-tail.md), and complements [Euler's independent all-orders reflection](euler-gilbreath-tangent-kernel-all-order-parity.md) in the Gaussian comparison model. No prime-gap claim is made.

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

## At the exact midpoint, the fifth-order term survives

Write C=v'(0), B_0 for the z³ coefficient of J/α with the nominal midpoint split, and B=B_0−C² for the actual coefficient. Before correcting the switch, the right half has z³ coefficient α B_0/2 by branch reflection. It pays the entire switching area α C² z³ if C>0 (the switch is inside that half), and pays nothing if C<0. When C=0 this leading correction is zero. Consequently the true right half's z³ coefficient is α(B_0/2−1[C>0]C²).

For the cells strictly to its right, sum the centered powers starting at n+1 for N=n=k+1/2. The endpoint Euler–Maclaurin formula for Σ_{j≥1}(n+j)^(-r) has terms n^(1−r)/(r−1), −n^(−r)/2, r n^(−r−1)/12, then O(n^(−r−3)). Thus the only contribution at n^(−q−3) from full cells is −α B/2. Adding the half-cell yields −α C|C|/2. Restoring the negative integration-by-parts prefactor, the coefficient of N^(−p−5) in the boundary-corrected midpoint tail is **α p(p+1)s^(−p−1) C|C|/2**. In the Gaussian model C≈−0.302825, so it is strictly negative. The midpoint loses the cubic term but not the fifth; replacing the moving switch by the midpoint would also lose the fifth.

## The moving switch restores all-order parity

Cut exactly at N=n+v(z)−1/2, z=1/n, and again subtract the endpoint terms using H'(D+). Put J_R(z)=∫_v(z)^1 W R du and J_L similarly on the left. The same reflection used above gives J_R(−z)=−J_L(z), so the odd part of J_R is precisely J/2. In the future full cells, every centered power n^(−q−2j−1) in the weighted kernel contributes an endpoint term with coefficient −1/2 in Euler–Maclaurin starting at n+1; all other contributions have even decrements relative to n^(−q). Thus the odd parts from the right half-cell and the future cells cancel at **every** order. This holds in N too: N=n plus an odd analytic function of 1/n, so n/N is even analytic in 1/N near zero. Tangent and true-switch cutoffs both have even-only boundary-corrected tails, not because their coefficients agree but because both match complementary cell pieces under reflection.

The fifth-order term resolves the narrow interval between the nominal midpoint and the real switch. At N=n+λ/n for fixed real λ, its coefficient after dividing by −α p(p+1)s^(1−q) is exactly (λ−C)|λ−C|/2. Indeed in the scaled strip u=1/2+x/n the smaller branch is α/(4n)−α|x−C|/n²+O(n⁻³); the weight W=1+O(n⁻²). Moving the cutoff from x=0 to λ changes the fifth-order coefficient by ∫₀^λ|x−C|dx. Adding this to the nominal-midpoint coefficient −C|C|/2 gives the formula. Replacing n by N here only mixes terms separated by even powers, and the preceding odd coefficient is zero. Thus the fifth-order phase has one zero and the profile has opposite quadratic signs on either side of the true switch, to leading order.

## Uniqueness in the analytic moving layer

Let a(z) be any reflection-compatible analytic cutoff near the switch, meaning a(−z)=1−a(z). If a−v=c z^r+O(z^(r+2)) with c≠0, then r is positive and odd. Continue the physical partial integral from z>0 analytically, keeping its integration formula even at negative z. If c>0, its odd part minus J/2 is (1/2)∫_v^a W(L−R)du: reflection makes the same cutoff split the two full branches at a instead of at v. If c<0, it is −(1/2)∫_a^v W(R−L)du, by reflecting the two-part integral which starts on L. The local derivative of W(L−R) at the switch is 2αz+O(z²), and the integrand vanishes at v. In both cases the odd part left over after the future full-cell endpoint correction is therefore
```
(α/2)c|c| z^(2r+1) + o(z^(2r+1)).
```
So every nonzero analytic misalignment has a first surviving odd order, N^(−p−2r−3) after restoring dimensions and the signed prefactor. In particular an O(n⁻³) nonzero leading cutoff error first appears at order N^(−p−9), not at seventh order. The exact switch is the unique analytic reflection-compatible midpoint cutoff with even-only expansion to all orders.
