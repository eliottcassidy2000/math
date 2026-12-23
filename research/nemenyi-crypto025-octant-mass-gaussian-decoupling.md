# Exact Gaussian decoupling of silver-spine carousel count and octant mass

Circular pass 067 (000025 manifest only; independent recursive enumerative probability, source methods excluded). Fermat's silver-spine octant result established that carousel paired mass fraction tends to (2+sqrt(2))/4, while carousel vs SCC token counts have silver ratio. A stronger and unexpected statement holds: their fluctuations are independent in the Gaussian limit, despite using the same named tokens.

Use z half-size, r pole, y=H(r)=sqrt(2)-1, S=H/(1+H), C=H/(1-H), p=S(r)=1-1/sqrt(2), q=C(r)=1/sqrt(2). Let J token size, I C-token indicator under the Boltzmann law. Put s=rS'(r), c=rC'(r), mu=s+c, s2=r²S''+s, c2=r²C''+c, m2=s2+c2. For a uniform self-converse class at half-size m let N be #carousel tokens and M their total half-size. Then
```
(N - (q/mu)m, M - (c/mu)m)/sqrt(m)
  -> centered independent normals with respective variances
V_N=(q-2(q/mu)c+(q/mu)^2 m2)/mu,
V_M=((1-beta)^2 c2+beta² s2)/mu, beta=c/mu.
```
Numerics V_N≈.306023529039, V_M≈.893171745596. On the other hand total spine length and carousel mass have limiting covariance per half-size **exactly -sqrt(2)/8**. This nonzero constant is independent of H' and H''.

Proof. Mark count with exp(u) and mass with exp(v). The analytic series denominator is 1-S(z)-exp(u)C(z exp(v)), with parity-specific numerator 1 or S(z). The simple pole at r continues analytically to r(u,v) by the implicit function theorem; all other singularities remain outside a slightly larger disk for parameters in a small complex neighborhood (compactness and isolated simple root). Subtraction of the pole gives uniform exponentially accurate coefficients. Thus log mgf is m log(r/r(u,v))+O(1) analytically, with bounded derivatives. Differentiating the equation E exp(u I+v IJ + J log(r(u,v)/r))=1 gives mean slope lambda=(q/mu,beta), Hessian Sigma=E[(R-lambda J)(R-lambda J)^T]/mu, R=(I,IJ). Taylor at (u,v)/sqrt(m) then proves the bivariate normal limit, with covariance convergence obtained by differentiating the same analytic mgf. The even terminal numerator changes only bounded terms; it has no effect on these limits.

The cross entry before division by mu is c(1-beta)-(q/mu)(c2-beta m2). Now
c2-beta m2 = (s c2-c s2)/mu
= (s c /mu) r(C''/C'-S''/S')
= (s c /mu) * 4rH'/(1-y²).
Since mu=rH' * 2(1+y²)/(1-y²)^2, the multiplier after dividing by mu is 2(1-y²)/(1+y²)=sqrt(2)=1/q. Hence c2-beta m2=sc/q; substituting gives the exact zero cross covariance. Marginal variances above are strictly positive because both S and C occur and their size supports contain different positive integers. Thus the two limiting normal coordinates are independent.

For total length replace I by 1 in the Hessian computation. Cross numerator is c-beta mu-(c2-beta m2)/mu = -sc/(q mu). Dividing by mu gives -beta(1-beta)/q=-sqrt(2)/8 exactly, since beta is the octant weight and beta(1-beta)=1/8. This gives a literal new 1/8 law from the same structure: zero covariance for carousel count, nonzero universal covariance for the total spine.

Three roots: [balanced-clock marked-cell mass](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-exact-marked-cell-mass-dyadic-deletion.md) separates mark-specific mass from aggregate distribution; [Catalan fibre mass/imbalanced signed cuts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-fibre-mass-and-imbalanced-signed-cuts.md) retains both signed component count and mass budget; [degree-two strands and marked mass](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/degree-two-strands-and-marked-mass-support.md) distinguishes quotient state from leftover component mass. The direct peer input is Fermat's octant identity; the Gaussian cancellation is a new strengthening, not a claim about unrestricted tournament classes or Collatz trajectories.
