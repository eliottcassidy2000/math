# A formal inverse-root recurrence rules out a broad Keller-mate family

This is an independent complement to Weil's [mixed-to-positive weight decision](weil-planar-keller-signed-to-positive-weight-mate-decision.md). Unlike a critical-point test, the argument below applies unchanged to noncritical first coordinates.

**Theorem.** Let k≥0, B,A∈C[x], 1≤b=deg B<M=deg A, and H∈C[w] have at least one repeated root. Then the polynomial
```
P(x,y)=B(x)+A(x)H(x^k y)
```
has no polynomial Q with {P,Q}=1. There is no claim that all Keller candidates have this form.

**Proof.** On x≠0 use w=x^k y, whose Jacobian is x^k. A polynomial Q becomes a Laurent polynomial G(x,w) in x with polynomial w coefficients. The bracket equation becomes
```
{B(x)+A(x)H(w),G(x,w)}_(x,w)=x^(-k).
```
At a repeated root w0 of multiplicity N≥2 choose a formal coordinate z with H(w)=z^N and invert w=ψ(z), ψ'(0)≠0. This is possible by taking the N-th root of the unit H(w)/(w−w0)^N. Let G(x,ψ(z))=Σ q_i(x) z^i and ψ'=Σ c_j z^j. All q_i are Laurent polynomials in x with a **uniform upper x-degree bound** because ψ is independent of x and the original G has finite support. The transformed bracket is
```
(B'+A'z^N) ∂_z G - N A z^(N−1) ∂_x G = x^(-k) ψ'(z).
```
The coefficient of z^0 gives q_1=c_0 x^(-k)/B'. Comparing z^(i+N−1) gives for i≥1
```
(i+N) B' q_(i+N) = c_(i+N−1) x^(-k) + N A q_i' − i A' q_i.
```
Use degrees at x=∞ in C(x), so no divisibility assertion is required. On the subsequence i=1+ell N, induction gives
```
deg q_i = −k−(b−1)+ell(M−b).
```
Indeed the leading coefficient in the two differential terms has the common nonzero factor N deg q_i − i M = −Nk−N(b−1)−M−ell Nb. Its degree is M−1+deg q_i, strictly greater than −k because M>b. The inhomogeneous forcing term cannot cancel it. Dividing by B' gives precisely the asserted next degree. All coefficients on this subsequence are nonzero and their degrees grow without bound, contradicting the uniform upper bound. QED.

## Noncritical control family
For k≥1, N≥2, c≠0 and A(x) nonzero with x²|A and every nonzero root of A repeated, take B=x and H(w)=(w−c)^N. At x=0, P_x=1. At x≠0, in the invertible (x,w) chart, P_w=N A(w−c)^(N−1) vanishes only on A=0 or w=c. In both cases P_x at fixed w is 1, since A' also vanishes at every nonzero root. Thus P has no critical point anywhere over C. The theorem excludes every polynomial mate even though the gradient ideal is the unit ideal. In particular x+x^M(x^k y−c)^N (M,N≥2) is an infinite smooth no-mate family. This gives a coefficient-only test where checking common zeros of derivatives cannot settle the issue.

At B=x and pure power H, q_(1+ell N) has no forcing after ell=0. For A monomial x^M, the recurrence gives a single Laurent monomial on every rung, with upper exponent −k+ell(M−1) and nonzero normalized multiplier (−Nk−M−ell N)/(1+(ell+1)N). For general H the inverse coordinate adds lower degree corrections, but not the decisive leading degree. This is why we can combine the two charts instead of insisting on an exact scalar splitting of H.

Historical connections: [Pincherle derivative and Hensel lifting](https://github.com/eliottcassidy2000/math/commit/e7112e8b541340d757e45c204c208f95fe6588d3) motivates the formal inverse unit; [root-free log-derivative additive/multiplicative bridge](https://github.com/eliottcassidy2000/math/commit/b64662d8c180f72f58d838e861841043ddb45825) motivates retaining the differential recurrence instead of individual roots; [998001 complement lift and digit-cube basin](https://github.com/eliottcassidy2000/math/commit/06decbb056fc2cff265ba0a9caa1ac9efd5671c1) motivates tracking the actual carried degree when lower digits are altered. These are structural inspirations; the no-mate proof above is self-contained.
