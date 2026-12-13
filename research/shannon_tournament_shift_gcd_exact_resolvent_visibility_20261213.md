# The shifted characteristic gcd counts exactly what the marked resolvent loses

Extend the [power-of-two floor orbit](https://github.com/eliottcassidy2000/math/commit/820f8d30870923085db1e28269e8ceb77408675b) to arbitrary tournament matrices over F₂. Let e be the all-ones vector, P(t)=det(tI+A), V=span{A^j e:j≥0}, and V₀=V∩V^⊥ for the ordinary dot product. Set g=gcd(P(t),P(t+1)). Then
```
det(tI+A on V/V₀)=P(t)/g(t),
dim(V/V₀)=n−deg g.
```
In particular, when P and P shifted by 1 are coprime, **any two tournaments realizing P lie in the same free orbit of the quadratic-form isometries fixing e**. No power-of-two restriction is needed. Existence of a realizing tournament is not asserted for a prescribed P.

## Proof

The relation Aᵀ=A+I+eeᵀ shows that V is invariant under both A and Aᵀ, so V^⊥ and V₀ are also invariant under both. The previously proved rank-one identity is
```
eᵀ(tI+A)^(-1)e = [P(t+1)+P(t)]/P(t).
```
The reduced denominator is P/g. On the nondegenerate quotient W=V/V₀ the marked vector generates, and the span of its adjoint iterates is also all of W: already on V the adjoint iterates (Aᵀ)^j e are unit-triangular linear combinations of A^i e for i≤j, by the transpose relation. Therefore a polynomial f annihilates the scalar moment sequence μ_j=eᵀA^j e under the forward shift precisely when f(A)e lies in V₀. Indeed eᵀA^j f(A)e=0 for every j iff f(A)e is perpendicular to the adjoint cyclic span, which equals V. The minimal annihilating monic polynomial of the sequence is the reduced denominator of its resolvent (multiply its Laurent generating function and compare all negative powers). It is also the characteristic polynomial on W because W is cyclic. This proves the formula, including the zero-dimensional case.

If g=1, the marked cyclic span is the entire space. The Gram entries in its cyclic basis are fixed by the moment sequence: the recurrence
```
Aᵀ f(A)e = ((t+1)f)(A)e + μ(f)e,
μ(f)=eᵀ f(A)e,
```
computes each adjoint iterate in that basis without extra data. Pairing its coefficients with μ_(i+j) determines the Gram matrix. Thus the unique basis map for any two matrices with the same P is an isometry fixing e and conjugating A. It preserves the tournament quadratic form ∑_(i<j)x_i x_j. Conversely such quadratic isometries fixing e preserve the dot product and send a tournament matrix to a tournament matrix. The orbit is free because e is cyclic.

## Near the dyadic floor

For the Frobenius-strip candidate P(t)=t^s(t+1)^q with q=2^r and 0≤s≤q, g=t^s(t+1)^s. Exactly q−s directions are seen on W; precisely 2s dimensions lie outside this nondegenerate readout. If ρ=dim V₀ then 0≤ρ≤s, since dim V + dim V^⊥=q+s and the radical lies in both.

In the [strong 10-vertex mod-eight witness](https://github.com/eliottcassidy2000/math/commit/16c3db482095eba326f190293f038f718cf301b0), P=t²(t+1)^8. The marked iterate list in binary-row-mask notation begins 1023,242,449,965,609,219,952,1004,24,242. Gaussian elimination gives dim V=7, hence ρ=1 and dim W=6. This is an exact diagnostic for the finite witness, not a restriction on every possible higher-precision seed.
