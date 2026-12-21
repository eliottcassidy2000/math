# Halving the even cycles: an exact odd–even comparison

This starts from the [archived halves, evens and odds fold](https://github.com/eliottcassidy2000/math/blob/5da4cc3a7bd465232cb4996ccaf4b751e2d5767b/05-knowledge/results/half_trace_moore_full_dyadic_envelopes_20261209/README.md) and the [projective primary-law two-cycle split](https://github.com/eliottcassidy2000/math/blob/b8bb742fefe8d9b9a9207261f4f866fe2fbcb214/research/projective-uniform-cycle-law-tournament-burnside-correction.md). The address fold $(x,y)\mapsto((x+y)/2,(x-y)/2)$ preserves a norm after a factor of two, but the two output numerators have a *shared parity*, not two independent choices. In the primary law the corresponding mark is that the odd-only and halved even-only sectors share one normalization; splitting the two sectors loses a signed correction unless it is retained explicitly.

For ordinary permutations on $2n$ letters, the probabilities of **all cycle lengths odd** and **all cycle lengths even** are exactly the same, $\binom{2n}{n}/4^n$. For the first, take the even part of $(1+z)(1-z^2)^{-1/2}$; for the second, halve the actual even lengths, retaining the factor $1/2$ in each cycle weight $1/(2r)$. Thus the equality is an exact counting identity, not an identification of the two families or of their events.

**In the finite-field projective primary law, at every half-degree $2n>0$ the all-odd event is strictly more likely than the all-even event.** In fact, uniformly in $n\ge1$, their difference is
\[
\frac{1}{q}\frac{\binom{2n-2}{n-1}}{4^{n-1}}+O(q^{-2}).
\]
Here $q$ is the field parameter of the cited symplectic self-adjoint model (matrix dimension $4n$). The statement involves primary factor degrees, not parities of point labels or Moore existence.

## One layer: the two legs have reciprocal correction

Let $U(z)$ be the normalized monic-polynomial series with only odd-degree factors, $V(z)$ the analogous even-degree series, and $w=z^2$. The full series is $U(z)V(z)=(1-z)^{-1}$ and $V(z)=V(-z)$. Hence $U(z)/U(-z)=(1+z)/(1-z)$. Therefore $U(z)=(1+z)A(w)$, so $A$ is precisely the odd-only series read at even total degree. Write $V(z)=E(w)$, the even-factor series with all degrees halved.

As in the odd-sector recurrence, $U(z)U(-z)=U(w/q)$: the odd-degree Euler factors pair at opposite signs. Consequently
\[
 A(w)E(w)=\frac1{1-w},\qquad
 \frac{A(w)}{E(w)}=U(w/q).
\]
Equivalently the two legs have the common permutation factor $(1-w)^{-1/2}$ and opposite half-powers of $U(w/q)$. The cross product is unchanged even at finite $q$. In the sum/difference frame $s=(A+E)/2$, $d=(A-E)/2$, this reads $s^2=d^2+(1-w)^{-1}$, a literal formal Pythagorean identity with third leg $(1-w)^{-1/2}$. Positivity of coefficients is an additional property here, not a consequence of the Pythagorean equation by itself.

## All layers: distinguish the common scale from the parity carry

Put $u=q^{-2}$. The primary-layer formula gives odd-only series $\prod_{j\ge0}U(u^j z)$ and even-only series $\prod_{j\ge0}V(u^j z)$. Let
\[
 A_\infty(w)=\prod_{j\ge0}A(u^{2j}w),\quad
 E_\infty(w)=\prod_{j\ge0}E(u^{2j}w),\quad
 D(w)=\sum_{r\ge0} e_{2r}(1,u,u^2,\ldots)w^r,
\]
where $e_{2r}$ is the elementary symmetric function. The even-total part of the odd-only series is $A_\infty D$. Indeed, selecting the $z$ leg in an even number of individual layers adds a carry that no single layer's even-total read sees. The even-only series at halved index is simply $E_\infty$.

Their exact quotient is
\[
 \frac{A_\infty(w)D(w)}{E_\infty(w)}
   =D(w)\prod_{j\ge0}U(u^{2j}w/q).
\]
Every power-series coefficient on the right is nonnegative; its constant is 1 and its linear coefficient is positive. The coefficients of $E_\infty$ are positive in every degree (degree-two irreducibles already suffice). Thus '$>$' is strict at every even degree other than zero. Division by the same positive normalization coefficient $C_{2n}$ preserves this strict inequality. At $n=1$, the difference is exactly $1/q+1/q^2-1/q^3$, so at $q=3$ the probabilities are $19/27$ and $8/27$.

For the uniform first-order statement, the cited two-cycle split contributes $+O_{2n-2}/(2q)$ to the odd gate and $-O_{2n-2}/(2q)$ to the even gate, where $O_{2n-2}$ is the common permutation probability at that degree. Adding two fixed points survives only the odd gate. Adding one two-cycle survives only the even gate. Its signed contribution therefore doubles when taking the difference. The total-variation error for the cycle law is uniform and these gates are bounded.

The even-only sector is a comparison control, not an additional tournament Burnside term: positive even cycle lengths still kill the possibility of a fixed tournament. The two legs quantify what that odd-cycle gate rejects before applying any unbounded free-arc weights.
