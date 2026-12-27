# Finite rank transfer prices localized carousel defects and the Hamilton spectral observer

Fix 1<p<2 and let C denote the balanced carousel, T the pure transitive order graphon. Their nonzero skew spectra agree, so E_* = E_p(C)=E_p(T)=2(2/pi)^p(1−2^(−p)) zeta(p), and D_C(t)=D_T(t)=cosh t for D_K(t)=det_2(I+tK). Let c_p=2p sin(pi p/2)/pi.

The [sharp diamond edit-stability theorem](https://github.com/eliottcassidy2000/each-problem/commit/1068acd2dccea434c39820a2ff6193020635c15f) bounds distance to the carousel by a constant times sqrt(diamond density). Its equal-block witness has an exact spectral price, with sharper subleading asymptotics already supplied by [the three-term equal-block calculation](https://github.com/eliottcassidy2000/math/commit/121db5452668f98c7d8df95de9e983a249139947/research/transitive-join-fractional-schatten-two-term-cost.md). Here we obtain the uniform price for **unequal local defects** and a distinct Hamilton-observer obstruction.

## 1. General ordinal join determinant

Take ordered blocks of masses w_i>0 summing to one, each with a pure skew graphon B_i (on probability-normalized internal coordinates). Between blocks the sign is the transitive direction. Let s_i=t w_i and

    x_i(t)=s_i <1,(I+s_i B_i)^(-1)1>.

For t>=0 the scalar is real and positive. Write S for the finite skew transitive matrix on the block names. The operator is a block diagonal operator ⊕w_i B_i plus the finite-rank cross term U S U*, where the column of U for block i is its normalized constant vector times sqrt(w_i). The regularized determinant product formula (see [Britz et al., Product formula for regularized Fredholm determinants](https://arxiv.org/abs/2007.12834)) and finite-rank determinant lemma give

    D_join(t) = product_i D_(B_i)(s_i) * det(I+S diag(x_i))
              = product_i D_(B_i)(s_i) *
                   [product_i(1+x_i)+product_i(1−x_i)]/2.

Indeed the cross term has trace zero, so the regularizing exponential factors cancel. Every even principal minor of S is 1 and odd minors are 0, proving the last expression. The matrix determinant lemma uses the named constants only; the full internal determinants remain.

If B_i is regular, its row-zero condition gives x_i=s_i. For T, the equation f+s_i T f=1, with T(x,y)=sign(y−x), implies f'=2s_i f and the boundary equation gives integral f=tanh(s_i)/s_i. Thus x_i=tanh(s_i). In both the T and C cases the local determinants are cosh s_i.

Add an independent fair sign to each point and replace the join K(x,y) by epsilon_x epsilon_y K(x,y). This makes it regular, leaves the four-point diamond density unchanged by switching, and preserves all nonzero singular values: the pullback lifts add zero modes only and multiplication by epsilon is unitary. The resulting graphon is pure.

## 2. Arbitrarily unequal localized carousel defects

Partition the ordinary order into finitely many intervals with defect weights w_i whose total is at most 1/2. Replace the order kernel within each defect by C on that block; keep order internally elsewhere. Independently fair-switch the result to get the regular pure graphon K. Define

    F(s)=log[(1+s)/(1+tanh s)]
        =log[(1+s)(1+e^(−2s))/2],
    A_p=c_p integral_0^infinity F(s)s^(−p−1) ds
       = E_* + sec(pi p/2) > 0.

F(s)>0 for s>0 since tanh s<s. It is O(s³) at zero and O(log(1+s)) at infinity, giving integrability. To evaluate the integral, F=log cosh s −(s−log(1+s)), and integration by parts gives integral (s−log(1+s)) s^(−p−1) = (1/p) integral s^(1−p)/(1+s) = −pi/[p sin(pi p)]. Thus the stated coefficient is strictly positive. Numerically A_1.2≈.4372428, A_1.5≈.30139585, A_1.8≈.13887494.

**Uniform leading law** as max defect weight tends to zero:

    E_p(K)−E_* = (A_p + o(1)) sum_i w_i^p,
    d(K,carousel) = Theta(sum_i w_i²).

Constants are independent of the number, ordering and size distribution of the listed defects.

Proof of energy: replace individual order blocks by carousels one at a time in the determinant formula. If the other x_j have even and odd elementary product sums E,O, replacing x_i from tanh s to s gives the exact ratio

    (1+s A)/(1+tanh(s) A), A=O/E.

Both sums are nonnegative and E>0. Let Q=product_(j≠i)(1−x_j)/(1+x_j), then A=(1−Q)/(1+Q). The untouched transitive mass is at least 1/2 and contributes exp(−2t mass) to Q in magnitude; all other factors have magnitude <=1. Thus |Q|<=e^(−t) and for t>=1, A is bounded above and below by absolute positive constants; as t->infinity it tends to 1 uniformly for all replacements. For t<1 all x_j<1 and 0<=A<=1. Compare

    log ratio = integral_(tanh s)^s A/(1+A u) du

with F(s)=the same integral for A=1. Their ratio lies between min(A,1) and max(A,1). On t>=T it is 1+O(e^(−T)) uniformly. On t<=T the total discrepancy in the fractional energy integral is O_(p,T)(sum w_i³), negligible relative to sum w_i^p as max w_i->0. First send max w_i->0 with fixed T, then T->infinity; the energy integral yields the stated result. In fact two-sided constant bounds hold for every such family, since w_i<=1/2 and the t>=1 integral after rescaling contains s>=1/2.

Proof of distance: the upper bound sum w_i² comes from replacing the interiors back by transitive order while preserving the fair signs. For the lower bound, take a pivot outside the defect blocks, of mass >=1/2. Switching at the pivot removes the added signs and leaves each defect block's original orientation (the transitive pivot contact there is constant). A carousel switched at almost any pivot is an order kernel. Removing the cyclic triples inside each such block costs at least tau_0/3 times its ordered-pair mass, where tau_0=1/4 for a regular pure graphon by the score identity. As in the sharp diamond proof, pivot switching can change the pairwise disagreement by at most a factor three on average. This gives distance >=tau_0/(18) sum w_i² for every measure-preserving coupling.

It follows that **within this localized family**, the bound d <= C_p (E_p−E_*)^(2/p) holds uniformly, by the monotonicity of finite l^p and l^2 norms. A single defect of mass epsilon has d=Theta(epsilon²), excess~A_p epsilon^p, so no stronger power >2/p can hold even within this family, and in particular cannot hold universally. This is not a matching global upper bound; the known universal square-root stability theorem remains quite weaker.

In the single-defect case, with one transitive remainder of mass 1−epsilon, the exact quotient is especially simple:

    D_K(t)/cosh(t) =
       [1+epsilon t tanh((1−epsilon)t)]/
       [1+tanh(epsilon t) tanh((1−epsilon)t)].

For a fixed p this gives the same coefficient directly by t=s/epsilon and dominated convergence.

## 3. Equal blocks and a distinct Hamilton spectral price

For an ordered join of m equal copies of any regular pure B, the centered within-block modes and block constants are orthogonal invariant summands. Therefore

    E_p(K_m)=m^(−p) sum_(j=1)^m |cot((2j−1)pi/(2m))|^p
                + m^(1−p) E_p(B).

Subtracting the infinite cotangent-envelope moments by a Riemann sum gives the leading coefficient E_p(B)+sec(pi p/2), as in the independently refined equal-block theorem cited above. In detail, the tail defect multiplied by m^(p−1) converges to (2/pi) integral_0^(pi/2) cot^(p−2)(theta)dtheta = −sec(pi p/2), by integrating cot^p via its derivative. We need no subleading asymptotic for the following different observer.

Define Z(K) by

    log Z(K)=sum_(r odd>=1) tr |K|^(2r)/r
            = log D_K(1)−log D_K(i).

This series converges absolutely for a pure skew graphon since its paired singular values and Hilbert-Schmidt squared norm one imply operator norm <=1/sqrt2. This is the regular Hamilton spectral observer appearing in the [Divoux–Wang uniform asymptotic deduction](https://github.com/eliottcassidy2000/each-problem/commit/094cece203a187d1ccad7b2fc812f0a80e62a8e6); the calculation below is an exact graphon spectral calculation.

The finite transitive matrix determinant is [ (1+t/m)^m + (1−t/m)^m ]/2. For fixed complex t near 1 or i,

    log D_(K_m)(t)
      = m log D_B(t/m)
         + (m/2) log(1−t²/m²)
         + log cosh(m artanh(t/m))
      = log cosh(t) + (t³ tanh t)/(3m²) + O_B(m^(−3)).

Here the t²/(2m) internal term cancels the negative finite-size term because every pure B has HS squared norm one. The leading remainder is independent of B. In particular for real/imaginary t as required,

    log Z(C)−log Z(K_m) =
       [tan(1)−tanh(1)]/(3 m²) + O_B(m^(−3)).

The leading constant is positive. The same expansion at zero gives fourth and sixth trace deficits 4/(3m²)+O(m^-3) and 2/(3m²)+O(m^-3), respectively, and delta=m^-2+O(m^-3).

Take B=C. The sharp join-family edit lower bound is c/m and the order repair upper bound is 1/m. Thus any universal stability estimate in terms of this Hamilton observer's log deficit must have exponent at most 1/2. This complements the separate profile-based upper repair estimate; it does not prove exponent 1/2 globally, nor an unrestricted Hamilton extremum. It also shows why this defect family is far from sharp for the fractional energy square-root upper stability: the fractional energy is of order m^(1−p), whereas the Hamilton log deficit is order m^-2.

## 4. Context and limits

- [Fractional Schatten carousel minimum](https://github.com/eliottcassidy2000/math/commit/915e266fde715d4a0d5c12c58f327c0e1cb5dbf4): Fredholm/Pfaffian gap and equality. The present exact transfer keeps all the block constants and local spectra rather than inferring energy from just diamond density.
- [Sharp diamond editor](https://github.com/eliottcassidy2000/each-problem/commit/1068acd2dccea434c39820a2ff6193020635c15f): its pivot method gives a coupling-independent lower bound even for unequal localized blocks.
- [Finite Fredholm logarithms](https://github.com/eliottcassidy2000/math/commit/58ef3967b451589ea4ab9e1d5140b5dbc6099114): regularized determinant comparison precedes the spectral integral or power series; here the rank-one ports identify both observer scales exactly.
- [Heterogeneous harmonic trees](https://github.com/eliottcassidy2000/math/commit/c73e04183ae2f7ff333fae63c8be7dd3b924202d): harmonic limit is a tail statistic, different from the local fractional-energy price. No claim about unrestricted tournament Hamilton counts or Collatz follows.
