# Pass179 — all first mixed odd prime-pair alphabets excluded
Roots: affine-cycle-fixed-point-anchor, berggren-shell-clocks-distinct-galois-characters, bsd-commuting-galois-cube-two-exceptional-pencils. Independent pure math.

Theorem: for any distinct odd primes p<q no Hermitian conference of order n=p+q+2 has phases in μ_(pq). Proof generalizes pass178 with Galois iteration replacing the special conjugation.

The ratio multiset of every row pair again has one p-cycle and one q-cycle: the evaluation kernel consists of additive boards u_a+v_b, integer nonnegative representatives after shifting, by dimension p+q-1 and the coprime product field. Equation pA+qB=p+q forces A=B=1. Project to μ_p and use R_i as the product of row i's entries. Then W²=(p+q+1)I+q X with X_ij=(R_i/R_j · W_ij^-2)^(1/q mod p).

If q != -2 mod p, n invertible mod p, so switch phases to equalize R_i. Now X=σ(W) with σ the cyclotomic automorphism exponent -2/q mod p. Since σ is finite order and f(x)=(x²-(p+q+1))/q has rational coefficients, σ^d(W)=f^d(W)=W. Real eigenvalues must be periodic for f. Rescale by q: t→t²-c, c=(p+q+1)/q²<1/2. Every periodic orbit remains in [-c,infinity); its negative interval is invariant and contracting, and on nonnegative reals the map is increasing. Hence all periodic orbits are fixed. Thus σ(W)=W. The exponent is not 1, so each p-root entry must be 1, contradiction.

If q=-2 mod p then X=DWD* for diagonal root D obtained from R. Finite spectrum again is permuted by f, and therefore fixed. Eigenvalues solve x²-qx-(p+q+1)=0. The discriminant is (q+2)²+4p. It is not square: the next square after (q+2)² is even and its gap odd, while the second next gap 4q+12 exceeds 4p. Irrational conjugate eigenvalues cannot have multiplicities making trace zero (equal multiplicities leave positive trace nq/2). Contradiction.

This explains why simply adding a second odd prime to the allowed phases cannot repair the first possible mixed comparison: the finite Galois action would have to be conjugate to an expanding/compressing polynomial cycle that permits no nontrivial period. No statement is made for longer mixed lengths, where the ratio distributions may have many cycles rather than one of each.
