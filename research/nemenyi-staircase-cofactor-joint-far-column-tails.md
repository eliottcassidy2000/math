# Sharp joint far-column tails for the staircase cofactor measure

For a fixed bank A of r distinct active even offsets, normalize the absolute (2r−1)-point reciprocal cofactor weights to mass one. By the [cofactor mass identity](https://github.com/eliottcassidy2000/abstract-structures/blob/3e3d59f3d04bcb5b036ac9b749227c40e714ee5e/abstract-concepts/staircase-reciprocal-cofactor-total-mass.md) the resulting random set J has r−1 odd sites. Write N_R=|{j in J: |j|>R}|. Then for every 1≤s≤r−1, with A fixed,

    Pr(N_R ≥ s) ~ C^s det(G_s) det(H_s) R^(−s(s+2)),
    C = 4/π²,
    G_s(i,k) = Σ_a (a^i−mean_A(a^i))(a^k−mean_A(a^k)),
    H_s(i,k) = 1[i+k even]/(i+k+1),  1≤i,k≤s.

Both determinants are positive. Thus the successive far-column exponents are **3, 8, 15, 24, …**, not 3, 6, 9, 12. For fixed active 0,2,4 the two-separator tail is (256 C²/45)R^−8, whereas the one-separator tail is (8 C/3)R^−3. This is a law for the normalized cofactor weights, not the probability of choosing a far query in an optimal feedback strategy.

## Proof

Let P project off the constant vector in R^A, and let v_j=√C P((a−j)^(-1))_{a in A}. The normalized cofactor measure is the squared-minor law of a matrix with orthonormal rows on 1^perp, with columns v_j. Define T_R=Σ_{|j|>R} v_j v_jᵀ there. Weight the far columns by 1+z in Cauchy–Binet to obtain E[(1+z)^N_R]=det(I+zT_R). In particular E[binom(N_R,s)]=e_s(T_R), the sum of its order-s principal minors, equal to the sum of ||v_j1 ∧ … ∧ v_js||² over distinct unordered far columns. Finite truncation and the convergence of the Gram matrix justify both identities.

Put u_i=P(a^i)_{a in A} for i≥1. For |j|>R>2 max_a |a|,

    v_j = −√C Σ_{i≥1} u_i j^(−i−1).

The term i=0 vanishes. In the wedge, only distinct i survive. The smallest possible sum of exponents uses exactly i=1,…,s. Set j_t=R x_t. Uniformly for |x_t|>1 the leading term is

    (−√C)^s R^(−s(s+3)/2) (u_1 ∧ … ∧ u_s)
       det[(x_t)^(-i−1)]_(i,t=1..s).

The remainder in norm is O_A(R^(−s(s+3)/2−1) prod_t|x_t|^−2): apply multilinearity to the absolutely convergent geometric series; every other distinct index set increases the sum of powers by at least one. This bound also controls the difference of the squared expression from its leading squared term by O_A(R^(−s(s+3)−1) prod_t |x_t|^−4. Summing the error over the s odd columns costs O(R^s).

For the leading squared term one can sum directly by Cauchy–Binet. After extracting R^s, the resulting moment matrix has entries

    (1/R) Σ_{j odd, |j|>R} (j/R)^(-i−k−2) → (1/2) ∫_{|x|>1} x^(-i−k−2) dx = H_s(i,k).

Repeated indices contribute zero to the squared determinant, and Cauchy–Binet counts each unordered set once. The wedge norm squared is det G_s. This gives e_s(T_R) asymptotic to the claimed expression. For s<r−1, the difference between e_s(T_R) and Pr(N_R≥s) is O_r(e_{s+1}(T_R)), strictly lower order by the same argument. For s=r−1 they agree exactly. H_s is the Gram matrix of independent reciprocal powers on the exterior domain. G_s is positive definite because no polynomial of degree at most s with zero constant coefficient can be constant on r>s distinct active nodes except the zero polynomial.

## Mechanism and a concrete check

The same named-distance Vandermonde that appears in the [finite five-read witness](https://github.com/eliottcassidy2000/math/blob/af1d19da524f47fe08e5f94a121e67e3c67623b3/research/gauss-staircase-five-read-quintic-feedback.md) appears in the constant: a Schur complement in the Gram matrix of 1,a,…,a^s gives

    det G_s = (1/r) Σ_{I⊂A, |I|=s+1} prod_{a<b in I}(b−a)^2.

For three consecutive active sites translate to −2,0,2. The centered first and second power vectors are orthogonal with squared norms 8 and 32/3. H_2 is diagonal with entries 1/3 and 1/5, yielding 256 C²/45. Summing the 2×2 far-column Gram matrix numerically gives scaled two-hit masses 0.93765 at R=32, 0.93448 at R=256, against the limit 0.93443. The single far column loses its common leading term; simultaneous far columns also lose each shared lower moment by alternation. Neither cancellation requires a finite-strip optimizer, a prime model, nor an independence assumption.

## Where the far columns go: an active-bank-independent law

The proof permits bounded test functions on the scaled far tuples by retaining the leading determinant in the Riemann sum. Conditional on N_R≥s, N_R=s with probability tending to one. In a uniformly random ordering of those s columns, let y_t=R/j_t. Their limiting joint density on [−1,1]^s is proportional to

    prod_t y_t² · prod_{v<w}(y_v−y_w)².

Indeed det[(j_t/R)^(-i−1)] factors as prod_t y_t² times the ordinary Vandermonde; the reciprocal Jacobian contributes prod_t |y_t|^(-2) after squaring. The active-bank factor cancels in normalization. The dominated error estimate above passes to the exterior integral, and the contribution of more than s columns is negligible. The same law follows by inserting separate weights in the positive and negative far-column Gram sums.

In particular if M counts the positive far columns, its limiting probability generating function is

    det(H_- + z H_+) / det(H_- + H_+),
    (H_+)_(i,k) = 1/[2(i+k+1)],
    (H_-)_(i,k) = (−1)^(i+k)/[2(i+k+1)].

This follows from the squared Vandermonde density by expanding the Gram determinant, or directly from the weighted far-column sum. For s=2 the polynomial is (1+62z+z²)/64. **Two far columns land on opposite sides with limiting probability 31/32**, not 1/2; same-side placements have probability 1/32. This holds for every fixed active bank with at least three distinct sites. In the finite adaptive score, this does not prohibit selecting two close same-side columns; it describes the normalized weights when both columns are far.
