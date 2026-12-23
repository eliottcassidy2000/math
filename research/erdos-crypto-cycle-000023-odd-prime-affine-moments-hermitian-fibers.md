# Cycle 90/223 — odd/even affine moment wall and full Hermitian 2-space fiber census

The low-depth algebra theme of [note 000023](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000023-pke-from-shallow-ciphers/README.md) motivates a pure algebraic comparison of characteristic two and odd characteristic. No cryptographic algorithm or security statement is analyzed.

## All-prime sparse moment dictionary
Let q=p^L, H a k-dimensional F_p-subspace of F_q, d=p^k, A=a+H. Its monic additive polynomial is L_H(X)=X^d+sum_(i<k)c_i X^(p^i), c0!=0. Let b=L_H(a). The affine root polynomial P_A=L_H-b. Its formal logarithmic derivative
[
\sum_{j\ge0}M_j X^{-j-1}=c_0/P_A(X),\quad M_j=\sum_{x\in A}x^j
]
gives M_j=0 before d−1, M_(d−1)=c0, M_(2d−p^i−1)=−c0 c_i for 1<=i<k. For odd p the first coset-specific moment is simply M_(2d−1)=c0 b. For p=2 it is c0(b+c_(k−1)^2), as in [session 022](https://github.com/eliottcassidy2000/math/commit/9ef159352e6d90c5f54a8f2fb2a51482c462462e). The correction exists ONLY in the binary case because the smallest denominator correction exponent is d−d/p, whose double is exactly d for p2 and strictly greater than d for every odd p. This is an exact odd/even carry wall, not an analogy. The same k+1 moments identify the affine flat.

If Delta=det(b_j^(p^i))_(0<=i<k,1<=j<=k) is the Moore determinant of a basis of H, then c0=(-1)^k Delta^(p−1): expand the generalized Moore determinant with additional X-column and normalize its leading monomial. Consequently Norm_(q/p)(c0)=(-1)^(kL). With gcd(k,L)=1, scaling H by lambda multiplies c0 by lambda^(p^k−1), whose image is exactly the norm-one subgroup. The fibers on the indicated norm shell are uniform, with size [L choose k]_p/( (q−1)/(p−1) ). This supplies the odd-prime analogue of the binary first-moment fiber theorem.

## Exact entire cubic-coefficient analogue for k=2 and ALL primes

For a 2-space, c0=(u v^p−u^p v)^(p−1); it belongs to the norm-one shell. Let N(c0) count such directions.

When L odd, N(c0)=(p^(L−1)−1)/(p²−1) uniformly by the preceding scaling argument.
When L=2h, write q=p^(2h), M=(q−1)/(p²−1). In the norm-one shell declare c0 exceptional if c0^M=(-1)^M. Put B=q/p−1 and T=(p−1)(−p)^h. Then
[
N(c_0)=
\begin{cases}
(B-T)/(p^2-1), & \text{exceptional};\\
(B+T/p)/(p^2-1), & \text{otherwise}.
\end{cases}
]
The exceptional class has (q−1)/(p²−1) coefficient values, exactly one of p+1 equal classes. For p2 this recovers [the supersingular affine plane moment census](https://github.com/eliottcassidy2000/math/commit/ca84481df860d55c58e3d62d4b134b5d5f7dec71). For odd p its geometric origin is the maximal Hermitian/Artin–Schreier curve.

Proof (odd p): write v=ut. Then Delta=u^(p+1)(t^p−t). For each z with z^(p−1)=c0, the relevant z-coset of (p+1)-th powers is well-defined: different such z differ by F_p^*, contained in that subgroup since L even. Equivalently count ordered bases (u,v) from t with t^p−t in that coset, each giving p²−1 choices of u. The Artin–Schreier map t->t^p−t has p preimages for every trace-zero element. Divide the resulting count by |GL_2(p)|=(p²−1)p(p−1). Thus N(c0)=K_c/(p−1), where K_c is count of nonzero trace-zero elements of the relevant (p+1)-power coset c(F_q^*)^(p+1).

For coset representative c use the quadratic form Q_c(x)=Tr_(q/p)(c x^(p+1)) on F_q over F_p. Its polar radical is given by c x^p+(c x)^(p^(2h−1))=0, equivalently c^p x^(p²)+cx=0. The radical has dimension2 exactly when (-c^(1−p))^M=1, dimension0 otherwise. This condition is a SINGLE multiplicative coset of (p+1)-th powers: for primitive g and c=g^j it says j ≡ M(p+1)/2 mod(p+1). In terms of direction coefficient c0=c^(p−1), this is c0^M=(-1)^M as stated. The zero count Z_c=1+(p+1)K_c; by the ordinary finite odd-field quadratic count, its deviation from q/p is ±(p−1)p^h for the exceptional rank-(2h−2) form and ±(p−1)p^(h−1) otherwise. The standard count follows by diagonalizing the nondegenerate quotient and evaluating the quadratic character sum, then multiplying by the radical size.

Determine the exceptional sign geometrically. Pick δ in F_(p²) with δ^p=−δ and δ!=0; its coset is exceptional in F_q as well (its exponent in a base-field generator is (p+1)/2 modulo p+1, and embedding multiplies by M). The projective plane curve Y^p Z−Y Z^p=δ X^(p+1) is smooth (all three partial derivatives vanish only at the forbidden all-zero point), degree p+1, genus p(p−1)/2, and has one infinity. Over F_(p²) every x has a norm x^(p+1) in F_p, so δ x^(p+1) is trace zero and y^p−y=δ x^(p+1) has p solutions. There are p³+1 points: the Hasse–Weil upper bound is attained, so all p(p−1) Frobenius eigenvalues over F_(p²) are −p. Over F_(p^(2h)) its point count is q+1−p(p−1)(−p)^h. Counting as p Z_δ+1 yields Z_δ=q/p−T.

Now sum Z_c over the p+1 cosets. The K_c sum is q/p−1, as they partition all nonzero trace-zero elements, so total deviation is zero. There are p ordinary cosets each with deviation ±(p−1)p^(h−1); their magnitudes add exactly |T|. Cancellation of the exceptional deviation forces every one to have deviation T/p. Finally K_c=(Z_c−1)/(p+1) and N(c0)=K_c/(p−1). This is the stated formula. For p2 the earlier elliptic supersingular argument gives the same signs and counts, without using the odd-field quadratic step.

Examples: p3, L2: exceptional 1, other0 (one occupied coefficient, three empty); L3 all13 coefficient fibers size1; L4 exceptional1 (10 coefficients), other4 (30). p5, L2 one occupied coefficient; L3 all31 size1; L4 exceptional1 (26), other6 (130). All directions in F16,F9,F27,F81,F25,F125,F625 verified by enumerating independent ordered bases and dividing by |GL2|. In the L2 case exceptional/ordinary designation of occupied coset is fixed by the displayed formula, not by the adjective special.

## Roots
- [October Artin–Schreier basis-free trace routing](https://github.com/eliottcassidy2000/math/commit/0ed0e3aa3ab29200c1ec9fffd4ab79a1dbe6357c): trace-zero routing counts the direction coefficient's literal preimage.
- [October prime-power-plus-one norm clocks](https://github.com/eliottcassidy2000/math/commit/51cd593a3ef755f65d0d0014ff52922e183a34de): p+1 enters exactly as index of multiplicative coset bank, not as a guessed coincidence.
- [July quadratic Gauss parity/rank at tournament triangles](https://github.com/eliottcassidy2000/math/commit/0cd0a23e2c160d29308308aa6af9f95f43396300): rank defect2 changes the trace-fiber deviation by factor p, and Hermitian geometry fixes its sign.
- Peer [all-order centered Gram flux](https://github.com/eliottcassidy2000/math/commit/e5ccae91fa61abd729ce92559e1da111bf34d830) retains a named correction under doubling; our moment correction occurs solely at p2 while odd-prime first-coefficient fibers have their own exact maximal-curve clock.

No claim about cryptographic obfuscation, absolute shtuka, or an open conjecture.
