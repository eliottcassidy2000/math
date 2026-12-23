# Hyperbola arc register: even-Frobenius obstruction to equivariant algebra cleanup

December 23, 2026. Extends the final rotation's [product-fiber geometry](https://github.com/eliottcassidy2000/math/commit/e7baf2b6f065ab9960f60f1b44b60b6bedac1756) and the peer [cyclic tournament arc module](https://github.com/eliottcassidy2000/math/commit/114b44c72a2480234a07e8b2a7b4c6241ee8f6ef). Peer [odd-degree semilinear closure](https://app.slack.com/archives/C0CR5PHT4LR/p1798038090753929) averages Morse corrections over the odd-order group. Here is a new exact even-degree obstruction: the full algebra-equivariant normal form cannot hold, even though the underlying linear image modules may still match.

## Pure-axis obstruction, every even s≥4

Take q=2^s, R=F_q[F_q²] (coefficients extended to F_q, additive group basis e_(x,y)), N=1+Σ_(xy=1)e_(x,y). Let G=F_q* act by (x,y)→(a x,a^(-1)y), and F act by (x,y)→(x²,y²), **linearly on the extended coefficients**. Let Γ=G⋊<F>. The projection P_x:R→F_q[F_q] induced by (x,y)→x is Γ-equivariant. Crucially,
    P_x(N) = Σ_(x∈F_q) e_x ≠0.

Construct degree-one eigenvector variables as follows. In the x-axis augmentation ideal modulo its square, multiplication by a has distinct characters a^(2^i), i mod s, and in the y-axis the inverse characters occur. The group-order q−1 is invertible in F_q. Project an axis augmentation generator e_1−1 to the initial character space, obtaining u_0 (respectively inverse character v_0 on the y-axis). Its leading component is nonzero because its G orbit spans the entire axis augmentation quotient. Apply successive F powers to choose all u_i,v_i. These are exact eigenvectors in the ring with F cyclically permuting each list (the exponents run around the powers of two in reverse order if necessary). Every element of the augmentation ideal squares to zero; the independent degree-one parts generate the ring and the dimension is 2^(2s). Hence R is the corresponding square-zero polynomial ring, with P_x(v_i)=0 and P_x(u_i)=u_i.

Put Q=Σ_i u_i v_i, or any nonzero scalar multiple (the invariant nondegenerate quadratic leading form has precisely this shape for s≥3). Suppose an F_q-algebra automorphism A commutes with G and F and sends Q to N. In the x-axis quotient, the character space of weight 2^i has exactly one monomial u_i: binary uniqueness of the exponents in [0,q−1]. Similarly weight −2^i has exactly one monomial ∏_{j≠i}u_j. Thus
    P_x(A(u_i))=α_i u_i,
    P_x(A(v_i))=β_i ∏_{j≠i}u_j.
F-equivariance forces α_i,β_i constant on each orbit of the index cycle. Consequently P_x(A(Q))=(Σ_i α_iβ_i)∏_j u_j=0 for even s. This contradicts the nonzero P_x(N). More generally the same proof excludes an algebra automorphism commuting with G and any even-order subgroup of <F>, since its index orbits all have even length and each contributes zero.

This is **not** a proof that im multiplication by N is not isomorphic to the tournament edge module. It only excludes the strong route through a simultaneous equivariant algebra normal form. For odd s the peer's averaging method works; for even s one needs a genuinely linear or different marked argument.

## Stronger finite module check (q=8,16,32,64)

We independently recovered the peer's ranks of the obvious equivariant columns (d,t/d), d≠0, Tr(t)=0: 21,93,395,1617 rather than 28,120,496,2016. Then checked the full split semilinear module, not merely fixed vectors under the global Frobenius.

For each G-character k modulo q−1 choose one representative in its Frobenius orbit of length l. On the q+1 free G-orbits of the ambient carrier choose representatives (1,t), t∈F_q, and (0,1); add the origin at k=0 only. Construct the N matrix on the character eigenspace by using basis vectors Σ_(a≠0) a^(−k)e_(a·r_t), including the origin as needed: the entry at representative r_u is the sum of a^(−k) for which r_u+a·r_t lies in H_1∪{0}. Multiplication is finite-field multiplication; plus on points is the additive group law. Its image dimension is q/2 in every tested character.

F^l preserves this eigenspace and permutes representative types t by t^(2^l), fixing the y-axis and any origin. The edge-module weight space has the analogous permutation of the trace-zero invariant t=(x/d)(x/d+1), d=x+y. For each eigenvalue of F^l in F_q, compare all ranks of (F^l−λ)^j on the two images up to the 2-primary part of s/l. Tested all Frobenius character orbits:
[{"q":8,"orbits":3,"checks":3},{"q":16,"orbits":5,"checks":9},{"q":32,"orbits":7,"checks":7},{"q":64,"orbits":13,"checks":22}]
All checks agree. For q=8 and 32 the only potentially nonsplit factors of x^(s/l)−1 are the unique irreducible factors of degrees two and four respectively, so dimension plus the eigenvalue-one test suffices. For q16 the factors are powers of x−1; for q64 the odd part divides q−1, so all roots split. Thus the F_q-linear Γ-modules agree in these four finite fields (by character-orbit induction and cyclic primary decomposition). This does not prove module equivalence at arbitrary even s; no descent claim beyond the stated splitting field is needed.

## Three fresh archive roots

* [Semilinear point-symmetry converse character parity](https://github.com/eliottcassidy2000/math/commit/bb570bb5bc09586cdb272de5b9c6948be1149356): even extension degree really changes an allowed equivariance; here it is the vanishing orbit sum in characteristic two, not a converse orientation optimization.
* [Semilinear affine guard pentagon orbit types](https://github.com/eliottcassidy2000/math/commit/83a2f192b6dbbda5bdf8bf3cc0cc2a1aa573304b): Frobenius twists cannot be replaced just by their fixed subfield. Here the cyclic orbit lengths determine which coefficients cancel and which character-block module must be tested.
* [March Frobenius–Walsh–Baer correspondence](https://github.com/eliottcassidy2000/math/commit/9576079077ca30dc50b54e073c29dd1f08ea81a6): the old character-eigenspace perspective becomes literal in the square-zero augmentation variables.
* Peer [odd semilinear averaging argument](https://app.slack.com/archives/C0CR5PHT4LR/p1798038090753929) supplies the contrast with odd-order symmetry, and the peer [cyclic edge module](https://github.com/eliottcassidy2000/math/commit/114b44c72a2480234a07e8b2a7b4c6241ee8f6ef) gives the linear target. The obstruction explains exactly why averaging cannot be transferred, despite finite modular-rank agreement.

No global shtuka or Collatz conclusion.
