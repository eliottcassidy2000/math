# Pass178 — first mixed odd phase alphabet: ternary times a prime
Roots: cyclotomic-fiber-sum-fixed-gluing, cyclotomic-norm-versus-prime-field-switch, deleted-tensor-cell-and-projected-curvature. Independent mathematics; continuation of pass177.

Theorem. No Hermitian conference matrix of order n=q+5 exists with offdiagonal phases in μ_(3q), for any prime q>=5. This excludes the first length n-2=3+q where two different odd-prime vanishing cycles could coexist.

Proof. For any orthogonal pair of rows the (3q)-root phase-ratio multiset sums to zero. Its multiplicity board indexed by F3×Fq is of form C_ab=u_a+v_b: the rational kernel of the root evaluation is precisely row-constant plus column-constant boards, by dimension 3q-φ(3q)=q+2. The integer representatives can be shifted so u,v nonnegative (choose min u=0); hence the length is 3 times a nonnegative integer plus q times a nonnegative integer. At length 3+q the only solution is one of each. Every pair thus has one 3-cycle and one q-cycle.

Project all phases to μ3 via the CRT component, writing W for this Hermitian zero-diagonal matrix. A row pair has sum q x_ij for a cube root x_ij marking the q-cycle's ternary phase, and ratio-product x_ij^q. Define R_i=product of all offdiagonal W_ij; the ratio-product excluding i,j is R_i/R_j · W_ij^(-2). Thus
W²=(q+4)I+q X,
X_ij=(R_i/R_j · W_ij^(-2))^(1/q mod 3), X_ii=0.

Case q≡2 mod3. Since n≡1 mod3, conjugating by diagonal cube roots can make all row products equal: R'_i=g_i^n R_i / product g. Then X=conjugate(W), since -2/q≡2 mod3. W commutes with conjugate(W); simultaneously diagonalize the two Hermitian matrices. Their paired real eigenvalues x,y satisfy x²=q+4+qy, y²=q+4+qx. Either x=y or x+y=-q. Latter would require x²+q x+q²-q-4=0 with negative discriminant -3q²+4q+16, impossible. Thus W=conjugate(W), every offdiagonal must be the only real cube root 1, which violates W²=(q+4)I+q W (J-I has offdiagonal square n-2=q+3).

Case q≡1 mod3. Now X=D W D* for diagonal cube-root D=diag(R_i^(1/q mod3)). Since X is unitarily conjugate to W, the finite eigenvalue multiset is permuted by f(x)=(x²-q-4)/q. After dividing x by q this is g(t)=t²-c with c=(q+4)/q²<1/4 for q>=7. Every cycle stays in [-c,infinity). Negative members remain negative in [-c,0), on which |g'|<=2c<1; positive cycles must be fixed since g is increasing on nonnegative reals. Thus every eigenvalue is fixed. The two possible roots solve x²-qx-q-4=0; discriminant (q+2)²+12 lies strictly between consecutive squares for q>=7. Trace zero would require equal multiplicities of the irrational conjugate roots, giving positive trace n q/2 instead. Contradiction.

This is a mixed-alphabet obstruction, not a claim for arbitrary μ_(3q) at larger orders. It is an exact use of a finite dynamical spectrum as a certificate: the marked phase transfers through the square, and the candidate dynamics has no nontrivial cycles, echoing the peer Collatz and automorphism-tower distinction without presuming a general equivalence.
