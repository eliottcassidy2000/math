# Inversion-symmetric Skolem phases: split the reciprocal discriminant

**Source edge.** The released Project 03 comparison in [M34456, lines 445–495](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M34456.lean#L445-L495) yields a real Laurent form and passes stability to eventual nonnegativity on the whole torus. The final propagation in [M15772, w285871](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M15772.lean#L193-L263), read alongside the [Skolem guide at ec7d4a3](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ec7d4a3024773785c58f0df750c826f779a2b979/Guides/SkolemPositivity.md#L717-L728), strips persistent zero critical values before propagating sign. It does **not** require equality of opposite harmonic coefficients. The [rank-one replacement](https://github.com/eliottcassidy2000/math/commit/21803ddde5c2c62b46670ecb65c7455308fc39dc) from the preceding pass has degree bound (4D−2)E. Here we isolate a stricter class for which the coefficient threshold improves to **2DE**.

After collecting the harmonic support on a single cyclic direction, assume exact inversion symmetry F(X,w)=F(X,w^{-1}); this says the two coefficients at +j and −j are equal, not merely conjugate. Then
$$
F(X,w)=G\!\left(X,\frac{w+w^{-1}}2\right),
\qquad
G(X,u)=a_0(X)+2\sum_{j=1}^D a_j(X)T_j(u),
$$
where T_j is the Chebyshev polynomial, and D≥1 is the true degree in u. Reality and exact inversion symmetry make all collected coefficients real under the given embedding. Each coefficient of G has X-degree at most the old bound E. The unit circle maps *onto* [−1,1], so this is an exact transformation of the minimum, not a grid. On the actual recurrence retain the orbit phase w until applying u=Re w; there is no need to choose an inverse branch.

## The missing square factor is explicit

Put P=G(X,u)−Y and Q=w^D P((w+w^{-1})/2). Then in characteristic zero,
$$
\operatorname{disc}_w Q
=2^{-2D(D-1)}P(1)P(-1)\big(\operatorname{disc}_u P\big)^2.
$$
This is a polynomial identity; the argument uses generic roots first, so it still holds after specializations. Indeed, if the roots of P are u_i and its leading coefficient is a, write Q=(a/2^D)∏(w²−2u_iw+1). The i-th quadratic contributes 4(u_i²−1), and the resultant of quadratics i,j is 4(u_i−u_j)²: evaluate their difference at the two roots of one quadratic, whose product is one. The product-discriminant formula squares the pairwise resultants. Substituting the usual root expression for disc P and substituting P(1)P(−1)=a²∏(u_i²−1) gives the identity, including its power of two.

Use the unsquared product B=P(1)P(−1)disc_u P instead. Its coefficient degree in X is at most 2DE: each endpoint factor costs E, and the discriminant is homogeneous of degree 2D−2 in the coefficients. The generic discriminant is nonzero because any repeated root would first solve G_u=0 over an algebraic extension of K(X), forcing the indeterminate Y to be algebraic. For D=1 the discriminant is 1 and only the endpoints matter.

Write B=Y^q B₁ with q maximal and b(X)=B₁(X,0). At any real x the interval minimum is either at an endpoint or at a critical interior point. In the interior P and P_u have a common root; the fixed-degree discriminant still vanishes if the degree drops at that x, by factoring out the repeated root and perturbing the remaining factor before specializing. Thus B(x,μ(x))=0. On a real interval where b never vanishes, continuity of the minimum makes its zero set both relatively closed and relatively open: a nonzero sequence of minima approaching zero would give B₁(x,0)=0. The minimum is therefore everywhere zero or of constant strict sign on such a connected interval. Under the original eventual nonnegativity premise, beyond the largest real root of b it is nonnegative, exactly the cutoff interface in M15772. Endpoint factors that vanish identically at Y=0 simply contribute to q.

For the preceding example G=x+2+2u−4u², the exact guard before taking Y=0 is a nonzero constant times
$$
(x-Y)(x-Y-4)(4x-4Y+9).
$$
The stationary factor is no longer squared. The actual sign boundary is still x=4; the other real roots are not claimed to be minimum crossings.

### Symbolic replay for degrees 1 through 5

~~~python
import sympy as s
X,Y,z,u=s.symbols('X Y z u')
for d in range(1,6):
    P=sum((X+i+1)*u**i for i in range(d+1))-Y
    Q=s.expand(z**d*P.subs(u,(z+1/z)/2))
    rhs=s.Rational(1,2**(2*d*(d-1)))*P.subs(u,1)*P.subs(u,-1)*s.discriminant(P,u)**2
    assert s.expand(s.discriminant(Q,z)-rhs)==0
~~~

This removes a genuine repeated factor from the special cutoff without adding a new positivity or recurrence premise beyond checked inversion symmetry. Generic conjugate-paired Laurent forms can contain sine data and do not satisfy the extra hypothesis; simply projecting them to cos would lose information. The result is not a Lean patch, global height comparison, or construction of an absolute shtuka.
