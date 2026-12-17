# Moving quadratic reflection: a degree-2E sign bank without multiplying guards

For the rank-one moving reflection with maximal collected harmonic D=2, the general [stripped discriminant guard](https://github.com/eliottcassidy2000/math/blob/deaceeea97a7b364c4a1019d94e22a9729d094f0/research/hardy-skolem-moving-reflection-strip-forced-denominator-factor.md) has X-degree at most 4E−2ell. If the task is the **eventual nonnegative cutoff**, not one polynomial containing every minimum value, the endpoint and interior conditions need not be multiplied together. Five explicit sign polynomials all have degree at most **2E**, and the largest real zero of their nonzero members suffices for sign propagation.

Write the reduced reflection ratio R=lambda·conj(b)/b, with b monic, ell=deg b and S=b·conj(b)>0 on the real axis. Use c_j=b^j h_j after the common spacing is removed. Choose eta with eta²=lambda, and set t=sqrt(S)u. The real polynomial on the interval [-sqrt(S),sqrt(S)] is
`A t²+B t+C`,
where A=4 lambda h_2, B=2 eta h_1, C=c_0−2 lambda h_2 S. All of A,C,B² belong to the real part of the original coefficient field, regardless of the quadratic extension for eta. Their degree bounds are respectively E−2ell, E and 2E−2ell.

The five sign polynomials are:

- A and T=4A²S−B², selecting the minimizing region;
- U=AS+C and W=U²−B²S, testing the endpoint minimum;
- V=4AC−B², testing the interior minimum.

At each real X, if A>0 and T>0 the vertex is strictly inside, and the minimum is nonnegative iff V≥0. In every other case the endpoint minimum is U−|B|sqrt(S), which is nonnegative iff U≥0 and W≥0. This includes A=0 and T=0; at equality the interior and boundary formulas agree at the minimizing endpoint. These are pointwise equivalences, not just sufficient sign conditions. The upper degrees are E−2ell, 2E−2ell, E, 2E and 2E−2ell in that order. Thus there is no need to take a product of them or to remove an identically zero product. An identically zero member simply has sign zero throughout. On any interval with no root of the other members all five signs are fixed; in particular eventual nonnegativity propagates backwards to every X strictly above the largest real root of this finite bank. A root bound can be applied separately to each member with its own height bound.

For the moving quadratic c_1=X+i, c_2=(X+i)^2, this specializes to S=X²+1, A=4, B=2, C=−2S. The vertex is always interior (T=64S−4>0), so only V=−32S−4 matters for nonnegativity. In an arbitrary chart the bank adapts to the winning branch; this example illustrates why the full minimum-value guard and the zero-sign cutoff are different tasks.

## Sharp real transition at E=2

Take b=X+i, lambda=1, c_1=b/2, c_2=−b²/8 and c_0=X²+(X²+1)/4, with the matching conjugate negative harmonics. Then S=X²+1, A=−1/2, B=1 and U=X². The concave minimum is X²−sqrt(X²+1). Its positive sign transition is alpha=sqrt((1+sqrt(5))/2). This is algebraic of degree four over Q: the inside element generates Q(sqrt(5)) and has norm −1, hence cannot be a square in that quadratic field. Thus in the case E=2, 2E is sharp for a bank of rational sign polynomials that must detect the actual transition. This does not preclude a coarser cutoff using a larger rational threshold.

This simplifies the rank-one eventual sign mechanism when a moving reflection exists and D=2. It does not alter the [released Lean premise](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M15772.lean#L193-L263) or settle Skolem for arbitrary recurrences.
