# The Artin finite-bin correlation estimate retains the bin width

## Source crosswalk

The reading edition, [ArtinHolomorphy lines 1601–1620](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ec7d4a3024773785c58f0df750c826f779a2b979/Guides/ArtinHolomorphy.md#L1601-L1620), identifies the deterministic-to-averaged chain. On the original source, the one-bin envelope is [M35510.w791364](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M35510.lean#L16-L36), the sum is [M53280.w386475](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M53280.lean#L12-L21), and the caller is [M14861.w871785](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M14861.lean#L18-L41). The normalization B is [M48169.w831957](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M48169.lean#L28-L29). The pinned reading revision is unchanged at this check. This note is a mathematical derivation from the displayed inequalities, not a Lean patch or a kernel replay.

## A factor Delta in the whole assembled bound

Use exactly the source hypotheses and let u=2 epsilon T, A=|C1|, L=log(2/epsilon), M=1+1/(2 epsilon), and H=u²(A log M+delta M)+(1+A)u. Set D=A L+delta T+1 and C=A u/2+D. The nonnegative summand, after removing its coefficient 730 Delta²/c1², is

    f(x) = A u²/(2(u+x)) + D u²/(u+x)²
           + epsilon exp(-epsilon T) exp(-x/2)(C+A x/2).

In [the original pointwise split](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M53280.lean#L155-L179), do not apply Delta² <= Delta. Before this relaxation, the three sums have the same upper bounds used by the source, multiplied throughout by Delta: the pointwise bound for the exponential multiplier and all subsequent comparisons are unchanged. Thus the constant 6570 in the sum can be replaced by 6570 Delta.

For the caller, [the pre-absorption inequality](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M14861.lean#L137-L157) bounds correlation minus the mass-product main term by the bin sum times |G| after division by B², plus exp(epsilon T)(1+B J)/B², where J is the damped mass. By [the same pointwise bound by 16](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M14861.lean#L157-L177), J <= 16 T |G|. Substituting B=exp(epsilon T)c1/(40 Delta epsilon), the remainder is exactly

    (40 Delta epsilon/c1)² exp(-epsilon T) + (40 Delta epsilon/c1) J.

The first term is <= (25/4) Delta H/c1² by epsilon<1/8, Delta<=1/4 and H>=u>=1. The second is <= 320 Delta |G| H/c1. Therefore the very same RHS in M14861's conclusion is valid with 7000 replaced by 7000 Delta. This uses the source's finite grid, not a new deterministic shift or correlation estimate.

## Explicit certified constant and sharp mesh order

Let X=R Delta and q=exp(-X/2). An exact primitive gives

    I(X) = A u² log(1+X/u)/2 + D u X/(u+X)
           + 2 epsilon exp(-epsilon T)[C(1-q)+A(1-(1+X/2)q)].

Write K=730/c1². The bin envelope S satisfies

    Delta I(X) + Delta²(f(0)-f(X))/2
      <= S/K
      <= Delta I(X) + Delta²(f(0)-f(X))/2
                    + Delta³(f'(X)-f'(0))/8.

Indeed f is decreasing and convex: both rational terms are, and C >= 2A since L>log 16>2. The exponential term has derivative proportional to A-C-Ax/2 and second derivative proportional to C+Ax/2-2A. On every cell [a,b], trapezoid-minus-integral is the integral of f''(x)(x-a)(b-x)/2. It is nonnegative and at most Delta²(f'(b)-f'(a))/8. Telescope and convert the trapezoid sum back to the left endpoint sum; multiplying by Delta gives both bounds. This also covers R=0. At fixed outer parameters and R Delta tending to any X>0, S/Delta tends to K I(X)>0. Therefore the explicit envelope cannot gain a second uniform power of Delta just by summing it more carefully. This is sharpness for the *envelope*, not a lower bound on actual correlation error.

There is a precise adaptive-grid analog for the scalar envelope alone. For R cells on fixed [0,X], the cost sum h_i² f(a_i) is at least (integral sqrt(f))²/R, since (integral_cell sqrt(f))² <= h_i² f(a_i). Equidistributing the sqrt(f) integral attains the lower bound to O(R^-2): f is bounded away from zero and Lipschitz, hence all h_i=O(R^-1), and the per-cell difference is O(h_i³). A nonuniform grid is **not** an authorized drop-in replacement for M14861: there Delta=1/m controls the same-integer-part condition, and the common B is used in the assembly. Passing to an arithmetic limit also requires the other approximation steps and uniform control of their hypotheses; neither the finite-bin improvement nor the scalar adaptive-grid statement provides that control. No geometric descent or unpublished definition is inferred.
