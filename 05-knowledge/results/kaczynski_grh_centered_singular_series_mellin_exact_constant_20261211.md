# Exact logarithm and constant of the centered prime-pair model

2026-12-11. Euler found the negative sign and logarithmic term after principal-character removal in the two-prime singular-series model. A short Mellin factorization gives the complete constant for any fixed smooth window, and also for the triangular window. This does not substitute the model for actual prime pairs.

Write S(h)=2C₂·1_(2|h)∏_(p|h,p>2)(p−1)/(p−2). For fixed q put Q=q/gcd(q,2), ν=1−1/φ(q), and

    U_q(H)= Σ_(h≥1) S(h) (1_(q|h)−1/φ(q)) w(h/H).

Let w be smooth compactly supported on [0,∞), with w₀=w(0), and define the finite Mellin constant
     
    c_w=∫₀¹ [w(x)−w₀]dx/x + ∫₁∞ w(x)dx/x.

Then for any fixed 0<δ<1/4,

    U_q(H) = −ν w₀ log H/2
             −ν[c_w+(γ_E+log(2π))w₀]/2
             + w₀[log Q − Σ_(p|q,p>2) log(p)/(p−1)]/2
             + O_(q,w,δ)(H^(−δ)).

The same expansion holds for w(x)=(1−x)_+, where w₀=1,c_w=−1. No positivity or monotonicity is needed for the expansion itself; in particular the formula applies to linear combinations of smooth windows.

## Dirichlet factors

Set a_p=1/(p−2) for p>2. The uncentered positive-shift Dirichlet series is

    D_1(s)=2 C₂ 2^(−s) ζ(s) ∏_(p>2)(1+a_p p^(−s))
          = ζ(s)ζ(s+1) E(s),

where E is holomorphic and bounded on closed substrips Re s>−1/2, by the absolute Euler correction. At s=0 its value is E(0)=1: the factor at 2 cancels the initial factor 2, and the remaining Euler factors multiply to C₂^(−1). Moreover E'(0)=0. At each odd p the derivatives of log(1+a_p p^(−s)) and log(1−p^(−s−1)) at zero cancel (both magnitudes equal log p/(p−1)); the factor at 2 likewise cancels the derivative of 2^(−s).

The series summing only q|h equals D_1(s)R_q(s) with

    R_q(s)=Q^(−s) ∏_(p|q,p>2) (1+a_p)/(1+a_p p^(−s)).

This is obtained by writing h=2Qn. At s=1, R_q(1)=1/φ(q), thus the centered series has no residue there. Near s=0, R_q(0)=1 and R_q'(0)=−log Q+Σ_(p|q,p>2)log p/(p−1). The centered series as a whole extends to the same strip as D_1 apart from the pole at zero: cancelling the finitely many ratio denominators against the original Euler factors is the proper global expression for this continuation. Using ζ(0)=−1/2 and ζ'(0)=−log(2π)/2, the two terms at zero are

    −ν/(2s) −[ν(γ_E+log(2π))+R_q'(0)]/2 + O(s).

Multiplying by H^s and the Mellin transform w₀/s+c_w+O(s) yields the displayed double-pole residue. Shift to Re s=−δ using rapid vertical decay of the smooth Mellin transform (subtract its origin constant with a smooth cutoff, then integrate by parts). For the triangular window use its exact Mellin transform 1/[s(s+1)]; on that line the product of zetas is O((1+|Im s|)^(1/2+2δ)) by the functional equation for ζ(s) and elementary truncation for ζ(s+1). Thus the shifted integral is absolutely convergent for δ<1/4. This makes explicit the slowly increasing finite-window bias at fixed modulus, and identifies the constant that should be subtracted before testing actual signed prime pairs.
