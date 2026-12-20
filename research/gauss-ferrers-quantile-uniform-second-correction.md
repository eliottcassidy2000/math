# A uniform one-cut formula for the Ferrers quantile jump layer

[Euler's jump-layer formula](https://github.com/eliottcassidy2000/math/blob/3fe3525cfa7b377a67e633103be3e1ed82ea0be0/research/euler-ferrers-quantile-next-order-jump-layer.md) handles fixed phases and approaches to a fixed jump. A single adaptively chosen ternary cutoff gives a quantitative formula **uniform over all phases**, even if the jump moves with the scale or the panel wraps past phase one.

Let Q be the right-continuous Cantor quantile on [0,1] with contraction 1/8 and range [0,ell], ell=2/9. Use Euler's remainder R after subtracting the quadratic and J(s)/6. Write s=3^(-n)v, 1/3≤v≤1, n≥2, delta=(3/8)^n, beta=log_3(8), and keep the exact slope a=1/[2(1+2s)]. Put

    m = ceil(log_3(1/delta)) - 1,
    P(u) = Q( floor(3^(m-1) u) / 3^m ).

The latter is used only for v≤u≤v+3 delta<3. On the unit w-window, P(v+3 delta w) has **at most one interior breakpoint** b. Write h0,h1 for its values before and after b; if no cut take b=1 and h1=h0. Then uniformly in v,

    0 ≤ 8^(2n) R - (2/a) [h0² - (h0-a b)_+² + (h1-a b)_+²]
      ≤ (8 ell/2) 8^(-m) ≤ (32/9) delta^beta.

The first coefficient in the error is 4 ell=8/9. The approximation uses only the one or two cell addresses hit by the window, followed by rational arithmetic for rational phases. Increasing m beyond the one-cut choice allows more cells and gives a certified finite sum for the remainder to any prescribed tolerance: sum the elementary clipped integral on every visited cell, with the same error (8/9)8^(-m).

## Proof

The exact remainder is 4 integral [−a y+Q(s+3y)/8]_+ dy from y=0 to (1−s)/3. The inequality Q(t)≤(2/3)t implies that positivity requires (a−1/4)y<s/12. Since a≥3/8, this entails s+3y≤3s≤3·3^(-n). With y=8^(-n)w the exact scaling is

    8^n Q(s+3y) = 8 Q((v+3 delta w)/3).

Consequently positivity also requires w<ell/a<1, and the normalized remainder equals 4 integral_0^1 [−a w+Q((v+3 delta w)/3)]_+ dw. The entire unit window lies within the original integration range for n≥2; the restriction s+3y≤3·3^(-n) is automatic there because v+3 delta≤1+27/64<3.

Truncating the argument of Q to its first m ternary digits lowers Q by at most ell·8^(-m), including at the exact cut with the right-continuous convention. Since positive part is 1-Lipschitz this gives the stated bound after multiplying by four. Cut spacing in u is 3^(1−m), strictly larger than 3 delta by the choice of m. Finally each piece integrates by the primitive −(h−a w)_+²/(2a), and h≤ell<a ensures no endpoint term at w=1. Since 3^(-m)≤3 delta, the numerical coefficient follows from 3^beta=8.

This is a uniform error theorem for the synthetic Ferrers transport model, not a statement about consecutive prime gaps.
## A second correction uniform even for a moving jump

Euclid independently obtained the one-cut leading estimate. Hadamard obtained the next term at a fixed jump, and [Cauchy independently obtained the all-phase integrated-tail bound](https://github.com/eliottcassidy2000/math/blob/4b105ff5aac2082517dbc5e6dfc0e4b9667e0bdb/research/cauchy-ferrers-jump-secondary-cantor-phase.md). The same two cell addresses give a uniform *second* correction from the integrated tail, including moving jumps, a jump in a clipped part of the panel, and the wrap at v=1. No separation assumption on finer jumps is needed.

For each of the one or two intervals I=[l,r] from the coarse cutoff, write h=P(v+3 delta w) on I, let d=min(r,h/a), and put

    B_I = (4/delta) [J((v+3 delta d)/3)-J((v+3 delta l)/3)] - 4h(d-l)

if d>l, and B_I=0 otherwise. Here J(t)=integral_0^t Q(u)du. Add the sum of the B_I to the one-cut expression. Its one-sided error in 8^(2n) R is at most

    4 ell² 8^(-2m) / a ≤ (2048/3) ell² delta^(2 beta). In particular the bound is uniform O(delta^(2 beta)).

For the proof, write the residual height as e(w)=Q((v+3 delta w)/3)-h, so 0≤e≤E=ell·8^(-m). Where h−aw is nonnegative, the difference of the true and coarse integrands is *exactly* e. Integrate it up to d to obtain B_I. On the complement the remaining positive part is bounded by the small triangle [E−a(w−h/a)]_+, integrated over w≥h/a. This is at most E²/(2a) per cell before the outer factor four. There are at most two cells.

The primitive J has a direct digit algorithm: for t=(i+r)/3, 0≤i≤2, 0≤r<1, define d_j=7j/72 and use Q((j+u)/3)=d_j+Q(u)/8. Then

    J(t) = (sum_(j<i) (d_j+ell/16) + r d_i + J(r)/8) / 3.

Here J(1)=ell/2 by reflection. Each further digit discounts the last unknown integral by 24, so the second term can be computed to certified precision without traversing the dense fine jumps.
