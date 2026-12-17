# A compact twin window has a sharp grid-resolution limit

Start with [the backward exponential test](https://github.com/eliottcassidy2000/abstract-structures/blob/70512d116526b2912face3c5a870b9c5044be88b/abstract-concepts/hardy-littlewood-single-compact-exponential-window.md). Let f(t)=A(e^t)/V(e^t)-1, where V is the Hardy–Littlewood clock, and let G(t) be the integral of exp(s-t) f(s) from t-H to t. The count A is nondecreasing; assume log V(e^t) has a uniformly bounded positive derivative on the histories considered, as it does eventually for this clock.

Suppose G is observed only on a log grid of spacing h=H/N, with uniform report error or bound epsilon. At a late grid point, observations give a recovery guarantee

    O_H(h + sqrt(epsilon) + exp(-JH) B),

where B bounds the normalized discrepancy on the short intervals at the far end of a J-window history. This is a sampling statement about the observation model, not a proof of the required twin-prime window estimate.

## Discrete exact inverse

Use any integer multiple delta of h with delta<=1. At node t put

    F_delta(t) = integral from t-delta to t of exp(s-t) f(s) ds.
    F_delta(t) - exp(-H) F_delta(t-H)
          = G(t) - exp(-delta) G(t-delta).

This is an exact cancellation of two overlapping weighted windows; it uses only grid values and no numerical derivative. Use it both at t and at t+delta, and iterate the delay J times. After division by 1-exp(-delta), both weighted means of f on the adjacent intervals are bounded in magnitude by O_H(epsilon/delta)+exp(-JH)B. Monotonicity of A sandwiches f(t) between the two means with normalization factors exp(O(delta)) on 1+f. In the small-error regime the bound is O_H(delta+epsilon/delta+exp(-JH)B). Choose delta as the first grid multiple at least sqrt(epsilon), or h for epsilon=0. Bounds away from grid points follow by the same monotone sandwich at the neighboring nodes, losing O(h). For an individual query point the certificate actually needs only the three columns t-jH-delta, t-jH, t-jH+delta for j=0,...,J-1, rather than the whole mesh.

## Exact logarithmic-grid alias

Fix a grid origin t_*. Let omega=2*pi/h and a=1/(1+omega²). Compare the ideal model f=0 with

    f_h(t) = c*h*(cos(omega*(t-t_*)) - a).

For every grid point t=t_*+jh, the exponentially weighted cosine mean on [t-h,t] is exactly a; the imaginary part of the complex integral is immaterial because its real part is (1-e^(-h))/(1+omega²). The mean is zero after subtracting a, and G integrates N such cells. So *every exact report* in the infinite grid is identical to the ideal model. At each node the hidden error is c*h*(1-a), of order h for small h. For fixed small c the perturbed cumulative count V(e^t)(1+f_h(t)) is increasing on a sufficiently late half-line, since the derivative perturbation has size at most 2*pi*c while log V(e^t) has derivative tending to 1. This is a synthetic monotone real count model; rounding to an integer count only makes the report difference O(1/V) on sufficiently late histories, rather than preserving exact equality.

The independent square-root lower bound already holds with continuous observations: a cosine of frequency order epsilon^(-1/2) and amplitude order sqrt(epsilon), centered at the target node, has window response of size O(epsilon) and can again preserve monotonicity. Together the examples price both grid coarseness and noise. In particular a fixed logarithmic grid, even with arbitrarily late exact data in the real count model, cannot by itself imply the Hardy–Littlewood asymptotic.
