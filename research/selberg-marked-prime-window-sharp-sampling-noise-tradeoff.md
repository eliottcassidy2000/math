# Sharp one-window tradeoff between reconstruction error and sample noise

The proposed [real-degree Selberg construction](https://hexagonmath.org/2612.03803v1), §§3–4, uses a prime-cell average for its continuous component but keeps integer values in a separate register. This note solves a finite sampling problem suggested by that distinction. It uses no conclusion of the preprint, and does not establish its prime estimates or fractional-degree claim.

## Exact norm for any named sample positions

Let 0≤p_1<...<p_N≤L be named positions in a cell. Read u(p_i)+e_i with scalar error e_i. Use nonnegative weights w_i with sum 1 to produce a constant estimate throughout the cell. Let the input error budget be

    ∫_0^L |u'(t)|² dt + (1/λ)∑ e_i² ≤ 1,     λ>0.

Put F(t)=∑_{p_i>t} w_i. For the error at a marked point x, the exact squared operator norm is

    ∫_0^L (1_{t<x}−F(t))² dt + λ∑w_i².

This follows from the fundamental theorem of calculus and Hilbert space duality on the derivative and noise variables. Every L² derivative comes from an absolutely continuous u, so equality is attained. As x increases, the derivative of the integral is 1−2F(x), which is nondecreasing. Hence the worst point is one of the two endpoints. This also applies to a discrete marked set if it contains both endpoints. In particular the exact cell risk, rather than just its bound by length, is

    max {∫ F², ∫ (1−F)²} + λ∑w_i².

Off the marked sample coordinates, the norm depends on each gap and its tail weight. Replacing the cell by its length and sample count can lose this information.

## Noiseless optimum; symmetric equidistant noisy optimum

In the noiseless case the best weights can always be supported on the two extreme samples. Indeed between p_1 and p_N replace F by its average c; Jensen lowers both squared norms. Put a=p_1, b=L−p_N, S=p_N−p_1. For N≥2 the optimal rightmost sample weight is

    c = clamp((S+b−a)/(2S), 0, 1).

This minimizes max(a+Sc²,b+S(1−c)²). For endpoints included, the noiseless optimum uses half of each endpoint and its squared risk is L/4. The uniform mean is not the noiseless minimax rule.

For λ>0 assume N≥2 equidistant samples with spacing h, with both outside gaps equal to a. Symmetry and strict convexity force symmetric weights. Let F_i be the tail weight just after sample i, with F_0=1 and F_N=0, and set v_i=F_i−1/2. Both endpoint losses then agree. Up to the constant a+(N−1)h/4, the risk is

    h∑_{i=1}^{N−1} v_i² + λ∑_{i=1}^N (v_{i−1}−v_i)².

Euler–Lagrange gives (2+h/λ)v_i=v_{i−1}+v_{i+1}. Its unique solution is

    cosh η = 1+h/(2λ),
    v_i = sinh((N/2−i)η)/(2 sinh(Nη/2)),
    w_i = v_{i−1}−v_i.

The v_i decrease strictly, so the unconstrained solution has all weights positive and meets the probability constraints. Discrete summation by parts makes the optimal squared risk a+(N−1)h/4+λw_1. As λ→0 the weights concentrate on the extreme samples; as λ→∞ they converge to uniform. For irregular cells the exact endpoint formula is still a finite convex optimization in the tail weights. This identifies which geometric information to preserve if a separate coefficient-stability requirement prevents using just the extremes.

The [same-input-law squared comparison in Project Zeros](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M06609.lean) (w559687, w037161) also keeps the two maps in one quadratic norm. The transferable mechanism here is an explicit loss formula with a separate named register, like the [balanced-cut integral lift](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9291392e1a99b4b3dd55c3d99da3494cecffb11d/sources/balanced-cut-fixed-class-exact-lift-obstruction.md). The metric and the arithmetic comparison are not identified. The estimate is local in one cell and cannot replace either the preprint's global transform estimate or its single-prime coefficient decay.
