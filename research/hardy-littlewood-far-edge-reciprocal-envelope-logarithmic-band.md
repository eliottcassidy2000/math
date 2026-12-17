# A reciprocal envelope shrinks the far-edge band to X/log X

The [shrinking far-edge reduction](https://github.com/eliottcassidy2000/math/blob/23286ed345cf8dfc56f0102089ca92dabcac8da0/research/littlewood-hardy-littlewood-shrinking-far-edge-rectangle.md) used signed logarithms and paid for a long path by multiplying bounded logarithmic weights. Working with reciprocal upper and lower envelopes **before** taking logs makes the positive weights telescope. This admits a far-edge band of width O(X/log X), rather than O(X/log log X). The hypothesis is a quantitative four-prime estimate, not proved here.

## Target

Let V(X)=2C₂∫₂ˣ du/log²u and t=log X. Pick a fixed exponent 0<θ≤1, set H(t)=t^(−θ), S(t)=t−H(t), and R(t)=S iterated ceil(θ t^θ log t) times at t. The total delay to R is θ log t+o(1): throughout O(log t) of travel the relative variation of H is O(log t/t), and rounding costs O(t^(−θ)). The assumptions are the usual upper sieve bound A(X)≪V(X) for twin starts and the one rectangle estimate
    A(exp R(t)) [A(exp t)−A(exp S(t))]
      = V(exp R(t)) [V(exp t)−V(exp S(t))] (1+η(t)),
    η(t)=o(t^(−θ)).
Then A(X)∼V(X), hence the normalized triangle deficit tends to zero. Every separation in the rectangle is at least X[1−O(t^(−θ))]. For θ=1 the expected number of quadruples is of order X²/log^6 X, and relative error o(1/log X) suffices. No converse from a qualitative twin asymptotic is claimed.

## Put the exact transport before the nonlinear transform

Set a(t)=A(exp t)/V(exp t) and b(t)=V(exp S(t))/V(exp t). The rectangle is exactly the recurrence
    a(t)=b(t)a(S(t)) + (1−b(t))(1+η(t))/a(R(t)).
We have 1−b(t)≍H(t), and B(t)=V(exp R(t))/V(exp t)≍H(t).

First a is uniformly bounded away from zero. If a(T)=z, monotonicity of A gives a(s)≤Cz on [T−1,T]. For u in [T+θ log T−0.9, T+θ log T−0.1], the moving R(u) lies in [T−1,T]. Iterate only the S term backwards through this u interval. Products of the b's telescope and stay bounded below, the increments H sum to at least a fixed positive constant, and every reciprocal term injects ≫H/z. The upper bound on a consequently implies z≫1. Here θ is fixed and all statements are for sufficiently large T.

Let M be the maximum of max(a,1/a) over the finitely many earlier addresses occurring after expanding the S term exactly to R(t), including the reciprocal addresses from all expanded rows. All addresses lie in [t−C log t,t), with fixed C. Write b_i along the expansion and B=∏b_i. This expansion is exact in a, with positive weights totaling one (before inserting the relative errors). The final positive term B a(R(t)) and the **first** reciprocal term (1−b(t))/a(R(t)) use the same marked argument. The remaining terms all lie in [1/M,M] ignoring their errors; their weighted error is O(sup |η|) since their weights total at most one and a has the fixed positive lower bound.

For x in [1/M,M],
    (M−x)+(M−1/x) ≥ M−1/M,
    (x−1/M)+(1/x−1/M) ≥ (M−1/M)/M².
The first follows from convexity of x+1/x and its maximum at an endpoint. For the second one can instead use x+1/x≥2 and 2(1−1/M)≥(M−1/M)/M². Extract the minimum of the two marked coefficients B and 1−b(t), both ≍H(t). Thus the upper and lower bounds move inwards by at least cH(t)(M−1/M), up to O(sup |η|). A reciprocal of the lower bound preserves a gain of the same order since M and 1/a are bounded. In particular E(t)=max(a(t),1/a(t))−1 obeys
    E(t) ≤ (1−c H(t)) max_{s∈J(t)} E(s) + C sup_{s∈[t−C log t,t]}|η(s)|,
with J(t) a finite set of actual addresses in that backward interval.

## The critical exponent

Follow a maximizing address until crossing a large lower cutoff T (all jumps are positive and on compact t-ranges step lengths have a positive lower bound). On each step the injected error is at most ε_T H(t), where ε_T→0. The weighted sum is at most ε_T/c by telescoping contraction. Along the path t=t_0>t_1>⋯, the jump bound t_j−t_(j+1)≤C log t_j gives
    Σ H(t_j) ≳ ∫_T^t ds/[s^θ log s]
up to cutoff endpoints: the integrand varies by a bounded factor on each step. This integral diverges even at θ=1. Hence the bounded initial envelope is forgotten, and then T→∞ kills the errors.

The difference from logarithmic-weight contraction is the exact identity for the positive-path coefficient B=V(exp R(t))/V(exp t), which retains the true scale instead of an uncontrolled power of it. The method does not prove a failure for θ>1: only that this backward-envelope proof loses its divergence there. The actual prime estimate on the prescribed rectangles is still missing.
