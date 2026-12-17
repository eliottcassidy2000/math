# Irrational far-edge delays also determine the twin first moment

The [commensurable classification](https://github.com/eliottcassidy2000/abstract-structures/blob/24e324d8cc4cecac964874a33bf33d91236b4beb/abstract-concepts/hardy-littlewood-commensurable-rectangle-delay-parity.md) gives an exact odd-denominator condition for the [far-edge parallel-quadruple rectangle](https://github.com/eliottcassidy2000/math/blob/c0fc9c6ff9149509f0a5ac31c4937532b02f411b/research/hardy-littlewood-parallel-quadruples-far-edge-cross-rectangle.md). The irrational case also gives rigidity. Thus in the bounded monotone cumulative model the only exceptional cutoff ratios are the rationals with even reduced denominator.

For fixed 0<alpha<beta<1, let a=-log alpha, b=-log beta. As in the earlier reduction, the normalized rectangle asymptotic forces the normalized count bounded above and away from zero, and its log error u obeys

    u(t) = w_t u(t-b) - (1-w_t)u(t-a) + o(1),
    delta <= w_t <= 1-delta

with fixed delta>0. The uniform upper bound for normalized actual counts can come from the upper sieve; in a count model assume it. Monotonicity supplies a fact not visible in this recurrence alone: there is a fixed C so that u(t+h) >= u(t)-C*h for all late t and h>=0. Indeed, the log cumulative count cannot decrease, and the Hardy–Littlewood clock has bounded logarithmic derivative on the late tail. We do not need a two-sided continuity bound.

## Proof in the irrational case

Let M=limsup |u(t)|. If M>0, take t_j tending to infinity with u(t_j) tending to sigma*M, where sigma is one fixed sign. For any fixed positive integers k,m, expand the recurrence finitely, stopping its pure positive branch after k steps of size b and its pure negative branch after m steps of size a. All other branches can stop when they first cease to be pure. Each leaf coefficient has fixed sign and magnitude bounded below by a positive constant depending on k,m,delta, even though its actual value varies with j. The sum of the magnitudes is one; the accumulated error goes to zero. Every signed leaf must therefore attain the matching extremum along this same sequence: otherwise a leaf of bounded positive weight would lower the weighted mean. In particular, when m is odd,

    u(t_j-kb) -> sigma*M,     u(t_j-ma) -> -sigma*M.

When a/b is irrational, the odd multiples (2r+1)a/b are dense modulo one: apply the elementary irrational-rotation density fact to 2a/b and translate by a/b. Consequently k,m can be chosen with m odd and with kb-ma arbitrarily close to zero on either specified side. For sigma=+1, choose kb>ma, so the near +M value is earlier; for sigma=-1 choose kb<ma, so once again the near +M value is earlier. In either case make their separation smaller than M/C (or any positive separation if C=0). The one-sided bound then forbids the drop of 2M in the limit. This proves M=0.

For rational a/b=k/m in lowest terms and m odd, the positive and negative branches can be made to meet at exactly the same shift, as before. For m even, k odd, the earlier sinusoidal log profile has period b and changes sign at shift a, so gives a synthetic monotone integer countermodel. Together these cases classify all cutoffs for this inference.

The theorem does not prove the far-edge prime quadruple asymptotic. It removes the need to lock the cutoffs to a commensurable schedule before asking for that estimate.
