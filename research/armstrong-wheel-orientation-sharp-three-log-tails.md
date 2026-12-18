# Sharp three-log tails for the Armstrong wheel orientation law

The [typical-shift law](https://github.com/eliottcassidy2000/math/blob/568b9cb65602d88d74a83d6aa2a77902ab63487c/research/armstrong-fixed-shift-wheel-random-euler-law.md) has an [everywhere positive smooth density](https://github.com/eliottcassidy2000/math/blob/fb2a2017c592aa042c006663f6e1f6327e79096e/research/armstrong-third-shift-wheel-smooth-positive-density.md), but the far tails are much thinner than a single exponential in the log ratio. Each tail has an exact offset on the three-log scale, given by an absolutely convergent sum of local extremal gains.

Let Z=c+Σ_(p≥5) G_p be the independent log-ratio law, c=log(4/5), with G_p=g_p(J_p) and residues J_p uniform. For sign s∈{+1,−1}, put m_(p,s)=max_j s g_p(j) and

    B_s = s c + M_1 − 1/2 − 1/3 + Σ_(p≥5) (m_(p,s)−1/p),

where M_1 is the constant in Mertens' prime reciprocal sum. Then as z→∞,

    log log log(1/Pr(s Z ≥ z)) = z − B_s + o(1).

Equivalently for the unsigned ratio R=exp Z, the upper and lower positive tails satisfy

    log log(1/Pr(R ≥ T)) = (exp(−B_+)+o(1)) T,
    log log(1/Pr(R ≤ 1/T)) = (exp(−B_−)+o(1)) T.

The two constants need not agree: both the exceptional mod-3 carry and the local extremal scores can be sign-sensitive.

## Upper probability bound

The [collision expansion](https://github.com/eliottcassidy2000/math/blob/dfd6b019a1d1faf88617d4fb7b1d3e735888ee02/research/armstrong-third-shift-crt-orientation-reversal.md) gives m_(p,s)=1/p+O(p^−2), |G_p|≪1/p and E|G_p|≪1/p². [Mertens' theorem](https://web.williams.edu/Mathematics/lg5/mertens.pdf) therefore yields

    s c + Σ_(5≤p≤y) m_(p,s) = log log y + B_s + o(1).

For tilt v→∞, the moment generating function of s Z has log divided by v at most log log v+B_s+o(1): for primes up to v use the local maxima, and for primes above v use e^(v s G_p)≤1+C v |G_p| since v|G_p| is uniformly bounded there. The latter log contribution divided by v is at most C Σ_(p>v)1/p²=o(1). This also proves finiteness of the positive exponential moments (or use Fatou on partial sums). For any fixed ε>0, take log log v=z−B_s−ε. Chernoff then gives Pr(s Z≥z)≤exp(−εv/2) for sufficiently large z. Taking three logs gives the lower bound for the displayed log probability, with an error ε+o(1).

## Lower probability bound

Take log log y=z−B_s+ε, and force each prime up to y to choose a residue attaining m_(p,s). The finite event has probability at least ∏_(5≤p≤y)1/p=exp(−O(y)) by Chebyshev's prime estimate. On it the signed partial score exceeds z+ε/2 for large z. Independently, the remaining tail exceeds −ε/2 with probability at least 1/2, by its L¹ bound O(Σ_(p>y)1/p²). Hence Pr(s Z≥z)≥exp(−O(y)). After three logs this is the matching upper bound with error ε+o(1). Send ε to zero.

The mechanism is a rare sequence of distinct prime assignments, but here the payoff is a harmonic sum rather than a number of offset cells covered. The conclusion takes the distributional limit over shifts first and then the tail limit. It is not a uniform tail estimate at finite shift height or a statement about actual prime configurations.
