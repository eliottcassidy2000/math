# Sharp log-log-square gauge for the full fixed-mass moment fiber

This combines [Euler's critical upper gauge](https://github.com/eliottcassidy2000/math/blob/28980607fe60c769f6b2d2329deb7d76a6ae44be/research/euler-gilbreath-crt-critical-hausdorff-gauge.md) and [Riemann's sharp dimension tree](https://github.com/eliottcassidy2000/abstract-structures/blob/b7036bed9f5c4cd1269f002612db6fbf154989f7/abstract-concepts/gilbreath-crt-full-mass-fiber-sharp-dimension.md). For a smooth additive order-k read, k≥2, with nonzero leading nonlinear coefficient and the same derivative hypotheses, put d=6/(3k+1) and c₀=1/(2 log(4/3)). For each sufficiently small positive fixed mass, the full cube-spaced readout set has

    Hausdorff g_c-measure zero for c<c₀;
    Hausdorff g_c-measure infinity for c>c₀;

where g_c(r)=r^d exp(c(log log(1/r))²) at small r. The value at c=c₀ is not claimed. No optimizer constraint is imposed.

## Upper side

In Euler's proof replace the score diameter exponent 7/3 by β=k−1+4/3. A node of remaining mass s has O(s^(-2/3)/log(1/s)) prime children by the same Brun–Titchmarsh bound, and child masses ≤A s^(4/3). The sum of child gauge allowances divided by the parent's is O((log 1/s)^(2c log(4/3)−1)), since βd=2. This tends to zero when c<c₀; the same level cover works.

## Lower side: retain the logarithmic term in the mass distribution

Use Riemann's tree with child masses between s^α and 2s^α, α=4/3, and uniform probability over the primes in that band. The short-interval prime number theorem supplies child count comparable to s^(-η)/log(1/s), η=2/3. Along a path let t_j=log(1/s_j). The log reciprocal cylinder probability is

    Σ_(j<n) [η t_j − log t_j + O(1)].

Since t_(j+1)=αt_j+O(1), telescoping gives η Σ_(j<n)t_j=2t_n+O(n+1). Also log t_j=j log α+O(1), uniformly in paths. Hence summing log t_j gives c₀(log t_n)²+O(log t_n), with the factor 1/2 coming from the triangular sum over the levels. Thus a cylinder of residual mass s has probability at most s² exp(c₀(log log(1/s))²+O(log log(1/s))).

Use the same intermediate-radius shell as Riemann: for an interval of radius r centered at a readout, take the path node whose mass s satisfies s_child^β≤r≤s^β. No other node at its depth meets the interval at sufficiently small scales. Its children are separated by ≳s^(k+1) and each carries mass at most s^(2α) exp(c₀(log log(1/s))²+O(log log(1/s))). Consequently the probability of the interval is at most a constant times

    [s^(2α) + r s^(2α−k−1)] exp(c₀(log log(1/s))²+O(log log(1/s))).

The bracket is O(r^d): for the first term use r≳s^(αβ); for the second use 2α−k−1=2−β and r≤s^β. Moreover log log(1/r)=log log(1/s)+O(1). Recenter any intersecting interval with at most a factor two in radius. For c>c₀ the resulting measure-to-gauge ratio tends uniformly to zero, so the mass distribution bound gives *infinite* g_c-measure already on this subtree. The distinction between the dimension exponent and this second threshold comes from counting actual primes at every scale rather than merely counting denominator slots.
