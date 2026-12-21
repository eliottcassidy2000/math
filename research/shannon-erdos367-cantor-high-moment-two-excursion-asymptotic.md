# Cantor even-moment pressure has an exact two-excursion asymptotic

This extends [the finite ternary transfer for every even moment](https://github.com/eliottcassidy2000/math/blob/84998392cae6bc5578793045905fcb9406b8f959/research/erdos367-cantor-all-even-grid-detuning-moments.md), which established ρ_s→1/3 for s=2m. The small difference from 1/3 is not governed by the rough one-step estimate. It has two explicit Cantor product constants.

Let

    F(x) = ∏_(j≥1) cos(πx/3^j),
    C = F(1) = 0.466274578955...,
    R = F(2/3)/F(1/3) = 0.796606492125....

Then as even s→∞,

    3ρ_s − 1 = 2 C^s (1 + R^s + o(R^s)).

Consequently the detuning exponent β_s=−log_3(ρ_s)/s satisfies

    s β_s = 1 − (2/log 3) C^s (1 + R^s + o(R^s)).

This pins the high-moment approach to the rare resonant-grid limit, including the leading correction to the correction. It concerns the fixed Cantor phase law, not an unrestricted Erdős #367 product theorem.

## Normalize the ternary transfer

Because the original cosine weight has period 1/2, use the coordinate twice the old circle coordinate. On x∈[−1/2,1/2] let the children be x/3,(x±1)/3, taken modulo 1 with absolute cosine weights. Put λ_s=3ρ_s and let H_s be the positive Perron eigenfunction normalized by H_s(0)=1. The finite even-moment matrix has nonnegative Fourier coefficients, hence H_s(x)≤1 and its degree is O(s). In particular |1−H_s(x)|≤O(s²x²), by summing its normalized nonnegative cosine coefficients. The previous one-step bound gives

    1 < λ_s ≤ 1+2(3/4)^(s/2).

The eigenfunction equation at zero is exact:

    λ_s−1 = 2·2^(−s) H_s(1/3).

So the whole question reduces to the Perron eigenfunction evaluated one step away from its maximizing phase.

## An elementary greedy-branch approximation

Write x_j=x/3^j, P_j=∏_(i=1)^j cos(πx/3^i)=F(x)/F(x_j). Iterate the eigenfunction equation along the greedy child x/3 for L steps, retaining all side branches:

    H_s(x)/F(x)^s
      = λ_s^(−L) H_s(x_L)/F(x_L)^s
        + Σ_(0≤j<L) λ_s^(−j−1)
          Σ_(ε=±1) [cos(π(x_j+ε)/3)/F(x_j)]^s H_s((x_j+ε)/3),

where absolute values may be put on cosines and the argument of H is taken modulo one. All quantities are nonnegative.

Uniformly for |x|≤4/9, the raw side ratio is bounded above by

    θ = cos(5π/27)/F(4/9) < 0.95.

Indeed F(4/9)≥1−π²(4/9)²/16 by the product and cosine inequalities; the bound is comfortably below one. Take L=s. The main term is 1+O(s(3/4)^(s/2)+s²3^(−2s)), by the one-step estimate, H_s(0)=1, and the rapidly convergent cosine product. The side sum contributes O(s θ^s). Thus uniformly on this interval

    H_s(x)/F(x)^s = 1+O(s θ^s)

(enlarge θ if needed, still strictly below one). At x=1/3, the exact zero equation therefore yields λ_s−1∼2 C^s, sharpening the earlier upper bound exponentially.

## Isolate the next excursion

Revisit the same expansion at x=1/3. Its main term is now 1+O(s C^s+s²3^(−2s)), using the just-proved estimate of λ_s−1. This error is o(R^s), since C<R. The j=0 side branch x'=-2/9 contributes

    λ_s^(-1) [cos(2π/9) F(2/9)/F(1/3)]^s
         (1+O(sθ^s))
      = R^s (1+o(1)).

It is the unique largest side branch. The other j=0 side branch x'=4/9 contributes (F(4/3)/F(1/3))^s(1+o(1)), whose base is 0.1641558776... . For every j≥1, |x_j|≤1/9; since H_s≤1 the side ratio is at most

    cos(8π/27)/F(1/9) = 0.6017329138... < R.

There are only O(s) of these before the chosen truncation; all their contributions are o(R^s). Thus H_s(1/3)/F(1/3)^s=1+R^s+o(R^s). Substitute in the exact zero equation. The logarithmic formula for β_s follows since the squared leading term C^(2s) is smaller than C^s R^s.

The numerical inequalities in this argument can all be replaced by simple rational bounds using the cosine Taylor inequalities and tail product bound 1−Σ (πx/3^j)²/2. For example R is between 0.79 and 0.81, the later side ratio below 0.61, and C below 0.47. No numerical eigenvalue estimate enters the proof.

## Replay of indicative finite ratios

Use the original finite cosine matrix, with nonnegative Laurent coefficients c_j=4^(-m)binom(2m,m+j). Numerical power iteration gives (λ_s−1)/(2 C^s) approximately 1.1070, 1.02646, 1.01061, 1.00427 for m=5,8,10,12. These agree with the second excursion scale R^(2m). At m≈20 standard double-precision subtraction begins to lose the signal; the exact eigenfunction identity avoids assuming that rounded λ_s−1 is reliable.

Three independent archive lenses: [Zeckendorf resonance](../04-computation/fibonacci_resonance_deep.py) (a greedy branch plus a local forbidden alternative); [the earlier Cantor ternary transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/6fea9d617f4faace8b90b97bd5cb40d20234b6f7/abstract-concepts/pell-cantor-detuning-ternary-transfer-strict-exponent.md) (keep the digit state); [the odd dyadic/ternary comparison](../07-reflections/supersingularity-triples.md) (different radix returns have different product phases). Here the two excursions are determined analytically rather than by a numerical analogy.
