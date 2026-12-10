# The critical pinned Pollock residue experiment: likelihood, entropy, and testing

This refines [Kaczynski's Gaussian total-variation transition](https://github.com/eliottcassidy2000/math/commit/fef3f625483578370774d0ba33f4432e5170cf12) for pinned five-tetrahedral repairs. It uses the short-band prime-modulus sieve and Euler's weighted product-energy bound there. These are statements about the local statistical experiment for a restricted family of integers; they do not establish Pollock universality.

Write R=√W, l=log log R, B=(log 3)√(3l), a=3 log 3−2. Fix t∈R, and assume log(R³/N)=a l+tB+o(B), equivalently t_N→t in Kaczynski's notation. Let μ_P be the law of D mod P, P a prime in [N,2N], for one uniformly chosen pinned representation in the window D≤PW, total index 5P, and distinct indices. The same conclusions below hold when μ_P is the law of a uniformly chosen distinct repair, choosing any one witness for its prime-factor mark.

A sample from μ_P comes from three integer coordinates x,y,z with 2D≡xyz mod P. Put Z_N=(Ω(|xyz|)−3l)/√(3l) for that sample (set it arbitrarily on the o(1) zero-product exceptions). Let U_P be uniform on F_P. In probability over prime centers, the law under μ_P satisfies
    (Z_N, B^−1 log[P μ_P(D mod P)]) ⇒ (Z,(Z−t)_+),  Z standard normal.
In particular the Kullback–Leibler divergence, in natural units, is
    D_KL(μ_P || U_P) = B [ φ(t)−t(1−Φ(t)) + o(1) ],
where φ and Φ are the standard normal density and distribution. At the exact critical center t=0, this is asymptotic to (log 3)√(3 log log N/(2π)). The total variation stays bounded (it tends to one half at t=0), but the average log likelihood diverges.

For any fixed s>0 there is also a sharp testing statement: among tests with false-positive probability at most exp(−sB) under U_P, the best true-positive probability under μ_P tends to 1−Φ(t+s). The exponent s shifts the threshold by exactly s, not by a multiple of the mass that already mixes.

## Two inequalities from the same product coordinates

Work first in the common parity ball in [the pinned coordinate note](shannon_pollock_pinned_prime_residue_threshold_20261210.md); remove the zero coordinates and index collisions. Its size is M≍R³. All slices below are *subprobability* measures of the same law, not laws normalized by their own mass.

For real v, let μ_{P,≤v} consist of samples with Z_N≤v. The sieve and weighted energy imply, with prime average E_P,
    E_P [P Σ_j μ_{P,≤v}(j)^2] ≤ 1+exp(B(v−t)+o(B)).
Indeed the weighted sum of squared integer product coefficients is ≪R³(log R)^−2 l^O(1). On this slice removing 3^−Ω costs at most exp(3l log 3+vB). Prime averaging the squared nonconstant Fourier coefficients costs O(N log log N/M²); the constant Fourier mode contributes at most one. The o(B) in this bound is independent of v, including variable v: the weight inequality holds for every cutoff and all other losses are fixed.

In the other direction, the residues from triples with (ω(|xyz|)−3l)/√(3l)≥v lie in a set A_{P,v} with
    |A_{P,v}|/P ≤ exp(B(t−v)+o(B)).
Indeed all signed integer products have magnitude O(R³), and Σ_{m≤CR³}3^ω(m)≪R³(log R)^2. Restricting to the specified prime-factor count and reducing modulo P can only reduce cardinality. By [Erdős–Kac](https://combinatorica.hu/~p_erdos/1940-12.pdf) on proportional coordinate boxes and then by box approximation, Z_N tends to a standard normal on the chamber. The normalization based on ω instead of Ω differs by o(1) in probability: shared prime divisors and extra powers have bounded mean on a containing box. The Turán–Kubilius second moment for Ω likewise gives E Z_N²=O(1) on that box and hence on the positive-volume chamber (apply it per coordinate and use Cauchy–Schwarz).

## The likelihood is a positive part, point by point in the prime-factor coordinate

Write L_P(j)=B^−1 log(Pμ_P(j)) on points of positive mass. For u>0, the set H={L_P>u} has uniform share at most exp(−Bu) by Markov under uniform. Cauchy–Schwarz then gives
    E_P μ_{P,≤v}(H) ≤ exp(−Bu/2)[1+exp(B(v−t)+o(B))]^(1/2).
Thus the contribution of samples Z_N≤v with L_P>max(0,v−t)+ε tends to zero. This bound controls the *full* μ_P likelihood even in a low slice: a large contribution from a different slice can affect only a set of sufficiently small uniform measure.

For v>t, on A_{P,v} the mass at likelihood L_P<v−t−ε is at most exp(B(v−t−ε))|A_{P,v}|/P=o(1). This bounds a high prime-factor slice from below, with ω interchangeable with Ω after an arbitrarily small shift. Also μ_P(L_P<−ε)≤exp(−Bε) for any P. Subdivide a fixed compact range of Z_N into intervals of mesh smaller than ε. Apply the two one-sided bounds on each interval, then let its outer endpoints tend to infinity. This proves L_P−(Z_N−t)_+→0 in sample probability, in prime density, which implies the joint limit.

For entropy one needs a tail bound, not just convergence in distribution. Take v=t+u/2 in the upper inequality. For u≫1,
    E_P μ_P(L_P>u) ≪ (1+u²)^−1 + exp(−Bu/2) + exp(−Bu/4+o(B)).
The first term is the bounded second moment of Z_N in the omitted slice. These estimates integrate uniformly on u≥U as U→∞; the negative tail has integral at most 1/B. Truncated expectations now converge in prime probability and the integrated tails vanish in prime mean. Thus B^−1 D_KL converges in prime probability to E[(Z−t)_+]=φ(t)−t(1−Φ(t)).

For the operational claim, reject uniform on {L_P≥s+ε}. Its false-positive rate is at most exp(−B(s+ε)), while its true-positive rate tends to Pr(Z>t+s+ε). Conversely any test of uniform mass ≤exp(−Bs) can extract at most exp(−Bε) mass from {L_P<s−ε}, even when randomized. The rest has limiting mass at most Pr(Z>t+s−ε). Let ε decrease to zero.

## Removing multiplicities

In the critical window R=N^(1/3+o(1)), the ball replacement costs O(1/R) in TV, the within-shell pair count costs O(R^−2/3 log^35 R), and the mean prime-center cross-shell cost is O(W² log N/N²) by [the pinned residue threshold](shannon_pollock_pinned_prime_residue_threshold_20261210.md). Thus outside o(1) of prime centers the total change is N^−c for some c>0. The entropy error is at most δ log P+h_2(δ) for TV distance δ, by coupling; this is o(B). For the joint law, couple the original tuple sample to one retained witness per distinct repair, losing at most the discarded fraction. Under either residue law, outside O(δ) sample mass, its ratio to the other is bounded away from zero and infinity (apply Markov to the pointwise probability difference relative to the sampled law). The normalized log likelihood is hence unchanged in sample probability. This proves all three statements for distinct repairs.
