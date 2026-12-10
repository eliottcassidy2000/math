# A Poisson process at the nearest-prime edge of the critical totient tail

Use the setup of [the critical prime-tail saddle calculation](https://github.com/eliottcassidy2000/math/blob/a8d1ec250426452df2765dba4aa55b2dd63f9290/05-knowledge/results/erdos50_critical_tail_saddle_erdos_20261210.md). For independent B_p of mean 1/p, let X_P=Σ_(p>P) b_p B_p, b_p=−P log(1−1/p), m=C log P/log log P, and let u_* solve K'(u_*)=m for the cumulant K. Uniformly over C in a fixed compact positive interval, condition on X_P≥m. On the finer scale

    r_p=m u_* (p/P−1),

the selected primes converge on bounded intervals to a rate-one Poisson process. Jointly, the rescaled overshoot u_*(X_P−m) converges to an independent unit exponential. In particular, if p_min is the least selected prime greater than P, the two variables

    m u_*(p_min/P−1),     u_*(X_P−m)

converge jointly to independent unit exponentials. The previous exponential location profile describes a band containing a number of selections of order m; the nearest-prime statistic probes a window smaller by a factor m.

## Under the saddlepoint tilt

Write P_* for the exponential tilt at u_*. Selection probabilities are q_p=e^(u_* b_p)/(p−1+e^(u_* b_p)), independently. For bounded r_p, b_p=1+O(1/(m u_*)+P^(−1)), hence q_p∼e^(u_*)/P uniformly there. By the effective PNT from the saddle note, the number of primes in any fixed r-interval [a,b] is asymptotic to (b−a)P/(m u_* log P). The error from PNT is negligible even in this shorter interval, whose relative width is of order 1/log P. As e^(u_*)∼m u_* log P, the sum of q_p on [a,b] tends to b−a and the maximum q_p tends to zero. Product generating functions then give independent Poisson counts for any finite collection of disjoint r-intervals.

## Conditioning does not disturb the small window

Delete the primes in the union of the bounded intervals and let S be the sum of their selected b_p weights. Write T=X_P−S and let μ_T, σ_T be the mean and standard deviation of T under P_*. Under this tilt S and T are independent, μ_T=m−O(1), and σ_T∼√m. The aggregate deleted tilted mean and the first four cumulant contributions of the deletion are O(1).

For T, the uniform O(m^(−1)) Edgeworth CDF error proved for X_P in the saddle calculation still holds with its own mean, variance and third cumulant. Here are the two ingredients affected by deletion. The small-frequency expansion keeps fourth-order error O(m t⁴) and the same variance bounds. For the high-frequency damping, use the intact band 1≤u_*(1−P/p)≤2 instead of the earlier band from 0 to 1. It is disjoint from every bounded r-window for large P. The modulus of the normalized integral of exp(it b_p) on this unit band has the same sinc bound, since the shift of the interval only introduces a phase of modulus one. The PNT error and the characteristic-function smoothing estimates are unchanged in order. In particular the result applies uniformly in the point on the CDF.

For a fixed a≥0 and a realized local weight S=s, the factor converting P_* to the original conditional law is proportional to

    J_a(s)=E_*[exp(−u_*(s+T−m)) 1_{u_*(s+T−m)>a}].

Integrate the Gaussian-plus-Edgeworth comparison against this exponential step. Its total variation is at most 2e^(−a), so the CDF error contributes O(1/m). The smooth integrand has density O(1/√m) in raw coordinates, giving J_a(s)≪1/(u_*√m) uniformly even for unbounded s. Uniformly over bounded s its integration point differs from μ_T by O(1), and the 1/u_* window therefore samples the center of the normal density. This yields

    J_a(s) ∼ e^(−a)/(u_*√(2πm))

uniformly for bounded s. The same holds with a nonstrict inequality since the CDF comparison bounds every atom by O(1/m).

For any event E depending only on the bounded r-window, the joint conditional probability of E and overshoot>a is E_*[1_E J_a(S)]/E_*[J_0(S)]. The local counts are tight under P_*, hence so is S, since all b_p in the window are bounded. Truncate S to a fixed bounded set, use the asymptotic there, and remove the truncation using the uniform upper bound. The resulting joint probability differs from e^(−a)P_*(E) by o(1), even for a sequence of window events. This proves the Poisson-and-overshoot assertion. For the least selected prime, the event r_(p_min)>b is exactly zero points in [0,b] and has limiting probability e^(−b).

This is an assertion about the independent prime-tail model in Erdős #50, not a pointwise derivative result for the full distribution.
