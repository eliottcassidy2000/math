# The observable Kummer maximum extends to a power of log X

Extend the [outer-mark edge theorem](https://github.com/eliottcassidy2000/math/commit/43a70bd6cbcad6eac97f73ccb9be56e669f15f78). Let p be drawn from [X,2X], p≡5 mod 8, and condition on its high actual-failure budget B≥u. Suppose we are in the fixed-positive-α saddle regime or the moving α=β/log z saddle regime with a fixed strict log-power margin in the arithmetic moment transfer, and the corresponding prefactor holds. For H=(log X)^(1/400) and any prescribed R, choose a fixed J large enough. Then

    Pr(there is q | I(p), q prime in (z^J,H] | B≥u) = O(z^(−R)).

Consequently a proved maximum/Poisson law at a sufficiently large polynomial cutoff z^J also holds at cutoff H. No assertion about the global maximum is needed.

## Pin one extra prime before summing the positive moment

For t the exact model saddle and a_d the usual squarefree product of exp(t w_q)−1, the exact unnormalized tilted mass marked at q is

    exp(t w_q) sum_(d coprime to q) a_d Pr(qd|I(p)).

This places q outside the moment expansion rather than trying to add a constant score simultaneously at every prime up to H. In the part d≤H, qd≤H² is still inside the small Kummer Chebotarev range. Thus the term is at most (1+o(1)) exp(K(t)) exp(t w_q)/[q(q−1)]. Summing over q>z^J gives an arbitrarily large inverse power of z by making J large. For fixed α>0 the score exp(t w_q) is bounded there if J>1; for moving α=β/log z its global maximum is at most a fixed power of z.

For d>H and qd≤X^(1/3), use conditional incidence O(1/φ(qd))=O(1/[q φ(d)]) with a uniform constant. Since qd is an eligibility condition, Brun–Titchmarsh suffices. The same Rankin product bound on d as in the arithmetic saddle argument gives the relative error exp(−c log log X) times a subleading score factor for fixed α, or exp(−c log log X/log z+o(log log X/log z)) in the moving regime. Here the log cutoff H replaces the former larger cutoff D, which changes only the constant in the Rankin saving; a fixed strict margin allows it. Retain the multiplier exp(t w_q)/q. Its sum over q≤H is at most a fixed power of z times log H (or bounded-score log H in the fixed-α case), far smaller than the inverse Rankin saving. For qd>X^(1/3), the integer-incidence bound is O(log X/(qd)), and d>X^(1/4) because q≤H. The corresponding Rankin saving is stronger; the same outside q multiplier is summable at the required accuracy.

Normalize the unmarked tilted moment by exp(K(t)). The union bound therefore proves probability O(z^(−R')) for any prescribed exponent R' under the arithmetic tilt. Undoing the tilt with hard threshold B≥u increases such a bound by at most O(tσ) via the saddle prefactor. This is polynomial in z in the stated regimes, so choose R' larger than R. No deterministic bound on the tail's number of marks, and no Artin empty-fibre estimate, is used.
