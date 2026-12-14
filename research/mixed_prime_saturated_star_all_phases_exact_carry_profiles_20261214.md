# Every saturated star phase has a canonical carry profile

Gauss’s [phase-one barrier](https://github.com/eliottcassidy2000/math/blob/be4788b97a1d499b0852a61e6e7a7d14e88ba809/research/mixed_prime_saturated_star_quadratic_phase_one_barrier_20261214.md) extends to **every full-denominator phase**, with exact rigidity of the sorted multiplier profile, not only its leading cost. This concerns saturated one-block singleton stars, not the true conductor.

Let t≥3, D=2^(t−1), and take a bank of t distinct primes p in [M,M+W], all congruent to 1 modulo D, with W≤M/t³. For an odd phase numerator k modulo D, let β_j∈{0,1} be the D-modular binary digits of −1−k at positions j=1,...,t−1 (position j has weight 2^(j−1)). Put

    m_i = 1 + sum_(j≤min(i,t−1)) β_j    (1≤i≤t).

Every least saturated star at phase k/D has exactly this sorted multiplier tuple, and its cost is

    M [sum_i m_i + (1/D) sum_(i<t) 2^(i−1) m_i] + O(W t²).

The remaining optimization is only the assignment of actual primes to the multiplier positions. The stated error holds for any such assignment. In particular the thin-window error is O(M/t), uniformly in all odd phases.

## Carries decrease physical cost, not just multiplier mass

Use the saturated-tail formula in the source: after any necessary simultaneous reversal, phases with an odd numerator force the contributing sign class to include the whole bank. For sorted shift weights w_i with maximum w_t, take the smallest saturated center c=Σw_i−w_t. The exact cost is Σw_i+D^(−1)Σ_(i<t)2^(i−1)w_i. It is strictly increasing in the sorted weights coordinatewise.

The proposed binary construction gives an upper bound less than t²M: m_i≤t, the sum of its multipliers is at most t(t+1)/2, and the fractional tail contributes less than t(M+W); the resulting inequality is strict for t≥4, and direct substitution (odd phase means β_1=0) handles t=3. Thus any optimal star has each multiplier below t² (cost is at least its total weight), so the narrow prime window forces sorting by multipliers, with actual primes breaking ties. Write d_1=m_1−1 and d_j=m_j−m_(j−1) afterwards. Using p≡1 modulo D, its phase is −1−Σ_(j<t)2^(j−1)d_j modulo D.

If d_j≥2 for j<t−1, replace two units of d_j by one unit of d_(j+1). This keeps the phase, lowers the multiplier at index j by two, and lowers every subsequent multiplier by one. At j=t−1 the pair can be deleted outright. Any d_t>0 can also be erased with no phase change. Crucially, keep the actual prime assignment during a carry: each individual shift weight weakly decreases and at least one strictly decreases, so all order statistics weakly decrease, with a strict decrease in the sum. If multipliers tie after carrying, re-sort by the actual prime; the nondecreasing integer multiplier list is still exactly the new list, so the phase formula remains valid. The saturated cost strictly decreases. Hence every optimum has d_t=0 and d_j∈{0,1}, forcing the binary digits and proving rigidity. Evaluating the cost with all primes replaced by M incurs at most W times the combined coefficient mass, which is O(t²).

## Typical phases versus the worst phase

A uniformly chosen odd phase has β_1=0 and independent fair bits β_2,...,β_(t−1). The base multiplier mass is

    t + sum_(j=2)^(t−1) (t−j+1) β_j.

Its expectation is (t²+3t−2)/4 and its variance is (1/4) Σ_(a=2)^(t−1) a² = t³/12+O(t²). The saturated extra term is O(tM), so typical phase minima are concentrated around t²M/4 on the leading scale (e.g. by Chebyshev), whereas the phase-one extremum is near t²M/2. This quantifies phase diversity for the saturated construction only. The other recent results on the much cheaper first full denominator and Gaussian minimum concern an unsaturated optimization and do not contradict the quadratic cost distribution here.
