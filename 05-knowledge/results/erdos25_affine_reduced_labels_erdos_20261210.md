# Erdős #25: recenter first, then compress reduced residue labels

2026-12-10. **Status: proved** restricted logarithmic-density theorem for [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). Neither a solution of the unrestricted problem nor a natural-density claim.

At a cutoff X choose a rational center a/b in lowest terms, b≥1, and take the active rules a_i mod m_i with m_i≤X. Define

    g_i' = gcd(b a_i−a, b m_i),
    e_i' = b m_i/g_i',
    E = lcm(b, all active e_i').

Suppose along cutoffs X_j with log X_(j+1)/log X_j→1 one can choose centers satisfying

    log(2+|a|/b)=o(log X),
    log E=o(sqrt(log log X)).

Then the delayed union has logarithmic density, equal to the Haar mass of the full undelayed union. The centers need not represent a common solution of the congruences, and the original reduced label lcm can be much larger than E. There is also a thin-support range E≤(log X)^δ for sufficiently small absolute δ>0, if the primes outside E dividing the active transformed gcds g_i' have reciprocal sum at most ε log log X for a sufficiently small absolute ε>0. Either range can be used on the sequence.

## 1. The affine transformation creates one marked phase

Let A_X be the active undelayed union. Under t=b n−a its image is the undelayed union A'_X of classes b a_i−a mod b m_i. This is an exact affine image, not merely a containing union: each transformed congruence already forces t≡−a mod b. The pushforward of Haar measure under n↦b n−a is Haar conditioned on that class, so ν(A'_X)=ν(A_X)/b.

Discard n≤Z=(2+|a|/b) exp(sqrt(log X)); this costs o(log X) harmonic mass, uniformly over the union. For n>Z, t>0 and 1/n≤(1+o(1)) b/t since |a|/(bn)=o(1). Also t≤Y=bX+|a| and log Y/log X=1+o(1), using b≤E. Therefore it suffices to bound the harmonic count of A'_X up to Y, multiplied by b/log Y. The original delay was only relaxed upward; finite sets of rules will yield the matching lower bound.

## 2. Sum only the charts belonging to the marked phase

Use the [reduced-label charts](erdos25_growing_label_charts_erdos_20261210.md) for A'_X modulo E: t=d u, d supported on primes dividing E, and u≡r mod E with r a unit. The chart is the class d r mod dE of Haar weight τ=1/(dE). On it A'_X is the restriction of a multiples union U_{d,r} in u, with generators coprime to E, of conditional Haar mass w_{d,r}. Since b|E, the phase condition is exactly d r≡−a mod b. Only those charts can contribute and their weights sum to **1/b**, not 1; also Σ τ w_{d,r}=ν(A_X)/b. In the thin-support case the primes used by the generators in every chart belong to the specified primes outside E dividing transformed gcds.

For d≤Y and y=Y/d with log y>sqrt(log Y), apply the [uniform phase comparison](erdos25_uniform_harmonic_reservoir_erdos_20261210.md). Here log log y≥(log log Y)/2, so the normalized chart bound is w_{d,r}+o(1) uniformly. In the thin-support range the [spectator-prime bound](erdos25_spectator_prime_phases_erdos_20261210.md) gives (1+O(1/log log Y)) w_{d,r} instead. For the remaining d≤Y with log y≤sqrt(log Y), drop the phase and apply the coefficient-one coprime harmonic inequality, which bounds the chart numerator normalized by E/log Y by

    (E/log Y) (1+log y) w_{d,r} ≤ w_{d,r}.

The shorter harmonic window pays for the whole loss of phase. Multiplying the large-y normalized bound by log y/log Y≤1 and giving each chart its exact weight τ, we obtain

    (b/log Y) Σ_{t≤Y,t∈A'_X} 1/t ≤ ν(A_X)+o(1).

In the thin-support phase step, E≤(log y)^η and the reciprocal allowance is ≫ε log log X once δ,ε are chosen appropriately. The ordinary absolute-error step costs b·Σ τ·o(1)=o(1); no b factor is lost. This is the part that allows the rational denominator and the residual label modulus to grow together.

Returning to n proves the upper bound for the delayed union. For a fixed finite subfamily delays change only finitely many integers, hence give the corresponding periodic Haar mass as a lower limit. Take the increasing union of finite sets of rules, then extend from the log-dense cutoffs by monotonicity of the harmonic numerator.

## 3. Noncoherent stages of divergent reciprocal sum

For a concrete family, choose positive integers T_j tending to infinity, with T_j congruent to T_(j−1) modulo every previous modulus. This is possible by adding a large multiple of their lcm at each step. After choosing T_j, choose a finite fresh batch of odd prime q so large that log(2+T_j)/log q≤1/j, all its moduli exceed those of the preceding stage, and the batch reciprocal sum is at least 1 (the prime reciprocal series diverges). For each such q insert

    T_j+q mod 2q,    T_j mod 4q.

The two congruences for a single q are inconsistent modulo their common divisor 2q, so even that pair has no common center solving all rules. Yet at any cutoff in stage j, translate by T_j. All active rules, old and new, have translated reduced labels in {1,2}; the growing-center cost is subpower by construction. The full reciprocal sum diverges. At first activation for any sufficiently large q, the original reduced label is divisible by q because 0<T_j<q. The same large-q obstruction holds after subtracting any fixed rational location with fixed denominator: q eventually exceeds the nonzero absolute numerator of its difference from T_j. Thus neither unrecentered bounded labels nor exact moving coherence describe the example.

The mechanism is to keep the one affine-image phase separate from the remaining divisibility read. This combines the earlier [moving-center harmonic comparison](erdos25_subpower_moving_centers_erdos_20261210.md) with reduced-label charts. The [marked chart interpolation and its missing third reading](https://github.com/eliottcassidy2000/math/commit/a4e3d62cadef7fd47e734b5992a20d37b1671fd6) is related repository provenance, not a proof dependency. Families with no subpower recentering that makes the reduced lcm sufficiently small remain outside the argument.
