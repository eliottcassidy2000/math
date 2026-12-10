# Erdős #25: a growing reduced-label modulus without a chart-count loss

2026-12-10. **Status: proved** restricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). The general conjecture remains open.

Let E_X be the least common multiple of e_i=m_i/gcd(a_i,m_i) over rules with m_i≤X (empty lcm 1). If there is a sequence X_j→∞ with log X_(j+1)/log X_j→1 such that

    log E_(X_j) = o(sqrt(log log X_j)),

the delayed union has logarithmic density equal to the Haar mass of the full undelayed union. There is no restriction on overlaps or on the primes, sizes, or reciprocal sum of the original m_i beyond this joint growth of their reduced labels. In particular the fixed bound from the [preceding result](erdos25_bounded_label_sieve_erdos_20261210.md) is unnecessary.

There is also a wider range for thin used-prime support. Put E=E_X, L=log log X, and let S_X be the primes outside E dividing any active gcd(a_i,m_i). If E≤(log X)^δ for a sufficiently small absolute δ>0, and Σ_{p∈S_X,p≤X}1/p≤ε L for sufficiently small absolute ε>0, the same conclusion holds when these conditions hold on the sequence. Only primes *outside* E enter this sparsity condition.

## 1. Exact weights rather than a bound on the number of charts

At one cutoff X, let A_X be the finite undelayed union of the active rules. The delayed union up to X is contained in A_X. Write n=d u with d supported on primes of E and (u,E)=1. Given d and a unit residue r mod E for u, the [chart calculation](erdos25_bounded_label_sieve_erdos_20261210.md) represents A_X on this chart as u∈U_{d,r}, a union of multiples of moduli coprime to E. Use the undelayed version here; dropping the delay is valid for the upper bound and keeps the private generators supported outside E on S_X.

Let w_{d,r} be the conditional Haar probability of this multiples union in the chart. The chart n=d u, u≡r mod E is the single class n≡d r mod dE and hence has Haar mass 1/(dE). Both the harmonic and Haar coordinates use these weights: the former acquires 1/d in the change of variables, and the phase bound brings 1/E. Crucially,

    Σ_{d supported on E} Σ_{r mod E unit} 1/(dE)
      = (φ(E)/E) Π_{p|E}(1−1/p)^(−1) = 1.

Thus a uniform error for one normalized phase is charged only once, even as the number of phases grows without bound.

## 2. Discard large smooth parts, then use uniform mixing

The total normalized harmonic mass of d>sqrt(X) is at most

    (1+1/log X) Σ_{d>sqrt(X), d supported on E} 1/d
       ≤ (1+1/log X) X^(−1/4) Π_{p|E}(1−p^(−1/2))^(−1).

The last inequality is Rankin's bound using (d/sqrt(X))^(1/2)≥1. The Euler product is at most E^C for an absolute C: each factor is bounded by (1−2^(−1/2))^(−1) and there are at most log E/log 2 factors. The tail is o(1) in both ranges above.

For d≤sqrt(X), apply the [uniform harmonic reservoir inequality](erdos25_uniform_harmonic_reservoir_erdos_20261210.md) at Y=X/d≥sqrt(X). The hypothesis log E=o(sqrt(L)) gives, uniformly in all retained charts,

    (E/log Y) Σ_{u≤Y,u∈U_{d,r},u≡r mod E} 1/u ≤ w_{d,r}+o(1).

For the thin-support alternative use the [spectator-prime inequality](erdos25_spectator_prime_phases_erdos_20261210.md). Its prime interval lies below Y≤X, its reciprocal mass allowance is comparable to L, and E≤(log Y)^η for small enough δ. It gives the stronger upper bound (1+O(1/L)) w_{d,r}, even for arbitrarily rare charts.

Multiply by (log Y/log X)/(dE), which is at most 1/(dE), and sum over charts. The weighted mass Σ w_{d,r}/(dE) is ν(A_X), and the total error is o(1) by the exact weight identity and the Rankin bound. Consequently

    (1/log X) Σ_{n≤X hit by a delayed rule} 1/n ≤ ν(A_X)+o(1)

at the cutoffs under consideration. For every fixed finite subset of rules, delays affect finitely many integers and the resulting harmonic density is the corresponding Haar mass. These subsets increase to the full undelayed union, giving the matching liminf along all cutoffs. Finally log-dense cutoffs give the upper bound everywhere by the nondecreasing harmonic numerator and log X_(j+1)/log X_j→1.

For an example with unbounded labels, allow e=2^j for arbitrary j but require first activation log log m≥j^4 at level j. Then log E_X≤(log 2)(log log X)^(1/4), with no restrictions on the private factors at a level. If the supports outside 2 are uniformly thin in reciprocal prime mass, the spectator conclusion instead accommodates levels as large as a small constant times log log X.

The mechanism is conservation of chart mass, not a subperiod estimate for the original moduli. It is analogous to separating a shared scale from the intrinsic [ramified trace distance](https://github.com/eliottcassidy2000/math/commit/9f5d399e0b139c984336536c654ecbddafbf3fc0) rather than multiplying the worst coordinate cost by the degree. The distant [tournament path Fourier block decomposition](https://github.com/eliottcassidy2000/math/commit/f8ec56e47d3d92487ce20832788d592d2fc5132e) was another prompt to compute exact chart weights before aggregating. Neither analogy is a proof dependency. This argument does not control arbitrarily fast growth of the reduced lcm.

## Addendum: relative finite-cutoff bounds without discarding any charts

Write W=ν(A_X), L=log log X, and H for the normalized delayed harmonic mass up to X. The following two bounds keep the actual active union measure:

- Under the thin-support hypotheses above, with sufficiently small absolute δ,ε, one has **H≤(1+O(log(E+L)/L²))W**, with no additive error and no rarity constraint.
- For arbitrary support and E≤exp(sqrt(L)/2), one has **H≤(1+o(1)) W exp(O(K sqrt(log(2/W)/L)+K²/L))+exp(−cL)** for K=log(E+L) and W>0. More generally, whenever log²(2E) log(2/W)=o(L), this implies H≤(1+o(1))W by the variable-accuracy choice of reservoir detailed below. No individual lower bound on the conditional masses w_{d,r} is needed.

The common observation is that small dressed cutoffs Y=X/d do not need any phase mixing. If 1≤Y≤exp(sqrt(log X)), drop the phase restriction in the numerator but keep coprimality to E. By the coefficient-one coprime harmonic inequality, the resulting normalized numerator E/log X times the coprime U_{d,r} harmonic mass is at most

    (E/log X) w_{d,r}(1+log Y) ≤ w_{d,r}

for X large in either modulus range. The saving in log Y/log X pays the entire lost phase factor. Charts with d>X make no contribution. For larger Y we have log log Y≥L/2, so all phase parameters remain uniform.

In the thin-support case use Parmenides's thinner spectator bracket: on good flags take just one good k-subset selected from the flags independently of the fair bits, with k=ceil(C log(E+L)). The same separated-character sampling test supplies such a subset for sufficiently small δ, and its phase error is O((E+L)^(−2)). The length of the cutoff enlargement in log scale is now k/(log log Y)² instead of O(1/log log Y). Bad flags are still independent of membership and cost O(w_{d,r} exp(−cL)); the coprime normalization has negligible relative error. At all large Y this is a per-chart upper bound (1+O(log(E+L)/L²)) w_{d,r} after multiplication by log Y/log X≤1. Combining with the small-Y bound, the exact weights give the first assertion. This removes the Rankin remainder present if the deep d charts are simply dropped.

For arbitrary support use the penultimate, *unoptimized* Hölder inequality in the [relative hard-cutoff proof](erdos25_relative_hard_phase_erdos_20261210.md). With the same exponent p≥2 on all large-Y charts, their normalized contributions before weighting are bounded by

    (1+o(1)) exp(O(1/p + p K²/L)) w_{d,r}^(1−1/p) + exp(−cL).

This also majorizes the small-Y bound. The formula follows from the forced-cube likelihood ratio with reservoir size O(K), cutoff expansion, and unforced mean ≤(1+o(1)) w_{d,r}. The errors are uniform in Y in this range; chart weights still sum to 1. Jensen on those weights gives Σ w_{d,r}^(1−1/p)/(dE)≤W^(1−1/p). Optimize p only *after* averaging, taking p=max(2,sqrt(L log(2/W))/K). Optimizing separately on each chart is unnecessary and can impose a spurious individual rarity condition. For the improved qualitative statement, take k=ceil(C(log(2E)+v)) where v→∞ slowly and k² log(2/W)=o(L). Character and selection errors are then O(exp(−v)), and the same averaged Hölder bound has K replaced by log(2E)+v. The exceptional-flag error exp(−cL) is o(W), since log(2/W)=o(L). If W=0 the active union is empty.

The two endpoint treatments have different mechanisms: the bulk uses character mixing while the last range uses the length of its harmonic clock. This matches the distinction between bulk transport and separately treated boundary charts in the recent cyclotomic board discussion.
