# Eventual exact depth-tail formula: logarithmic guard buffer suffices

2026-12-26. The [finite high-forest optimizer](https://github.com/eliottcassidy2000/math/commit/5e96fb40c351f0a628ebd8646613d264aabf931e) closes arbitrary-clock finite periodic depth density algorithmically. Here we close a large subdomain in elementary closed form and make the [large-guard asymptotic](https://github.com/eliottcassidy2000/each-problem/commit/73e8c09c9d3122cb97bb5d6e262fda914d10023a) exact after a logarithmic buffer.

Use one nonunit odd orbit of size ℓ≥2. Put k=d−1 for target depth d≥2. With one reserved root phase 0, the earliest possible k nonroot arrivals from phase p∈{1,...,ℓ−1} take
    t(p)=k+floor((k+ℓ−1−p)/(ℓ−1)).
Write B_(a,d)(ℓ) for its optimal numerator (density multiplied by 2^a m). Then

    B_(a,d)(ℓ) = Σ_(p=1)^(ℓ−1) max(0,2^(a−t(p))−1)            (1)

holds in either of these regimes:
* d≥ℓ, for every a;
* 2≤d≤ℓ−1 and a≥d+ceil(log2(ℓ−d+1)).

In (1) a term with a<t(p) is defined as zero. In the second regime every t(p)≤d<a, so the large-guard upper-minus-loss expression becomes exactly
    [B_(a,d)(ℓ)/(2^a m)] =
        (1/m) Σ_p 2^(−t(p)) − (ℓ−1)/(2^a m).
Together with d=1 (already exact for every a) and the finite optimizer for the small intermediate guards, this gives an explicit eventual cutoff with no asymptotic uncertainty. No assertion the cutoff is minimal.

## 1. Lower construction and common baseline

Reserve phase0 for root and make every nonzero high phase a depth-one color, whose clock jumps to root. For v<a, use distinct (phase,exact valuation) colors and jump at each macro boundary to the next nonzero phase if possible before the first odd step, otherwise wait v+1 to hit the units. This is the construction giving the previous asymptotic lower bound. For d≥2 the high lanes contribute zero, and all low-depth eligibility is exactly v≥t(p). Count low dyadic residues with t(p)≤v<a: there are max(0,2^(a−t(p))−1), proving attainability of the right side of (1).

Conversely every actual periodic factor has some high phase that is a full root fiber. Rotate it to0. Even if there are additional roots, any depth≥d low state must have v≥t(p) because all first k macro arrivals are at distinct physical times avoiding phase0 and before the first odd step. Thus the low mass of ANY chart is bounded above by the same baseline independently at every phase. Any potential gain over (1) must come from its eligible **high** phases (one dyadic residue per phase).

## 2. Charge each extra high slot to forced low-lane losses

Use the high-forest model (or the literal actual clock durations, without reducing them). If d≥ℓ, any high transient path visits at most ℓ−1 distinct nonroot phases, so no gain is possible, proving (1) for all a.

Otherwise d≤ℓ−1. For each high phase q of depth≥d, follow its high-lane forest to the unique ancestor p of depth d−1. Group all such q by p; write N_p for group size. The total eligible high count is Σ N_p. Each associated q reaches p by a positive physical duration T_q along intermediate nonroot macro edges, all even on sufficiently high lifts. Distinct starting phases q give distinct durations T_q, since q≡p+T_q (mod ℓ). Therefore max_q T_q≥N_p. Also N_p≤ℓ−d: p and its ancestors give d−1 nonroot phases and one root excluded from the group.

Every target at phase p of valuation ≥max(0,a−max T_q) must carry p's high color by literal inverse halving from the chosen high ancestor; its depth is d−1 and hence it fails the target ≥d. Since the group path remains nonroot throughout, T_q≤a by testing valuation-a starting representatives (otherwise an odd step inevitably enters root before the p landing). Put w=a−max T_q≥0. Relative to the phase-p low baseline, this forced group loses at least

    number of low dyadic residues with max(w,t(p))≤v<a
      = 2^( min(a−w, a−t(p)) ) −1

provided a≥t(p). Under d≤ℓ−1 we have t(p)≤d because k≤ℓ−2. If a≥d+ceil(log2(ℓ−d+1)), then
    a−t(p)≥ceil(log2(ℓ−d+1)),   a−w=max T_q≥N_p.
Both imply 2^(min(...))−1≥N_p (using 2^N−1≥N). Thus forced missing eligible low slots at phase p pay for ALL its assigned extra high slots, even if the high-state names merge. Different groups charge different phases p; no double counting. Summing proves no chart exceeds (1), which is attained by Section1.

This argument counts literal odd phases along each high return path. Counting only distinct labels would miss forced mergers and the exact compensating deficit.

## 3. Reproduction

The finite high-forest enumeration linked above tested ℓ=2,...,7 and a=0,...,6. Across all 83 (ℓ,a,d) cases in the two stated regimes (d≤a+1), the exact maximum agrees with (1). Outside the regimes equality need not hold: for ℓ=3,a=2,d=2 the maximum is2, risen above the low-star baseline1. The exact high-forest optimizer covers that case. A fixed odd modulus m is obtained by summing orbit numerators and dividing by 2^a m; for all its nonunit orbits choose the maximum of the relevant finite guard cutoffs.

Archive connections: [shared-address precision](https://github.com/eliottcassidy2000/math/commit/8d68667e00ee81d2897442dd692e81fe409846ac) distinguishes large typical support from rare forced rows; [actual packed leaves](https://github.com/eliottcassidy2000/math/commit/d091f267c59aff7beaeca9949cae37b72b610034) makes the high phase capacity explicit; [moment-tail decomposition](https://github.com/eliottcassidy2000/math/commit/eb365f33823562e249ac53b0e32b43e9775f7301) suggests charging losses at actual sources. This exact finite tail result concerns periodic variable clocks only and assumes no synchronization theorem or Collatz convergence.