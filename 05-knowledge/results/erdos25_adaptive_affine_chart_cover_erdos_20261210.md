# Erdős #25: different affine centers in disjoint congruence charts

2026-12-10. **Status: proved** adaptive upper bound and restricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). No general resolution or ordinary-density claim.

At cutoff X let A_X be the undelayed union of the active rules. Cover it by finitely many pairwise disjoint congruence charts C_j={n≡r_j mod P_j}. They may depend on X; their moduli need not be equal. On each C_j choose its own rational center a_j/b_j in lowest terms and budget E_j divisible by b_j P_j. First intersect A_X with C_j (each nonempty intersection of rules is a congruence class); then take its [least rounded envelope](erdos25_minimal_rounded_envelope_erdos_20261210.md) at that center and budget, calling the result V_j.

Suppose, uniformly over the chosen charts, that

    max_j log(2+|a_j|/b_j)=o(log X),
    max_j log E_j=o(sqrt(log log X)).

Then the normalized harmonic mass of the delayed union up to X is at most Σ_j ν(V_j)+o(1). The uniform error does not grow with the number of charts or with a common lcm of the E_j. Along log-dense cutoffs this proves the expected logarithmic density if Σ_j ν(V_j)−ν(A_X)→0. One can instead use E_j≤(log X)^δ when each chart with that larger allowance has sufficiently thin transformed rounded gcd support as in the [spectator theorem](erdos25_affine_reduced_labels_erdos_20261210.md).

## Proof: preserve the chart, then use its true weight

Each input class after the intersection has modulus divisible by P_j. Transform z=b_j n−a_j. The new input modulus is divisible by b_j P_j. Rounding takes the gcd of this modulus and E_j times its residue, so the rounded modulus still contains b_j P_j. In particular V_j⊂C_j. Its transformed image V'_j is entirely in the marked phase z≡b_j r_j−a_j mod b_j P_j and ν(V'_j)=ν(V_j)/b_j.

Choose a single initial threshold Z=(2+max_j |a_j|/b_j) exp(sqrt(log X)). All n≤Z cost o(log X) harmonic mass **once**, regardless of chart count. Above this threshold, uniformly, 1/n≤(1+o(1)) b_j/z with z>0 and z≤Y_j=b_j X+|a_j|. We have log Y_j/log X=1+o(1) uniformly, since b_j≤E_j.

Decompose z=d u in chart j by valuations on primes of E_j and one unit phase u≡s mod E_j. These subcharts carry Haar weight 1/(d E_j), as in the [growing-label chart calculation](erdos25_growing_label_charts_erdos_20261210.md). Because b_j P_j|E_j, each subchart lies wholly inside or outside the marked affine phase. The retained weights sum to exactly 1/(b_j P_j). In retained subcharts V'_j is a unit phase of a multiples union. The [affine cutoff proof](erdos25_affine_reduced_labels_erdos_20261210.md) bounds the normalized harmonic mass in each such subchart by its conditional Haar probability plus o(1), uniformly after the factor 1/(dE_j); use its short-window argument if Y_j/d has log below sqrt(log Y_j). The error is consequently o(1)/(b_j P_j) on V'_j, not a separate o(1) per original chart. Multiplying back by b_j gives

    (1/log X) Σ_{n≤X,n∈V_j} 1/n   summed over n>Z
        ≤ (1+o(1)) ν(V_j) + o(1)/P_j.

Pairwise disjointness gives Σ_j 1/P_j≤1, so summing charges only o(1) total and Σ_j ν(V_j)≤1. This proves the upper bound. Every finite original subsystem still gives its undelayed Haar mass as a lower limit, and monotonicity interpolates the log-dense cutoffs.

## Two charts can beat every single exact center

Choose even T_j increasing with each T_j congruent to T_(j−1) modulo all previous moduli. At stage j take a finite fresh batch of odd primes q with reciprocal sum at least one, all chosen so large that log(2+T_j)/log q≤1/j and their moduli exceed those from earlier stages. For each q include

    T_j mod 2q   in the even chart,
    T_j+1 mod 4q in the odd chart.

The two charts have exact moving centers T_j and T_j+1 with budget 2, so their envelope excess is zero and the reciprocal sum of original moduli diverges. In contrast, as soon as the two classes for q have activated, the [exact common-origin budget](erdos25_affine_crt_height_erdos_20261210.md) is divisible by 2q, because their residue difference is 1 modulo their shared divisor 2q. Thus near arbitrarily large activation stages a single exact center cannot satisfy the small-label bound, independently of its height. This comparison does not rule out a single center using a nonzero rounding gap.

The marked phase must be retained before switching origins. The [recent CRT splitting of short-vector generation](https://github.com/eliottcassidy2000/math/commit/7854c71af7668993fa60ed71b208c55385f0e770) and the [historical tournament path tiling decomposition](https://github.com/eliottcassidy2000/math/commit/54f9ed0597b40be88a8393452c94eeee89c3fa9c) are related prompts: isolate disjoint visible pieces before estimating their local representations. Neither is a mathematical dependency. The hard remaining question is whether arbitrary rule families admit such low-excess partitions and budgets, or require a different method.
