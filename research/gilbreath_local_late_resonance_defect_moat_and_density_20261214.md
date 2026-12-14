# Positive fold cells force nearby late phase defects

[Cauchy's timed coarse-difference budget](https://github.com/eliottcassidy2000/math/blob/76b58ceab509155723c3b8f7fc13505afea6a0fb/research/gilbreath_resonant_defect_budget_by_comparison_row_20261214.md) discounts an error by each later resonance. Localize it at each terminal position and then sum the exceptions rather than spending the mass of the whole prime band at each position.

In a depth-r trapezoid, fix on each comparison row one reference sign pattern, constant or alternating. Gauge them as in Cauchy's construction: terminal row nonnegative and the nominal factors are S−s_j with s_j=±1. A resonance is s_j=1. Assume at least two. Call a defect late if its row is the penultimate resonance or later; ties cost nothing. Write U for the mass of the input row, D for the number of late defect gates, and P for the number of positive terminal cells. Then
```
P² ≪_r U(D+1).
```
More locally, for integer q≥1 and a terminal cell x away from the ends, if no late defect lies within k(q−1)+r indices of x (k is the total number of resonances), that cell's height is at most C_r/q² times the input mass within the same radius. This is deterministic and applies even with arbitrary early defects.

## Local proof

Put M=k(q−1), Q=1+S+…+S^(q−1). In the coarse identity sum only the translates starting at i=x−M,…,x. All coefficients of Q^k are nonnegative; the single terminal height y_r(x) is counted with total coefficient q^k. The initial coarse filter has ℓ¹ norm at most 2^r. Error row j enters through a filter of norm at most 2^(r−j)q^(k_j), where k_j counts the resonances up through j. Its support is contained in the input interval [x−M,x+M+r] after accounting for its own j-step cone. Thus every term is genuinely local.

If there are no late errors in the local interval, every remaining error has k_j≤k−2. The error at a gate has absolute value at most twice that gate's output height. The sum of a local height row is at most 2^j times the mass in its input region, from |a−b|≤a+b. After dividing by q^k, the initial and every early error term are therefore bounded by C_r/q² times the local input mass. This proves the pointwise statement.

To count positives, discard the O_r(q) endpoint columns and the O_r(qD) columns close to late defects. A remaining positive integer cell needs local input mass at least q²/C_r. Each original input contributes to at most O_r(q) such windows, so there are O_r(U/q) remaining positions. Therefore
```
P ≪_r U/q + q(D+1).
```
Choose an integer q comparable to sqrt(U/(D+1)) if this is ≥1. Otherwise use P≤2^r U, which gives the same squared bound. If U=0 the assertion is trivial.

## An actual-prime density consequence at fixed depth

Fix starting depth h and a prime-rank band [N^u,N^v] with u<v. For *any* four reference phases on the next comparisons, some prefix r≤4 has at least two resonances: among five cumulative phase bits one occurs three times, and end at its third occurrence. The [fixed-row zero sieve](https://github.com/eliottcassidy2000/math/blob/283effad212caf607bceb704153684786978caa8/research/weil_gilbreath_fixed_depth_uniform_large_modulus_divisibility_sieve_20261214.md) gives o(N^v) literal zeros at each possible terminal depth h+r on this band. Indeed the physical prime interval has length of order N^v log N and prime size of the same order, so apply the fixed-depth estimate to that interval (split into a bounded number of comparable scales, or discard the first half of the rank band). Hence P≫N^v. Meanwhile U≪_h N^v log N since a height in row h is at most the sum of its h+1 input half-gaps. The deterministic inequality yields **D≫_h N^v/log N** late defect gates against the selected global phase chart. The subset of four comparisons counted may depend on the reference phases. This counts mismatches to the reference, not adjacent changes of the actual diamond sign, and it does not force a defect at a nominated wall address.

At starting depths h≤N^(v−δ) the positive-cell proximity statement alone still gives distance O(N^(v−δ/2) sqrt(log N)) to a late defect for every interior positive output of a selected resonant prefix. It only needs the crude input mass U≪(h+1)N^v log N. No growing-depth density of positive cells is asserted here.

Archive transfers: [shared-tail histograms from squared energy](https://github.com/eliottcassidy2000/math/blob/2aaf5998d70ebbdb2e62dcd172d50d1a34373a03/research/gilbreath_fold_squared_pair_energy_exact_sparse_tomography_20261214.md) suggests localizing by threshold rather than charging all candidates together; [the first-two-row curvature count](https://github.com/eliottcassidy2000/math/blob/328f0a7cf000252ef7d83a0561ed48af2fcac843/research/gilbreath_first_two_rows_quantitative_prime_curvature_floor_20261214.md) distinguishes genuine changes from reference mismatches; [the joint newest-gap sieve](https://github.com/eliottcassidy2000/math/blob/89125c95949668af60084c870aca7a1992f313dc/research/gilbreath_actual_prime_fixed_depth_joint_divisibility_sieve_20261214.md) keeps positivity and literal zero estimates separate. The growing wall and its fixed-small-modulus constraints remain open.
