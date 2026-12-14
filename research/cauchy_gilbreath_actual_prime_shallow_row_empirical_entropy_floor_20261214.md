# An empirical-entropy floor for shallow rows on actual consecutive primes

Let L=log X, U=log L, and fix 0<θ<1. Take k=⌊L^θ⌋ actual consecutive primes beginning at P in [X,2X]. Apply the adjacent absolute-difference operator D, without rescaling. For row d, let A_d be the number of **distinct integer heights**, H_d the empirical Shannon entropy in nats of those heights, and m=k−d the row length.

**Theorem.** For any fixed K>0 and ε>0, except for O(X L^(−1−ε/4)) starting primes, simultaneously for all integers 1≤d≤K U,
```
H_d/U + A_d/k + d log 2/U > 1−θ−ε.
```
The statement is vacuous at depths where the sign cost already exceeds its right side. No fixed gap cap or presumed independence of prime gaps is needed.

For example, for θ=1/2 and all depths through (log log X)/10, the empirical height entropy exceeds **0.14 log log X** on all but a vanishing fraction of prime starts. This is not entropy of an ensemble of primes or a prediction of a random automaton. It says the *actual height histogram inside one row* has to carry information. Unlike a lower bound on the mean height, it cannot be met by a single unusually large entry.

## Count three different costs

Temporarily keep only intervals where every raw gap is at most G=⌊L^(1+θ+ε/3)⌋. For the windows entirely inside [X,2X], there are at most X/G input gaps larger than G, since the prime-gap intervals are disjoint. Such a gap lies in at most k windows. Discarding windows that cross the right end costs O(k) starts. These losses cost O(X L^(−1−ε/3)+k), **once** for all row depths. Positivity gives H_peak≤G in every positive-depth row, because |a−b|≤max(a,b) for nonnegative a,b.

Fix d and a value A=A_d. There are three costs for describing the observed row and lifting it back to raw prime offsets.

1. **Name the dictionary.** Choose A distinct heights in [0,G], naming them in increasing order. This costs at most binom(G+1,A), whose logarithm is at most
```
A(1+ε/3) U + O(k).
```
Indeed log(G+1)=(1+θ+ε/3)U+o(1), log k=θ U+o(1), and A log(k/A)≤k/e. Charging G^A would throw away the factorial and pay an unnecessary θU per distinct height.

2. **Count and arrange the type.** There are binom(m−1,A−1)≤2^m ways to assign positive multiplicities n_i to the sorted dictionary, with Σn_i=m. These counts are data, not a probability model. For one such type, the number of arrangements is m!/∏n_i!≤exp(m H_d); this follows since an iid draw with probabilities n_i/m gives the same likelihood exp(−m H_d) to each arrangement and their total likelihood is at most one.

3. **Keep the inverse signs.** Invert each difference row back to the raw gap row by selecting its first entry in [0,G] and all comparison signs: if Dv=w, then v_(i+1)=v_i±w_i. This costs at most (G+1)^(d−1) 2^((d−1)k). The seeds cost O(U²) in logs at the stated depths. Negative or zero gap profiles are discarded as needed, and duplicated inverse descriptions only grow the bound. The valid gap row determines all prime offsets relative to P.

With the bad inequality H_d/U+A/k+d log 2/U≤1−θ−ε, the log count is at most
```
(1−θ−2ε/3+o(1)) k U.
```
The estimate is uniform in d, A, and admissible types. Summing over A≤k and over O(U) depths changes the log count by o(kU). This step separates a support catalogue from the order encoded by its type; a multiset of heights without positions does not specify a difference row.

## Force a smaller actual-prime count

Apply the same fixed-profile [uniform short Brun bound](https://github.com/eliottcassidy2000/math/blob/5e6264d6c2e431a4697a263da5cc6b9a4a6d5fd6/research/weil_gilbreath_near_logarithmic_cold_run_uniform_tail_20261214.md), before counting descriptions. For completeness, use primes L³<p≤exp(L/(10r)), with r the least even integer ≥40kU. On a distinct offset list from the raw gaps, the log product of pairwise differences is O(k²U). Thus the loss in the reciprocal-prime sum arising from coincident residue classes is o(1): if a class contains t offsets, at least binom(t,2) factors account for its t−1 lost classes, and log of the difference product divided by L³ log(L³) bounds the weighted loss. Mertens gives the total reciprocal-prime sum (1−θ)U−O(log U). The ideal product is consequently at most exp(−(1−θ−o(1))kU).

In even Bonferroni, the independent-density remainder is at most (eμ/(r+1))^(r+1) for μ≤2kU, hence negligible here. The actual interval error is O((r+1)(k exp(L/(10r)))^r)=X^(1/10+o(1)): each intersection has at most k choices of residue per sieving prime, and its CRT count has constant endpoint error per class. Applying both bounds per fixed profile and multiplying by the menu count gives ≤X exp(−(2ε/3−o(1))kU)+X^(1/10+o(1)). The input-gap and endpoint exceptions therefore set the asserted O(X L^(−1−ε/4)) bound, relative to X; the prime number theorem makes it a vanishing fraction of starts.

## Separate entropy and support consequences

For a length-m row with A distinct heights, H_d≥(A−1) log m/m. Among positive multiplicities with fixed m,A, the entropy is minimized when all but one multiplicity are 1 (move weight toward a largest part, using convexity of x log x). In particular if H_d≤hU then A/k≤h/θ+o(1). Taking θ=1/2, h=.14, d≤U/10 and ε=.01 makes h+h/θ+(log 2)/10<.49. This proves the stated uniform example. More generally any h<θ(1−θ−κ log 2)/(1+θ) works at depths d≤κU when the numerator is positive. The theorem does not say all heights are distinct, equidistributed, or large individually. The opposite estimate H_d≤log A_d gives two useful support bounds. For any fixed β<min(θ,1−θ−κ log 2), almost all prime starts have more than L^β distinct heights simultaneously through d≤κ U: otherwise A_d/k=o(1) and H_d/U≤β. When 1−2θ−κ log 2>0, the stronger proportional bound A_d/k>1−2θ−κ log 2−ε follows from H_d≤log k≤θU. For instance θ=1/4 and κ=1/4 give more than **32% of the input width** in distinct heights on every shallow row through U/4, after choosing a small fixed margin. These support bounds count actual unequal integers, not residues. It does not exclude a rare low-entropy row at an exceptional location or reach the prime-2 wall.

## Archive draws and scope

- [March information-theory note](https://github.com/eliottcassidy2000/math/blob/538d1c5232f3401d30c466faec6c98270c3fca45/04-computation/information_theory_deep.py) distinguishes description length from the entropy of a ranking family. Here the measured entropy is of one empirical type, not a count of Hamiltonian paths.
- [July multinomial/resultant correction](https://github.com/eliottcassidy2000/math/blob/66e3681413ab5b1622ff29755090189b020d74e9/01-canon/theorems/THM-1710-tnc-cyclotomic-refuted-resultant-replaces.md) shows how identical observed coefficient counts can mask very different multiplicity factors. Here the literal multinomial cost is kept separate from choosing the values; the algebraic nonvanishing result is not used.
- [October audited noble-polyhedra census](https://github.com/eliottcassidy2000/math/blob/2e61122b6fbefe2cc75fcb098a217a3bb17c5760/05-knowledge/results/noble_polyhedra_hill_fissary_20261002.md) keeps location-orbit counts separate from their fields. The analogous choice here is distinguishing dictionary size from the number of presentations of a fixed dictionary. This is not a polyhedral or tournament realization.

This builds on [Littlewood’s shallow low-mean and bounded-alphabet sieve](https://github.com/eliottcassidy2000/math/blob/c6247ae1e8468f00b10e229fe77c1c9fff4c3bec/research/gilbreath_uniform_shallow_low_row_prime_sieve_20261214.md) and the [arbitrary reset model](https://github.com/eliottcassidy2000/math/blob/3ac476172e539fc8d482a101e90315218cd71ae0/research/cauchy_gilbreath_actual_prime_sparse_hot_fault_sieve_20261214.md). Unlike the bounded-alphabet input, the alphabet is unknown, may grow with k, and need not have small mean. Like the raw-cell/returned-frame distinction in the [homogeneous pooled code](https://github.com/eliottcassidy2000/math/blob/be2d3073a7c413323f23a966311431e9f49327d9/research/gilbreath_homogeneous_59_exact_two_tap_all_returned_distances_20261214.md), the inverse sign cost is paid at the layer where it actually enters. Projection to a single residue lane is a different statistic and is not covered by this floor.
