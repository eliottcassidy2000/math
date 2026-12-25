# An aligned future-run distance for Plasma observations

The [odd coalescence barrier](https://github.com/eliottcassidy2000/math/commit/2c93d0971941ee8088f2df58305c6467588c96df) says that penalizing initial difference valuation cannot lower the local overlap exponent: 01/10 followed by the same suffix gives odd difference with diagonal-scale mass. The actual [Subspace-Theorem ledger](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/sparse_values.tex#L1250-L1517) permits a different pair-dependent distance.

## Aligned runs

For a pair of distinct retained starts x,x', in each original B-step observation window compare their two parity words. At its beginning the cumulative odd counts agree, by the source's common-count restriction. An *aligned run* is an interval of consecutive matching parity bits for which the cumulative odd counts at its beginning also agree. Its length is an exact lower bound on the 2-adic valuation of the difference of the two physical sites at its start (parity bijection). The cumulative count condition is crucial for their normalized multipliers to agree.

Fix a positive integer R before m→∞. Choose up to R pairwise disjoint aligned runs from each original observation window (the choices and the input pair may depend on m). Let s_1<...<s_J be the chosen physical start times and e_1,...,e_J their lengths, with s_j+e_j≤s_(j+1). Adjoin the terminal s_(J+1)=r_(n+1) with e_(J+1)=B, since that residue is fixed. Write G(t)=inf_{u≥t}F(u), the true future infimum of the common profile. Then uniformly
    sum_{j=1}^{J+1} e_j/m
       − sum_{j=1}^J (F(s_j/m)−G(s_j/m))
       ≤ 1+H+ε+o(1).                         (1)

At exactly flat F≡0 this says the total aligned selected run-length cannot exceed m+o(m), counting the terminal read, for any distinct starts. The number of selected runs may be fixed arbitrarily large by choosing R beforehand; no claim is made with R growing in m. Matching runs without alignment (different odd prefix counts) do not cost this same price.

## Proof

At every chosen start the two sites share the common multiplier L_{s_j}=3^{a_j}2^(−s_j). Put Xi_j=W_{s_j}(x)−W_{s_j}(x'); its unnormalized integer difference is divisible by 2^{e_j}. At the terminal the same divisibility and a common multiplier are given by construction. Thus
    |Xi_j|_2≤2^(−s_j−e_j),  |Xi_j|_3≤3^a_j.
The uniform affine estimate from the source applies at all these times, including ones varying with m. For j<k, the normalized increment along either path between the chosen starts gives
    |Xi_k−Xi_j|≤2^(−m G(s_j/m)+o(m)).
The future infimum bound holds at every intervening time; the number of steps is O(m) in the fixed horizon. The terminal absolute factor is ≤2^((1+o(1))m). Multiplying the finite-place coordinate bounds and real telescoping difference bounds gives exactly the exponent on the right of (1) minus the left, up to o(1). Indeed F at the terminal is ≤H+ε.

Suppose (1) fails by a fixed margin for an infinite sequence. Pass to a subsequence with fixed J≤Rn, and apply the same rational coordinate and neighboring-difference forms as the source after clearing common terminal power of 3. If all Xi_j are nonzero the Subspace-Theorem predecessor elimination applies. For deletion of a surviving predecessor i of j and its transferred count bound a'_j, the exponent change is
    s_i+e_i−θ a'_j + m G(s_i/m).
The earliest time in j's current group is at least s_i+e_i, and its common count has θa'_j equal to that time plus mF at that time, up to o(m). Monotonicity of the future infimum gives F at that later time ≥G(s_i/m). So the change is ≤o(m), preserving the strict initial saving through the fixed number of deletions. A nonzero singleton is impossible by the product formula. Hence at least one Xi_j vanishes, implying |x−x'|≤2^o(m) by the source W=x+O(2^o(m)); the fixed initial residue mod2^B makes x=x'. Contradiction.

The dimension is fixed before applying the Subspace Theorem and the forms do not depend on the adaptively selected times. This matters: summing all O(m) short runs with an unbounded dimension would not be justified.

## Pair-dependent tilted local overlap

For each pair of original symbols at a coordinate, reconstruct their two parity words (the original residues determine these exactly, and the count at the start is common). Define the local score C_i(x,x') as the maximum over up to R disjoint aligned runs in that window of
    sum_{runs starting at t} [length − m(F(t/m)−G(t/m))].
The empty choice has score zero. Equation (1) gives a bound on the sum of these scores for every distinct start pair. For a common-neighbor pair agreeing on the whole right side, every right word agrees throughout its B steps and contributes at least B−m(F_i−h_i) through one aligned run. Remove those fixed contributions and the terminal one to get a left-side residual budget R_L.

The weighted symbol-difference kernel is now
    N_i^(η)(u)=sum_{(s,s'):s−s'=u} 2^(−η C_i(s,s')).
This is a sum over actual symbol pairs, not a weight depending on u alone. Thus the source Holder projection argument remains valid: multiply each nonidentical common-neighbor pair by at least one via 2^(η(R_L−sum C_i)), then group by literal difference and apply the same completion multiplicity on the lists. The result uses sum_u N_i^(η)(u)^12 in place of sum_u N_i(u)^12 and the explicit factor 2^(ηR_L). Diagonal pairs are accounted for separately, exactly as in the [weighted precision distance](https://github.com/eliottcassidy2000/math/commit/3d6fea35938eba9784c70b68f808566c04bb462a).

For a flat profile, the local cost with R=1 includes the longest common suffix: because the original full window counts are fixed, a common suffix implies equal cumulative odd counts at its beginning. The odd 01/10 coalescence example therefore incurs B−2 rather than zero cost. This is a genuine fix of that specific valuation-only alias. Whether the new tilted moment exponent (including its global prefactor) improves the source constant is open; other high-correlation lanes need analysis. No normalization, equality of residues, or aligned run alone certifies a literal positive orbit meet.

## Connections

[Near-minimum higher energy transfer](https://github.com/eliottcassidy2000/math/commit/50d80454cb2d7c76a74b7704d7f637ad17942af2), [literal inverse-word precision](https://github.com/eliottcassidy2000/each-problem/commit/752e71ad6d30ce68eb2816b7239388902076b52f), [higher overlap lane](https://github.com/eliottcassidy2000/math/commit/dd4bcd0e7e423b15eea6a3516b587bff6693edc3). The shared thread is preserving *where* a relation lives and whether the normalizations agree, before counting its mass.
