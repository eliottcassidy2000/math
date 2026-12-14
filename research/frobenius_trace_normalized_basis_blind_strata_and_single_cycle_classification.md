# Trace-normalized normal bases retain one leading coefficient and no more

[The full normal-basis ambiguity](https://github.com/eliottcassidy2000/abstract-structures/blob/68025f7303751de4481b4ce781969a3023181304/cards/marked-ray-escape/frobenius-necklace-normal-basis-change-orbits.md) merges coordinate words by polynomial gcd. [Noether's classification](https://github.com/eliottcassidy2000/math/blob/792fb092b7eff2dccfbc69afd1bd6fccd23f5641/research/frobenius_single_cycle_normal_basis_blind_exact_classification.md) identifies which full strata are single Frobenius cycles. Between a named normal basis and completely blind coordinates there is a natural invariant choice: require the generator of the normal basis to have **trace one**, but do not say which such basis was chosen. This preserves an exact, algebraically defined symbol.

## Exact coordinate strata under trace-normalized changes

Put f=z^D−1 and write f=(z−1)^E f₀ with E=p^v_p(D), q=p^u. A trace-one normal basis exists since the trace of a normal generator is the sum of its linearly independent conjugates and hence nonzero. Fix one and represent coordinates by a∈F_q[z]/f. Then Tr(a)=a(1), and all allowed basis changes are precisely multiplication by a unit v with v(1)=1.

The orbit under these changes is determined exactly by gcd(a,f), together with the **first nonzero coefficient in the (z−1)-adic expansion of a** if its component at z−1 is nonzero. CRT makes all other primary factors independent. In the linear primary factor, multiplication by v≡1 mod (z−1) cannot alter the first nonzero coefficient. Conversely two linear components with identical valuation and leading coefficient differ by a principal unit modulo the remaining powers; lift that principal unit to the full linear factor and use full units on the other factors. Thus each ordinary gcd stratum having a nonzero linear component splits into q−1 equal pieces; the strata with zero linear component do not split. Frobenius remains in the principal-unit group since z(1)=1, so the period is unchanged and these pieces still consist of whole cycles.

## Exact trace-one single-cycle classification

A trace-one orbit has a unit linear component with leading coefficient one. Its linear factor contributes q^(E−1) points but cycle period only E. Thus such a piece can be a single Frobenius cycle only if q^(E−1)=E. This happens **exactly** when E=1, or q=2 and E=2. For E≥3, p^(E−1)>E, since p≥2 and 2^(E−1)>E. Other unit-group factors cannot compensate, because the total period is a least common multiple of local orders while the size is their product.

- If p does not divide D, the normalized trace-one rational singleton is always present. The other possibilities are products of primitive irreducible factors different from z−1, with pairwise coprime multiplicative orders and total order dividing D. For q>2 any two of those orders share q−1, so choose **one** primitive factor of degree j, getting cycle length q^j−1. For q=2, choose the pairwise coprime degree list from Noether's Mersenne classification. These criteria are sufficient by CRT.
- If q=2 and v₂(D)=1, the linear factor contributes one forced two-cycle in the trace-one piece. The other factors must be simple, since a repeat gives a second nontrivial 2-part in the direct-product unit size but not in its lcm period. The odd factors are exactly the same pairwise coprime Mersenne list, and the lengths are twice those products, subject to dividing D.
- In every other case with p|D, **no trace-one single cycle** survives even this partial marking.

For example in F₉/F₃ (D=2), z²−1 splits as (z−1)(z+1). At trace one the nonrational factor z+1 has two unit values, and Frobenius exchanges them: a unique nonrational trace-one 2-cycle is selectable without naming a basis, once the basis trace is fixed to one. Without that normalization, the two nonzero trace values are bundled together into a four-point full gcd stratum. This does not require interval-size or projective-chart assumptions.

In a pure p-power tower the only irreducible is z−1. The normalized nonrational atoms are therefore q−1 atoms of each size q^(j−1) for j=2,…,D. These reach exactly the multiples of q from zero through q^D−q, by base-q digits. This is a distinct size grid from the unnormalized full-gcd stock, whose nonrational weights are (q−1)q^(j−1).

## Archive transfers

- [Basis-blind carry cost](https://github.com/eliottcassidy2000/math/blob/29844f070e403a9dfcd4aab5ce7a36a306f91c2d/research/projective_frobenius_basis_blind_prime_power_walk_exact_carry_cost_20261214.md): whole valuation layers were atomic; trace normalization splits a layer into its q−1 leading symbols.
- [Weighted cyclotomic path pairing](https://github.com/eliottcassidy2000/math/blob/ade35272f569b6987522aef37194e32f8c8b6b08/05-knowledge/results/cyclotomic_intrinsic_path_lattice_positive_self_dual_20261210.md): a named trace represents arithmetic data that an unmarked underlying coordinate set cannot replace.
- [Exact trace-bit necklace selection](https://github.com/eliottcassidy2000/math/blob/3fefdc1526c0f7e68abc2fdc33a167a288d1c3a5/research/projective_necklace_rank_one_reset_and_trace_bit_20261214.md): explicit named coordinates can target a trace, whereas the principal-unit test above says exactly when a trace-targeted cycle also survives a class of basis changes.
