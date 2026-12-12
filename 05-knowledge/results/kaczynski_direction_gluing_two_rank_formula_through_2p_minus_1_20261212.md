# The two-rank gluing formula holds through 2p−1 directions, with one full-line correction

[Euler's three-slot theorem](./euler_direction_small_bank_all_ambient_smith_two_rank_formula_20261212.md) covers up to p directions. The number of differences needed to separate a marginal actually depends on **which other directions one difference can kill at once**. This nearly doubles the range. For an odd prime p, 1≤k≤2p−1 distinct projective directions and ambient dimension d≥3, put

    r=k(p−1), a=rank mod p of the pullback map A,
    b=rank mod p of the projection numerator AB,
    s=2 if the direction bank contains a full projective line, and s=1 otherwise.

Then the complete Smith multiplicities, including trivial slots, are

    exponent d−1: b,
    exponent d−2: k−s+2a−2b,
    exponent d−3: r−k+s−2a+b.

In particular the seven-direction F₅ example lies in the provable two-rank range, without computing any point-board Smith matrix. The only extra datum over the small-bank formula is the presence of a *complete* line, not the incidence of one additional dependent triple.

## Two directions can be killed by one translate

Fix a target direction i. Partition all other directions into the projective lines through i; equivalently, by proportionality after quotienting the dual vector space by the target line. Any pair in different classes spans a plane excluding i. Therefore one point-space translation kills both corresponding marginals and is a nonzero translation on the i-th marginal. A single remaining direction can always be killed by one such translation.

If there are m neighbors and the largest class has size g, the minimum number of groups of this kind needed is max(g,ceil(m/2)). If a majority class is larger than half, pair every other member with a different member of that class. Otherwise for even m list the classes contiguously and pair positions half a list apart; no class contains both. For odd m, first leave one member of a largest class unpaired and apply the even construction. Here m≤2p−2. If no full line passes through i, then g≤p−1, so p−1 differences suffice for that target. In general g≤p, hence p differences suffice. Over the marginal augmentation lattice each difference contributes one cyclotomic uniformizer; p−1 such uniformizers equal p times a unit, as in the [small-bank proof](./kaczynski_direction_gluing_small_bank_index_and_six_point_conic_threshold_20261212.md).

Write L for the ambient zero-sum point lattice, M for the full marginal lattice, U for the rational pullback span, K=U∩L and K'=U∩L*. If there is no full line, the preceding argument puts A^(-1)K' inside p^(-1)M. Thus K/A(M) is killed by p, [K':K]=p, and B(L) contains pM by duality. For k=1 the same conclusion follows directly from the constant fractional part and zero sum of a single marginal. This extends the original proof unchanged.

## The full line needs a separate argument

There is at most one complete projective line, since two complete lines would have a union of at least 2p+1 points. Every direction off it can still be separated in p−1 differences; consequently for f with A(f)∈K, each off-line marginal of f has denominator at most p. View the on-line marginals on the common planar quotient, and let g be p times their total pullback there. This is an integral zero-sum function: pA(f) and p times all the off-line terms are integral.

Modulo p, g equals the negative of all the off-line terms multiplied by p. Each off-line marginal on this reduction is a polynomial of degree at most p−2, because it is zero-sum. Restrict the equality to a linear section of the planar quotient. Then g mod p on that plane is a polynomial of degree at most p−2. **Every line sum of g is zero mod p**: restricting a degree ≤p−2 polynomial to an affine p-point line and summing kills all its monomials. The planar marginal formula for each on-line direction gives p f_i=(its line sums of g)/p, so p f_i is integral too. Thus [K:A(M)] is still p^(r−a); the extra digit is not in this saturation.

The general p-difference bound puts A^(-1)K' inside p^(-2)M (for odd p, p≤2(p−1)). A full plane bank achieves fractional residue 1/p² by lifting h=delta_0−1/p² from the planar quotient. It has zero sum, so [K':K]=p². Moreover its marginals in pullback coordinates are

    f_i(h) = (1_[coordinate zero])/p − 1/p²

on each direction of the full line and zero off it. Therefore p f(h) has integral differences in each marginal, i.e. it belongs to M*. Every element of K' differs from an integer multiple of this lifted h by an element of K. It follows that A^(-1)K'⊂p^(-1) M*, still enough to conclude B(L)⊃pM upon dualizing. The full line changes the common fractional-residue index without introducing any fourth Smith slot.

## Recover the multiplicities

As in the small-bank proof, [M:B(L)]=[K':K][K:A(M)]/p^k. The total exponent is therefore (d−3)r+k−s+2a. Since K/A(M) is killed by p and B(L)⊃pM, the same three-slot inclusions as in Euler's argument apply, bounding every exponent by d−3 and d−1. The number in the highest slot is b, the mod-p numerator rank. The total exponent and r then fix the two remaining multiplicities, yielding the display.

For F₅³ and either of the [marked seven-direction witnesses](./kaczynski_direction_gluing_minimal_matroid_failure_f5_rank3_20261212.md), the degree evaluation ranks 1,3,6,7 give a=17, s=1 and total exponent 40; the two first-digit ranks are 13 and 12, reproducing (13,14) and (12,16). I also checked 32 banks each on F₃³ and F₅³ at k=2p−1 against direct modular Smith elimination, with 16 guaranteed full-line banks per prime.

This is a finite integral lift rule, not an absolute shtuka construction. Archive lenses: [the rank of an exact matching seam](./kaczynski_halfgraph_exact_row_budget_and_total_rank_rigidity_20261212.md) similarly replaces one test per site by a packed cover; [the ramified Pisano lattice](./absolute_pisano_ramified_phase_20261209/README.md) distinguishes a lost residue from an extra saturation digit; [the conic threshold](./kaczynski_direction_gluing_small_bank_index_and_six_point_conic_threshold_20261212.md) supplies the small-board criterion this removes from the old k≤p cutoff.
