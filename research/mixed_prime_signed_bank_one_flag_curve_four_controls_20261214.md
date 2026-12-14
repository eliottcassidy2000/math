# One flag curve recovers the signed bank with four control sheets

**Exact.** Given an upper bound L on the sum of the old sheets, append two positive and two negative control primes, all larger than every old prime, and read only the full-denominator flag of the resulting signed star. This one curve determines the entire original signed bank, including unknown ranks and empty or singleton sign groups. It uses O(L+1) integer center flags in two prescribed intervals; the intervals need not cover the large gaps between controls. It needs no original flag curve, cost magnitude, physical scale, or exact tail value. This trades more control sheets for fewer separately configured curves.

## Four separated spectral bands

Work over F₂. Let G_J count residual heights sum(A)−max(A) over subsets A of one sign class J, and let P_J=prod_(p in J)(1+x^p). The [signed-star formula](https://github.com/eliottcassidy2000/math/blob/9c066f780d7e94440cd3de96360dd44e5159b69a/research/mixed_prime_signed_singleton_stars_exact_denominator_obstruction_20261214.md) and integer second differences of the flag give the Laurent polynomial of signed residual heights, G_−(x)G_+(x⁻¹). This works without knowing the augmented rank: the second difference of the raw cost is twice the residual count, and the flag is half the raw cost modulo two.

Choose the smaller positive control a>2L+2 and the smaller negative control b>a+2L+2, both prime. Choose two distinct larger prime sentinels, one of each sign and greater than b. Appending one largest sheet replaces G by G+P. Appending a second adds P(1+x^a) on the positive side or P(1+x^b) on the negative. Thus modulo two the respective augmented residual polynomials are G_++x^a P_+ and G_−+x^b P_−. The observed product has four bands:
```
0:     G_−(x)G_+(x⁻¹)
b:     P_−(x)G_+(x⁻¹)
−a:    G_−(x)P_+(x⁻¹)
b−a:   P_−(x)P_+(x⁻¹)
```
Here labels are the additive shifts of the listed polynomials. Each unshifted factor product lies in [−L,L]. Pairwise distances between band centers exceed 2L+2, so the bands cannot collide. One can read the three noncentral bands (and the last section shows how to omit one), adding one adjacent flag location at each end for the second difference. This proof allows bands 0, b, or −a to vanish. The cross band b−a never vanishes.

## Recover both signs without factoring

After unshifting the cross band, its least exponent is minus the positive sheet sum and its greatest exponent is the negative sheet sum. Each extremal coefficient is one, so the sums survive over F₂ even if interior subset sums collide. Dividing the b and −a bands by the cross band in the Laurent rational function field separates G_+(x⁻¹)/P_+(x⁻¹) and G_−(x)/P_−(x). Reverse x on the first ratio.

To recover a single group J given its sum and R=G_J/P_J, peel off its **largest** sheets, not the smallest. For at least two members, deg(P_J)−deg(G_J) is the largest sheet p: the maximal residual comes uniquely from the full subset and equals sum(J)−p. This degree difference is unchanged when a rational fraction is reduced. Now use
```
R_without_p = (1+x^p) R + 1.
```
Indeed G_J=G_without_p+P_without_p. Reduce the remaining sheet sum by p and repeat. The empty group has ratio one and sum zero; a singleton has ratio zero and its sheet is the remaining sum. Neither case interferes with a larger class, which has a nonzero ratio of strictly negative degree. This is exact despite cancellations or repeated subset sums.

The [earlier signed two-curve tomography](https://github.com/eliottcassidy2000/math/blob/7fc2521dfb3a19fb7762f7f874ba3540428dc3e7/research/mixed_prime_signed_star_rank_blind_two_curve_tomography_20261214.md) uses a ratio between distinct exact-cost curves. Here the known shifts are an address register: the ratios are available from bands of just one flag curve. Hardy's sign-control cue supplies the comparison target. No choice of prime is inferred from unbounded noise, and no optimality of four controls is claimed.

## Archive draws

- [The half-twist CRT owner template](https://github.com/eliottcassidy2000/math/blob/f07538b63faec38e54f40511f120c5f139d06a14/04-computation/lrc_three_p_half_twist_eight_owner_template_thm3469.py) keeps old components distinct by moving their addresses. Here the shifts must be separated by the whole old support, not just a single sheet.
- [Rooted and unrooted tournament subset decks](https://github.com/eliottcassidy2000/math/blob/f07538b63faec38e54f40511f120c5f139d06a14/05-knowledge/results/tournament_subset_deck_hierarchy_scout_codex_20260821.out) separate different marked views of the same object; the band reads retain the same unknown sign groups instead of solving unrelated reconstructions.
- [Guarded ternary and 998001 replay](https://github.com/eliottcassidy2000/math/blob/f07538b63faec38e54f40511f120c5f139d06a14/05-knowledge/results/guarded_ternary_collatz_reciprocity_998001_20261209/replay.cjs) distinguishes an address guard from the information coded inside it. The empty exponent gaps play that role here, so only the occupied windows need sampling.

## Only two bands are necessary

The cross band, multiplied by x to the positive sheet sum, is the ordinary unsigned product P_all: every factor 1+x^(−p) becomes x^(−p)(1+x^p). It recovers the entire **unsigned** bank by greedy cancellation: the least positive exponent of a nonempty product is its smallest prime, with coefficient one; divide out that factor and repeat. The b-band divided by the cross band supplies the positive signed group by the ratio algorithm. Subtract this group from the unsigned bank to recover the negative group. Thus the b and b−a windows alone suffice. No assumption of unique subset sums or integer factorization is needed.
