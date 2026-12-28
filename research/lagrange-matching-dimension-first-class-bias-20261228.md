# First class-weighting correction for a marked matching with singletons

Fix s≥3 and let r tend to infinity. Start with a uniform labeled tournament with r marked disjoint pairs and s unmatched vertices. Let p_(r,s) be the probability its equality-component dimension J is positive. Let p^orb_(r,s) instead sample uniformly from classes that forget *all* pair and singleton labels, while retaining the matching as a set. Then

    p^orb_(r,s) − p_(r,s) ~ 3 B_(r,s) w_1,
    B_(r,s)=2 binom(s,3) 2^(−4r−2(s−2)),
    w_1=r 2^(−s)4^(−(r−1)).

The first class-sampling increase comes from a 3-cycle of unmatched sites. It is of order r 2^(−6r), smaller by r² than the labeled 2w_3 correction at fixed s. In particular the missing size-two order remains absent through these asymptotic orders. This is not a full sign theorem for a class-weighted union-size expansion and says nothing about fixed s≤2.

## Exact reduction on the singleton permutations

Canonically identify the two endpoints of every pair by its internal arrow, so that the residual group is S_r × S_s on cross-block data. Random data are independent fair bits: four bits per pair-pair slab, two per pair-singleton contact, one per singleton-singleton edge. For an invariant event E, the class probability is exactly
    [Σ_g Pr(T fixed by g and E)] / [Σ_g Pr(T fixed by g)].
This is weighted orbit counting and does not require almost all exceptional boards to have the same stabilizer.

If g fixes every pair label and permutes singleton sites with odd cycle type ν, conditional on its fixing the data there are c(ν) independent singleton contact columns. The pair slabs are untouched, so the conditional law of J is precisely the labeled law with s replaced by c(ν). The singleton-only sector therefore has an exact positive mixture of the existing labeled component laws. For one 3-cycle, every pair loses four bits, and the singleton-edge data lose 2(s−2) bits. Its contribution is B_(r,s) in total and its conditional event probability is p_(r,s−2).

## Tail of the Burnside weights

Any fixing permutation is of odd order, since a tournament automorphism has no even vertex cycle. The canonical within-pair orientations make the pair permutation and singleton permutation determine it. Singleton-only permutations other than the identity and single 3-cycles lose at least 8r contact bits (at least four lost singleton cycles vs sites); s is fixed.

For a nonidentity pair permutation moving k labels, let L be its number of nonfixed unordered pair-label edges. All nontrivial edge orbits have length at least three, and each slab has four bits, so the loss on pair slabs alone is at least 8L/3. At k=3, L=3(r−2), giving a bound O_s(r³2^(−8r)). The next possible k is 5; for k≥5, L≥k(r−1)/2 (odd cycles exclude setwise-fixed crossing 2-cycles). The bound Σ_(k≥5) s! r^k 2^(−4k(r−1)/3) is O_s(r⁵2^(−20r/3)). Thus all omitted weights together are o(r2^(−6r)) even before testing E.

The ratio for E={J>0} is therefore
    p_(r,s) + B_(r,s)[p_(r,s−2)−p_(r,s)] + o(r2^(−6r)).
The [labeled rare-tail theorem](https://github.com/eliottcassidy2000/math/commit/8a1f1600b125ec9446e27e0449d4eada9484d50a) gives p_(r,s−2)~4w_1 and p_(r,s)~w_1, proving the formula. This complements [the simultaneous matching-flip cycle index](https://github.com/eliottcassidy2000/each-problem/commit/079be24e98c49cc64bf0b4b7676cd833333173ca): here the event is existence of any nonzero successful partial flip, not fixation by the single full flip.
