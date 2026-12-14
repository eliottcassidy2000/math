# Exact mean for every early affine escape shell, and the first collision variance

Use the [missing-ray formula](https://github.com/eliottcassidy2000/math/blob/f5d1ada59f2a3ac16be57f75f8441dca11ad6e63/research/grassmann_full_plane_arc_third_escape_census_and_low_shell_separation_20261214.md) for one affine line in each direction of F_q². Fix a pencil center and d missing directions, and choose all d changed line offsets independently and uniformly nonzero. Put Q=q−1. If 2d<q, the originating pencil is the unique closest one (distinct comparable pencils have Hamming distance q), so sampling these centers, direction sets and offsets uniformly samples the whole distance-d shell. The following expectation is independent of the particular direction set:

    E[escapes] = dQ (1−1/Q)^(d−1).

Equivalently the mean correction to d(q−d) is
d[(d−1)−Q+Q(1−1/Q)^(d−1)]. This extends exact shell counts to a statistic valid at every d with no projective normalization of the selected directions.

## Count occupied ray sites before counting line intersections

A nonzero site x on a particular missing ray cannot lie on its own parallel changed line. For each of the other d−1 changed lines exactly one of its Q offset choices makes it hit x, independently. Hence the probability x escapes is exactly (1−1/Q)^(d−1). Sum over the dQ sites. These are all the possible escapes, since the unaltered pencil covers every other site.

To separate genuine higher intersections from the first collision statistic, let b_x be the number of changed lines through x, set C=Σ_x (b_x−1)_+ for the correction, and let X=Σ_x binom(b_x,2). There are J=binom(d,2) changed line pairs. For each pair its intersection hits a missing ray exactly when its nonzero offset ratio lies in a set of d−2 distinct nonzero field values: neither direction of the pair can be that ray, and distinct third rays give distinct ratios. Thus X is a sum of J Bernoulli indicators of mean θ=(d−2)/Q (for d≥2). They are pairwise independent. Disjoint line pairs use disjoint offsets; for pairs sharing a line, condition on that line's offset, after which both probabilities remain θ independently. Consequently

    EX = Jθ,       Var(X)=Jθ(1−θ).

For any point with b hits, binom(b,2)−(b−1)_+ ≤ binom(b,3). Thus
0≤E(X−C)≤d binom(d−1,3)/Q². The latter is the exact mean number of triples counted at missing-ray sites, obtained by applying the same independent hit model at each site. For fixed d the exact correction typically consists of just the first pair collision: the probability of any correction is Jθ+O_d(q^(−2)), by the two-term Bonferroni inequality on the pair events (X>0 iff C>0). For instance the arithmetic characteristic can change the distance-three correction distribution even though its first-moment shell read cannot tell those cases apart.

This keeps labeled ray occupancy distinct from the integer correction. Pairwise independence is not a claim of mutual independence: three pairs around a triangle can impose compatible or incompatible ratios. The result is for the finite plane arc, not absolute-shtuka gluing.
