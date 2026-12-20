# The full after-span hit clock is strongly Rayleigh

In the random CRT adjacency model, fix a marked-safe early phase leaving j holes. Each new prime p above the span gives d=p−k equiprobable marked-safe residues, where k is the number of marks. Each of the u still-live holes has its own residue; thus the step produces one new cover with probability u/d, otherwise none. This model is the one in [Euler's marginal real-rootedness](https://github.com/eliottcassidy2000/math/blob/43db7316d7d202833763c30b38952567c2b43100/research/euler-gilbreath-wheel-real-rooted-bernoulli.md) and [Neményi's several-cutoff correction](https://github.com/eliottcassidy2000/math/blob/2ff1140da6a6ecc2ee814867d10ee436423cc212/research/nemenyi-gilbreath-adjacency-wheel-joint-poisson-correction.md).

**Joint theorem.** The indicator vector of whether each after-span wheel prime makes a new cover is strongly Rayleigh. In particular, counts of new covers in disjoint prime blocks are negatively associated even after conditioning on any specified individual hit/miss outcomes and under positive external weights on hit coordinates. The number of new covers in any block, under such conditioning, is a sum of independent Bernoulli variables *in distribution*. Conditioning instead on the number of hits in one disjoint block also preserves the real-rooted law for the remaining blocks.

## Proof: expose one slot

Let H_t be the new-cover indicator and U_t the number of holes still live. Maintain
`F_t(z,x_1,...,x_t) = E[z^U_t product_i x_i^H_i]`.
Start with z^j, which is real stable. The next wheel acts by
`F -> F+(x-z) F_z/d`.
Its action on z^u is (1−u/d)z^u+(u/d)x z^(u−1). Polarize z into d variables, using the normalized elementary symmetric polynomial e_u/binom(d,u), then set one slot equal to x and the other d−1 slots equal to z. The resulting monomial is exactly the one in the transition because a uniform u-subset contains the exposed slot with probability u/d. Since d≥j, the whole polarization is defined, and polarization and identifying variables preserve real stability. Induction yields stability of the joint polynomial for the entire finite clock.

Set z=1. The result is multiaffine in all hit coordinates and is the probability generating polynomial for their indicators, hence strongly Rayleigh. The conditional negative association and closure under positive external weights follow from [Borcea, Brändén and Liggett](https://arxiv.org/abs/0707.2340). To condition on a block count m, identify that block's variables with a single variable y, differentiate m times in y and specialize y=0. For the marginal in any other block identify its variables with one variable, setting the rest to 1. The resulting univariate polynomial is stable with nonnegative coefficients, so its roots are real nonpositive and normalization splits it into Bernoulli factors, allowing deterministic ones.

This theorem tracks the *time coordinates*, not identities of individual holes. It does not claim that nested survival counts U_s and U_t are negatively correlated. They share the same survivors and ordinarily are positively correlated. No transfer to actual prime-run frequencies is asserted. The argument also applies if an initial random phase already has a real-rooted live-count polynomial, but not to arbitrary mixtures.

## Three structural transfers

The old marked tetrahedron versus quotient distinction becomes a choice of coordinates: a time label and a hole label have different dependence statements. The staircase hidden-slot picture becomes the normalized e_u term, recording exactly what can be moved into the next slot. The cross-prime gluing analogy is stability under composition: retain the entire polynomial before collapsing to a single count or asymptotic correction.
