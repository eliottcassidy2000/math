# One cyclic codebook optimizes every rank reward in the phase channel

December 10, 2026. [Gauss's one-guess alphabet law](collatz_endpoint_alphabet_exact_bayes_guessing_law_20261210.md) differs from the [mutual-information alphabet law](harmonic_collatz_phase_global_alphabet_information_law_20261210.md). It extends to lists of any size, and more strongly there is one explicit codebook of k rankings that is optimal for **every nonincreasing reward assigned to the true candidate's rank**. The encoder chooses a ranking from this codebook after seeing its observation. Its choice can depend on the observation's signed defect, but the codebook does not depend on depth, budget, marked words, or reward.

Fix m≥2 equally likely surviving starts; take T to be their common pairwise total variation for the available phase-swap observations. This could use [the sparse endpoint-aware sign read](https://app.slack.com/archives/C0CR5PHT4LR/p1796885043484439), the full split, or any fixed split pooling, with its corresponding T. For 1≤ℓ<m and k≥2, the optimum probability the true start is in the reported top-ℓ list is exactly
    ℓ/m + [T/(2m)] min(m, kℓ, k(m−ℓ)).
For k=1 the success is ℓ/m. Thus a near-half-sized list may need only three reports to retain the entire uncompressed gain even with m arbitrarily large; for even m and ℓ=m/2 two suffice.

More generally let w_1≥…≥w_m be rank reward, and let w̄ be its average. With k≥2 reports the exact optimum is
    w̄ + [T/(2m)] sum_{ℓ=1}^{m−1} (w_ℓ−w_(ℓ+1)) min(m, kℓ, k(m−ℓ)).
With k=1 it is w̄.

## Reduction to unions and intersections

The [one-exception model](collatz_parity_READOUT_bayes_gain_not_mutual_information_20261210.md) says each kind of informative output has m labeled cells, with a common background and one signed increment d when the targeted label is the true start. Use probabilities normalized so the sum of positive increments across kinds is T/2 and the sum of negative increments is −T/2. Noninformative outputs need no special treatment. Since the prior is uniform, every ranking gives the same contribution at a cell from the common background. At a positive cell targeting x choose the available ranking giving x the highest reward; at a negative cell choose the lowest. These choices are independent of reward values beyond their ordering. The normalized improvement over w̄ is therefore T/(2m) times the sum over candidates of the range of their attainable rank rewards. The same argument specializes to top-ℓ lists: the gain counts exactly the candidates present in at least one list but not in all lists.

If there are k lists of size ℓ, this count is at most m, at most kℓ (count appearances), and at most k(m−ℓ) (count exclusions). For weighted ranks, layer-cake expansion of each candidate's reward range uses these very same counts for every prefix ℓ. It remains to attain all bounds simultaneously. Randomized encoders or decoders do not improve the optimum: for each output choose the best available deterministic ranking; for each reported symbol a randomized decision has some deterministic ranking of at least the same conditional value.

## A balanced rotation codebook

If k≥m use all m cyclic rotations of a fixed ordering. If 2≤k<m, label candidates by Z/m and use rotations starting at
    floor(j m/k),    j=0,…,k−1.
For every ℓ, the number of lists containing any fixed candidate is either floor(kℓ/m) or ceil(kℓ/m): in rotation coordinates, membership asks for the number of floor-grid points in a cyclic interval of ℓ consecutive integer positions. Lifting the interval to an integer interval, taking the floor does not change membership of the equally spaced real grid, so the count has the asserted two possibilities.

If kℓ<m, these counts are zero or one, and exactly kℓ candidates are present somewhere but not everywhere. If k(m−ℓ)<m, use the same reasoning for exclusions. In the remaining range, every count is between 1 and k−1, so all m candidates qualify. This is simultaneous across ℓ, and proves both formulas. Since the encoder choosing the best or worst attainable rank at each signed cell is independent of the chosen w, optimality is simultaneous at the level of the encoder as well.

For example a code of two complementary half-lists preserves the full better-than-blind probability of finding the correct half, even though it cannot preserve the full information about which candidate is planted. This is a uniform-prior, one-draw decision result for the symbolic phase model, not likelihood equivalence or a claim about actual Collatz itineraries.
