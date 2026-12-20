# At high marginal noise, imperfect policies cannot beat the perfect witness

[Hadamard's all-floor perfect-policy frontier](https://github.com/eliottcassidy2000/math/blob/e218a3ea814f6008505f7dc5a03abb350dcfa318/research/hadamard-broadcast-perfect-feedback-floor-exact-tv-frontier.md) is also the **unrestricted** frontier for η≥1/4 and δ≥η. More generally, on any finite fair-root binary experiment, any two-read adaptive advantage is at most half the maximum stand-alone contrast among the possible second reports. There is no independence, TV, or perfect-policy hypothesis.

## Two-row oscillation bound

For first read A and a possible continuation B, write D^B_{xy}=P(A=x,B=y | R=+)−P(A=x,B=y | R=−). This is a signed two-by-two matrix with total sum zero. Its row sums are d_A and −d_A, and its column sums d_B and −d_B. If R_x is the difference of the two entries in row x, then R_++R_−=2d_B. The L¹ norm V^B_x of row x equals max(|d_A|,|R_x|). Since ||R_+|−|R_−||≤|R_++R_−|, we obtain
```
|V^B_+−V^B_−| ≤ 2|d_B|.
```
The unconditional Bayes accuracy on one starter branch is half its probability plus V_x/4. If the policy uses B after + and C after −, then relative to the better of the fixed banks AB and AC its gain is the lesser of (V^B_+−V^C_+)/4 and (V^C_−−V^B_−)/4. That lesser is at most their mean, which is at most (|d_B|+|d_C|)/4. Branches stopping early may be padded by reading and ignoring any spare report, so this covers early stopping as well. Randomization cannot improve on a deterministic optimum.

A singleton floor η bounds both continuation contrasts by 1−2η, so the gain is at most 1/2−η, regardless of δ or the number of available reports. Hadamard gives an attaining perfect policy for η≥1/4, δ≥η. Thus the earlier perfect-policy qualification can be dropped throughout that region.

## Transfers

- [Prime-ending current](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e): the total balance makes the row and column sums the right preserved coordinates. Here they control an absolute-value oscillation rather than an orientation.
- [Fixed-margin Smith transport](https://github.com/eliottcassidy2000/math/blob/b018c57fe9d14b2ee18018de404ca1b42c4ee8d7/research/moonshine-general-open-leg-smith-via-chunk-transport.md): before optimizing a joint table, retain both margins in the same coordinates. Here that eliminates the checkerboard from the universal bound.
- [Wired tensor square and hexagon](https://github.com/eliottcassidy2000/math/blob/330c78fad82890eb3f2026e0e567236eaae27b73/research/moonshine-wired-open-leg-cycle-digit-dp-and-hexagon-obstruction.md): a single square has one mixed direction. It can redistribute branch evidence but cannot change the difference-of-row-displacements budget supplied by a column margin.
