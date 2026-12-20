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

## An unrestricted late regime below the quarter floor

For 0≤η≤1/4 and
```
(1+7η−8η²)/9 ≤ δ ≤ 1/4,
```
[Shannon's perfect-policy optimum](https://github.com/eliottcassidy2000/math/blob/476ee279a836619282d20cdce292feb4f9bb4113/research/shannon-broadcast-perfect-feedback-positive-singleton-floor.md) is also unrestricted. The exact gain is [η+sqrt(δ−η(1−η))]/2. Unlike a proof for the entire intermediate range, this uses an explicit condition under which imperfect decoding cannot save net TV.

Write E for the adaptive policy's final error, u=l+r for the sum of the two starter minority probabilities conditional on their respective roots, b,c for twice the gains on the two branches, and H for the larger continuation contrast. If the policy has gain G over the best fixed pair, then b,c≥2G and b+c=u−2E. The best fixed pair is at least the stronger continuation alone, so H≤1−2(E+G). If G>δ/2, both selected branches have strictly positive gain under the comparison star, because a checkerboard increases twice a branch gain by at most δ. The branch bound with floor η therefore gives b≤lH−(1−u)η+δ and c≤rH−(1−u)η+δ. Summing and substituting H yields
```
δ ≥ η+u(G−η)−(1−u)E.
```
For G≥η use u≥4G+2E to lower-bound the right-hand side by
```
η+4G(G−η)+(6G−2η−1)E+2E².
```
If G≥(1+2η)/6, the last two terms cannot help. The resulting bound on G is the perfect-policy expression. This expression is at least (1+2η)/6 exactly above the claimed TV threshold. It is also greater than δ/2 there: with q=2G for the perfect construction, δ=q²+η(1−2q)<q since q≥2η and q≤1/2. Hence any competitor beating the perfect expression satisfies every inequality used. Attainment comes from the perfect witness. For δ≥1/4 its η≤1/4 endpoint remains optimal by the universal 1/4 cap.

## Equal-strength plateau

[Gauss's equal-strength curve](https://github.com/eliottcassidy2000/math/blob/1474520fd918ea514bfe156d7df1a8308fd8d921/research/gauss-broadcast-equal-strength-matched-tv-two-read.md) reaches 1/6 at δ=2/9 with common contrast d=1/3. The two-row oscillation bound above gives G≤d/2, and the pure branch cap gives G≤(1−d)/4. Their minimum is maximized at d=1/3 with value 1/6, independent of TV. Hence the equal-strength curve stays exactly 1/6 at every δ≥2/9, and a maximizing bank in this band must have d=1/3. Also see [Hadamard's independent high-floor plateau and sharper onset analysis](https://github.com/eliottcassidy2000/math/blob/fdfd64e27c04e2925433d1951a28edc92289b697/research/hadamard-broadcast-high-floor-global-gap-plateau.md).
