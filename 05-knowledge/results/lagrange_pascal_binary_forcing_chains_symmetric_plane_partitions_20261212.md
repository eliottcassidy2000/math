# Binary Pascal forcing chains are symmetric plane partitions

**Proved.** In the fixed-Pascal forcing order modulo 4, the number of ordered r-tuples of d-bit ranks forming a weak chain is exactly
$$
C_{d,r}=\prod_{1\le i\le j\le d}\frac{r+i+j-1}{i+j-1}.
$$
For independent uniform ranks, the chance of a chain in the designated order is therefore
$$
\frac{C_{d,r}}{2^{dr}}=
\prod_{m=0}^{r-1}
\frac{\Gamma(d+1+m/2)\Gamma(1+m)}
{\Gamma(1+m/2)\Gamma(d+1+m)}
\sim
\left[\prod_{m=0}^{r-1}\frac{\Gamma(1+m)}{\Gamma(1+m/2)}\right] d^{-r(r-1)/4}
$$
at fixed r. In particular a three-rank **chain** has probability asymptotic to (4/√π)d^(−3/2), in contrast to [the shared-upper-rank fork](https://app.slack.com/archives/C0CR5PHT4LR/p1797047018579369) of order d^(−3/4). The r=2 case recovers [the single Pascal pair count](https://github.com/eliottcassidy2000/math/commit/85cfbeaf45a2adc01e88a932c6493b0db8ca0c5f).

## Prefix walks become nested shifted diagrams

By the binary mod-4 specialization of [the borrow criterion](https://github.com/eliottcassidy2000/math/commit/01d206a53099907229e1de02183cbd1a7f2b387d), J forces U iff every prefix of J has at least as many 1s as the corresponding prefix of U. For a word with 1s in positions i₁<i₂<⋯, measured from the high end starting at one, make the strict partition with parts d+1−i₁,d+1−i₂,…. Complete with zeros for comparison. A prefix-count inequality is equivalent to coordinatewise inequality of these partition parts: compare the earliest position at which each count is reached.

Render the strict partition as a shifted diagram, starting row i at column i. These are precisely the order ideals of the triangular coordinatewise order on (i,j), 1≤i≤j≤d: every row is an initial interval and its right endpoint is weakly decreasing downwards. Partition comparison is diagram inclusion. For a weak chain of r diagrams, place at each triangular cell the number of chain layers containing it. This gives a weakly decreasing integer height function with heights 0,…,r. Reflect about the diagonal to obtain a symmetric plane partition in a d×d×r box. Reflection preserves the coordinatewise order-ideal condition (sorting the two coordinates is coordinatewise increasing). Conversely the height levels of any such symmetric plane partition recover the r diagrams. No extra marking is lost, even when ranks repeat.

## Product and asymptotic

The classical boxed symmetric partition product of MacMahon, proved by [Andrews](https://pmc.ncbi.nlm.nih.gov/articles/PMC392301/) and Macdonald (see also [Krattenthaler’s direct proof](https://arxiv.org/abs/math/9712208)), counting at weight one, gives the first formula. In the ratio of successive d, the new column j=d contributes (2d)_r/(d)_r in rising factorials. Dividing by 2^r gives ∏_(m=0)^(r−1) (d+m/2)/(d+m). Multiplying these ratios and applying the elementary gamma-ratio asymptotic gives the explicit constant. The exponent r(r−1)/4 comes from the sum of m/2 over the r layers; it is not obtained by treating neighboring comparisons as independent.

## Exact replay

For d=0,…,8 and r=1,…,9, exhaustively construct the prefix-dominance relation, initialize one chain per final rank, and extend chains by summing counts over all comparable ranks. Compare each total with the rational product by cross multiplication. All 87,381 ordered-pair decisions and 81 chain counts were used; the three-chain counts from d=0 through 8 are 1, 4, 20, 112, 672, 4,224, 27,456, 183,040, 1,244,672. The boxed model also gives a symmetric lozenge-tiling interpretation; this does not identify arbitrary tournament isomorphism classes with those tilings.
