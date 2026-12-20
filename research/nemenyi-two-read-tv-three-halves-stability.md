# A three-halves TV penalty for two-read feedback

Let R be a fair binary root. Compare a family of binary reports with the independent star using exactly the same root/report marginal channels. Suppose every root-plus-two-report marginal is within total variation δ of its star marginal. Write A and F for best adaptive and fixed two-read success, and A₀,F₀ for their star counterparts. Then

    A − F ≤ A₀ − F₀ + 3δ/2.

For each root value r the joint pair probability table's difference from the star is a checkerboard, with entries ±c_r. Its total TV (including the root) is 2(|c_+|+|c_-|). Either fixed value of the first report contains exactly half this TV. An adaptive policy uses at most two first-report branches and its correctness event changes by at most δ/2 on each: within a branch the signed measure has mass zero, by exact matching of the first marginal channel. Optimize to obtain A≤A₀+δ.

For the fixed bank, choose an optimal star pair and keep its star decision rule when evaluated on the actual law. Flip report labels so each channel's likelihood ratio is increasing. The star rule that predicts plus when the product of the two likelihood ratios is at least one is monotone (take limits for zero probabilities, or choose an increasing extension on star-null outcomes). Its plus region is either constant, one coordinate, AND, or OR. Such a region sums the checkerboard over a set with imbalance at most one. The correctness probability changes by at most |c_+−c_-|≤δ/2. Thus F≥F₀−δ/2, proving the result.

For zero entries a direct verification of the monotone tie prescription uses P(+|R=+)/P(+|R=−)≥P(−|R=+)/P(−|R=−) after orientation. If one outcome of a channel has both probabilities zero, remove that constant report or define its tie decision consistently. For deterministic opposing evidence, the product comparison can be undefined only at an observation impossible under both root signs, where either label can be assigned consistently. Equivalently take a convergent subsequence of monotone star decisions after arbitrarily small symmetric probability smoothing. Matching the root/report channels and keeping actual Bayes decision out of the fixed-loss estimate are essential to the proof. The next section gives a sharp example.

Compare the [sharp baseline for independent binary stars](https://github.com/eliottcassidy2000/math/blob/ba2edbed3cef31932ae9bf38b6b572780083c04f/research/gauss-broadcast-asymmetric-two-read-global-star-optimum.md) and the [checkerboard 2δ bound](https://github.com/eliottcassidy2000/math/blob/53354fb7d642e2e84c2d8b9f83608b552ce91686/research/riemann-broadcast-two-read-shared-channel-tv-stability.md). A bound permitting mismatched singletons would require accounting for the extra row and column terms.

## Sharp already with three reports

The coefficient is attained with three reports (the smallest possible bank for a nonzero adaptive gain). In the star, let the three conditional probabilities of bit 1, for root plus and minus respectively, be (2/10,1/10), (6/10,2/10), (9/10,6/10). Use x,y,z=+1 for a zero bit and −1 for a one bit. Modify the full joint probability by

    ΔP(r,x,y,z) = r(-xy+xz-yz)/40000.

All sixteen probabilities stay strictly positive. Summing over the third report leaves a signed checkerboard of magnitude 1/20000 per cell of each root slice, so each TV is 1/5000 and each root/report marginal is unchanged.

Here are the integer Bayes scores in units of 1/4,000,000 (each entry sums the larger root likelihood on each transcript).

    law        fixed XY   fixed XZ   fixed YZ   adaptive X   adaptive Y   adaptive Z
    star       2800000    2600000    2840000    2840000      2840000      2840000
    changed    2800400    2600000    2839600    2840800      2840000      2839600

The best adaptive policy on the changed law starts with X, reads Y on zero, and Z on one. The exact gain is 1200/4000000 = 3δ/2, up from zero in the matched star. Two reports cannot show any feedback advantage because a fixed bank can read both. This is sharpness relative to the *same* star, not relative to the maximum gain over all stars.
