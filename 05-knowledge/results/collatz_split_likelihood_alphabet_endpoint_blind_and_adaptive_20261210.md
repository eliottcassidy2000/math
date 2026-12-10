# Full split likelihood needs every color count blindly, but only eight endpoint-aware symbols

December 10, 2026. For the one-lift-swap residue channel, [exact TV preservation](https://github.com/eliottcassidy2000/math/commit/b33dc1111235cd0634986ff26a6b1542a6984461) needs at most six endpoint-blind reports, or one [local sign bit](collatz_lift_swap_parity_failure_and_exact_compression_gap_20261210.md). Full statistical sufficiency behaves differently.

* **Endpoint-blind:** to preserve the likelihoods, the report of the split needs **all \(b+1\) symbols** at every depth \(a>b\ge2\), even though the decoder sees the endpoint.
* **Endpoint-aware:** for each fixed total budget \(b\ge4\), at all sufficiently large depths \(a\), the exact minimum is **\(\min(b+1,8)\)**. At budget two the minimum is three, as already shown by the [budget-two likelihood test](https://github.com/eliottcassidy2000/math/commit/cf79e01165757e868e0894e80d282af2e265b5f9). The endpoint-aware budget-three minimum is not determined here.

A sufficient report means one preserving the posterior on all surviving starting classes under any strictly positive prior (equivalently one preserving all likelihood ratios). Randomization does not improve these minimum alphabets.

## The relevant quantity is a coefficient-to-background ratio

Let \(u\) be an endpoint's coarse address modulo \(3^b\), hence a particular two-letter word when it carries a defect. With split \(r\), the raw count at a fine endpoint in that class is \(B_{u,r}\) for most starts, and \(B_{u,r}+c_u(r)\) at the unique exceptional start. The common background and coefficient signs are those in the [mixed split table](collatz_lift_swap_exact_mixed_budget_tv_and_optimal_split_20261210.md). Conditional on the endpoint, two split values give the same posterior precisely when their ratios \(c_u(r)/B_{u,r}\) coincide, because the unchanged coordinates are proportional and the single distinguished coordinate must scale with them.

For every unit class \(u\), the background \(B_{u,r}\) is positive, even at the first applicable depth. Here is a small existence check avoiding any asymptotics. In each split choose the first \(b-1\) odd positions in the first \(b+1\) sites of the corresponding color blocks, avoiding the swapped position. There are at least two choices: there is at least one earlier odd position and a spare early site on its color. After any such choice, prescribing the coarse unit address specifies one exponent class of the last odd position modulo \(L_b=2\cdot3^{b-1}\), since it must supply \(u\) minus a known multiple of 3. The final occupied color has two full trailing subblocks of length \(L_b\) after its early sites because \(L_a\ge3L_b\) and \(b+1<L_b\). Neither trailing subblock meets a swapped site. Thus at least four valid words hit the given coarse class in that split. A single defect word coefficient has magnitude at most three, as seen in the word table (including the overlaps in the one-run class). The total count on the coarse fiber is \(3^{a-b}B_{u,r}+c_u(r)\), so \(B_{u,r}>0\).

## Why every pair of splits must be kept apart without observing the endpoint

For \(b\ge6\), the two-\(B\)-run words supply every interval \([t,t+3]\subseteq[0,b]\) as a split support, with all four coefficients nonzero. These intervals distinguish all the split counts: the set of anchors containing \(r\) is the interval \([\max(0,r-3),\min(r,b-3)]\), different for every \(r\) at \(b\ge6\). Thus for any two splits there is a word on which one coefficient vanishes and the other does not. The two likelihood ratios are different there, at endpoints with positive unconditional counts in both splits.

At \(b=5\), only counts 2 and 3 have the same interval memberships; their opposite signs in a two-run word separate them. At \(b=4\) the indistinguished interior set is \(\{1,2,3\}\); adjacent counts have opposite signs, and \(B^3A\) distinguishes 1 from 3 by its support. At \(b=3\), the four-count sign conflict from the [parity correction](collatz_lift_swap_parity_failure_and_exact_compression_gap_20261210.md) already distinguishes every pair. At \(b=2\), the pure splits have the same defect signs but different backgrounds, as in the linked likelihood test. Therefore any symbol shared by two splits would conceal different posteriors at some endpoint. This proves the blind result, including for a randomized encoder whose symbol supports would otherwise overlap.

## Endpoint-aware upper bound: at most seven nonzero entries and a zero group

At a given endpoint, the encoder can put splits with the same ratio in one class and label those classes arbitrarily; the decoder has the endpoint and can apply the same local convention. In a two-\(B\)-run word there are at most four nonzero coefficients. In \(B^iA^k\) there are also at most four. In the remaining form \(AB^jA^k\), the possible nonzero exponents are
\[
 0,1,2,j,j+1,b-1,b.
\]
So seven nonzero ratios and the zero ratio give at most eight symbols. This upper bound requires no depth limit.

## Endpoint-aware lower bound: pure ratios split at the next asymptotic order

Fix \(b\) and let \(a\) grow. Put \(m=3^{a-b}\), \(L=L_bm\), \(Z_r=\binom Lr\binom L{b-r}\), and let \(Z=\binom{2L}{b}\). Uniformly over coarse unit addresses and splits,
\[
 B_{u,r}=\frac{Z_r}{L_bm}(1+O_b(m^{-1})).
\]
For the unswapped windows, divide each color's \(L\) positions into \(m\) complete blocks at depth \(b\). With all chosen positions in separate blocks within a color, their addresses modulo \(3^b\) are independent uniform units, in their prescribed order. The last address is uniform among units and adding three times the previous sum preserves that uniformity. Repeated blocks affect only \(O_b(m^{b-1})\) words. Swapping the two positions also changes \(O_b(m^{b-1})\) words in total. Upon dividing coarse counts by the \(m\) lifts (and removing the single defect coefficient) this gives the displayed formula. Thus, for a fixed word, asymptotically distinct numbers \(c_u(r)/\binom br\) give distinct ratios, after removing the common scale.

The only leading tie needed below is between the all-blue and all-red counts at a word with both pure coefficients equal and last letter \(A=1\). The pure backgrounds there are actually different at the next order. To see it, use the *full* uncolored one-period operator \(F(z)=I+\mathbf1\ell_z\), since its quotient is the identity. Let \(X=I+zA,\ Y=I+zB\) with \(B:x\mapsto3x+2\) here denoting pullback. The remaining factors of the period are \(Y^{-1}X^{-1}F\). Pure red moves \(Y\) to the end, giving \(XY^{-1}X^{-1}FY\). Pure blue moves \(Y\) to the front, giving \(YXY^{-1}X^{-1}F\). Subtract the quotient commutators; the common-background difference is
\[
 \mathbf1\frac{z}{1+z}\,\ell_z(B-I).
\]
At an address ending in \(A\), the output is \(1\bmod3\), so \(B\) applied to its point indicator is zero. The leading term of the coefficient at degree \(b\) is therefore \(-[z^{b-1}]\ell_z\) on that address. It is negative and of order \(m^{b-2}\), by the same separate-block count for the uncolored budget \(b-1\). Lower coefficients are \(O_b(m^{b-3})\). This separates the pure ratios for large depth whenever their common defect coefficient is nonzero.

Now use the following word choices from the explicit run expansion:
* \(b=4\): a two-\(B\)-run word with degree support \([0,3]\) gives leading ratios proportional to \(1,-3/4,3/6,-1/4,0\), after a common sign. All five are distinct.
* \(b=5\): \(AB^2A^2\) gives coefficients up to common sign \((1,-2,2,-1,-1,1)\). After dividing by \(\binom5r\) the only tie is between the pure splits, separated by the preceding background calculation. This gives six.
* \(b=6\): \(AB^3A^2\) gives \((1,-2,1,1,-1,-1,1)\); again only the pure splits tie at leading order, and the background calculation gives seven distinct actual ratios.
* \(b\ge7\): \(AB^3A^{b-4}\) has nonzero coefficients at \(0,1,2,3,4,b-1,b\), with the same signed coefficient list in that order. There is at least one zero. After dividing by \(\binom br\), the three negative ratios are distinct, and the positives at \(2,3\) differ from one another and from the pure value; the two pure values separate at the next order. This gives eight.

At an endpoint where these ratios are all distinct, even an endpoint-aware randomized report cannot merge any two of the corresponding likelihoods. This proves the claimed minimum. The distinction is an exact one about posterior information in the symbolic residue model, not a statement about deterministic Collatz trajectories.
