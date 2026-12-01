# The joint 50-word list modulo 6

The [previous checkpoint](../moore_joint_word_trade_aliquot_20261201/README.md) gave simultaneous mod-3 quotas on all ten columns and a separate joint binary certificate. Neither guaranteed that **the same 50 words** met the joint mod-6 constraints. The explicit list in `moore-words-mod6.js` now does that for the same six Petersen shell gains ((36,37,0,10,9,0)).

Start with ten listed words; rotate the two-subset labels simultaneously by 1 mod 5, and subtract the new coordinate 0 to normalize each rotated word. Their five developments give 50 distinct normalized rows. For each of the 45 column pairs, each mod-6 residue occurs exactly nine times minus the number of the four forbidden shell routes with that residue. The script recomputes all 270 tallies independently. This is a constructive projection of the contact requirements, not a set of 50 full mod-54 words.

Run `node moore-words-mod6.js`. The next task is to find compatible mod-18 and then mod-54 lifts. The [wedge bound](MOORE-WEDGES.md) applies only after the full incidence conditions and the remote wiring are met.


## A linear prefilter for mod 18

For a seed entry write \(w_i=u_i+6x_i\), with \(u_i\in\{0,\ldots,5\}\) the given mod-6 seed and \(x_i\in\mathbb F_3\); keep \(x_0=0\). For each developed pair and mod-6 bucket \(r=(u_j-u_i)\bmod 6\), the next digit of the difference is
\[
 z=x_j-x_i+(u_j-u_i-r)/6 \pmod3 .
\]
The normalizing shift drops out of the pair difference. Match the sum of \(z\) in every bucket to the desired count-weighted sum for the three mod-18 residues above \(r\). The 270 resulting linear equations for this particular ten-seed list have **rank 46 in 90 variables** and are consistent, leaving dimension 44. This proves only that the first moments of the buckets can be lifted; the full histograms still need to be matched. A second necessary test is to match \(\sum z^2\bmod3\) in each bucket. Together with the bucket size and first moment this fixes each count modulo 3, so an exact remaining defect has to transfer multiples of three between bins. The prefilter is replayable with `node mod18-linear-replay.js`.
