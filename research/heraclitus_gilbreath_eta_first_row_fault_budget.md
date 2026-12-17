# A last adaptive read repairs noisy first-row eta gaps

The [two-consecutive-gap inverse](https://github.com/eliottcassidy2000/math/blob/45afe08d91dfa0f8df66d90b740842a032f0b7b5/research/gilbreath-eta-two-gap-unmarked-prime-reconstruction-through-64-bit.md) gives a simple error-correcting code on fresh eta rows of actual consecutive primes above 3 and below 2^64. The observer gets one number per queried gap, may see e substituted values and s marked erasures, and has no starting prime, index, or ordinary gap. Require that the block include at least 4e+2s+2 first-row coordinates so the last query may choose either of the last two. For e≥1:

- 4e+2s+2 fixed consecutive reads always suffice.
- 4e+2s+1 reads suffice with exactly one possible adaptive query, at the end. In particular, one false value takes at most five queries, based on a four-coordinate fixed prefix. Four fixed consecutive reads do not suffice even with no erasures. The optimum over arbitrary fixed five-site banks is not established here.

This decodes the entire prime block in the first-row observation model: recovering its absolute coordinate at any index lets us walk to all other positions by consecutivity. It is not a decoder for noisy deep rows alone.

## Fixed reads and the two-candidate guarantee

Two different prime blocks cannot agree on two adjacent eta gaps, because then the two-gap inverse recovers the same triple at the same offset, which determines both blocks. Their agreement sets are therefore independent sets of a path. A consecutive bank of m sites has Hamming distance at least floor(m/2), giving unique recovery when floor(m/2)>2e+s. One explicit decoder can enumerate the finite lists consistent with a noiseless adjacent pair and filter by all received values. In the fixed bank there are more than 2e+s disjoint adjacent pairs, so at least one is clean and unerased.

For feedback, take the first 4e+2s sites and partition them into 2e+s consecutive disjoint pairs. Ignore the pairs touched by erasures; at least 2e pairs remain intact. A candidate consists of an actual prime block compatible with all but at most e un-erased reports. Each candidate disagrees with the received transcript in at most e intact pairs, counting a pair once even if both entries disagree. No intact pair can match two different candidates.

If there are L candidates, each intact pair must be spoiled in at least L−1 of them. Count spoiled candidate–pair incidences: 2e(L−1)≤Le, so L≤2. If L=2, equality implies there are exactly 2e intact pairs, both candidates have spent all e errors, and the initial reads have consumed all s erasures. If the observer has two candidates, at least one of the next two sites distinguishes them (otherwise they agree on an adjacent pair). Query that site; no substitution or erasure remains. With one candidate the decoder can finish without another query. The prefix list is finite, computable by adjacent pair inverses plus elimination: at least e≥1 pairs are clean and intact for every surviving candidate.

## A checkable four-coordinate obstruction

The consecutive blocks
```
23279,23291,23293,23297,23311  →  23285, 3882, 7765, 27188
46567,46573,46589,46591,46601  →  23285,62108, 7765, 38830
```
have ordered eta-gap words at distance two. The mixed transcript (23285,3882,7765,38830) is one replacement from each. Trial division of the primes and of every integer between the endpoints verifies consecutivity; direct differences of squares divided by 24 give the displayed words. Thus comparison of noisy first-row words with four consecutive reads genuinely loses information, despite noiseless recovery with any adjacent pair.

The factor 4e+2s+1 is a sufficient observer budget for e≥1, not a lower bound for arbitrary adaptive policies. No sharpness beyond the stated four-coordinate obstruction is claimed. For e=0 the fixed-bank result gives 2s+2 sufficient without feedback.
