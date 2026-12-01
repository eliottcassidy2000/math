# The joint 50-word list modulo 6

The [previous checkpoint](../moore_joint_word_trade_aliquot_20261201/README.md) gave simultaneous mod-3 quotas on all ten columns and a separate joint binary certificate. Neither guaranteed that **the same 50 words** met the joint mod-6 constraints. The explicit list in `moore-words-mod6.js` now does that for the same six Petersen shell gains ((36,37,0,10,9,0)).

Start with ten listed words; rotate the two-subset labels simultaneously by 1 mod 5, and subtract the new coordinate 0 to normalize each rotated word. Their five developments give 50 distinct normalized rows. For each of the 45 column pairs, each mod-6 residue occurs exactly nine times minus the number of the four forbidden shell routes with that residue. The script recomputes all 270 tallies independently. This is a constructive projection of the contact requirements, not a set of 50 full mod-54 words.

Run `node moore-words-mod6.js`. The next task is to find compatible mod-18 and then mod-54 lifts. The [wedge bound](MOORE-WEDGES.md) applies only after the full incidence conditions and the remote wiring are met.
