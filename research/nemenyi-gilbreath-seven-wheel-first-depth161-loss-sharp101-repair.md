# First online loss of row 161 under the seven-test wheel

Starting from the [online four-million certificate](https://github.com/eliottcassidy2000/math/blob/0cda82a87c8125565ec0e33e8f9cfcbfcb32ea08/research/nemenyi-gilbreath-four-million-online-seven-prime-row161.md), keep the same seven prime tests Q={3,5,7,11,13,61,151}. **The first append at which row 161 is not forced binary is 4,837,802**, endpoint 83,064,031. The online register then renews at row **165**. The actual tape is already binary at row 161 there; [its first loss at that depth](https://github.com/eliottcassidy2000/math/blob/9bef9ff49c312fbaa488237aedb1c9789fa2ebf4/research/euclid-gilbreath-eight-million-actual-sharp-row174.md) is not until append 5,418,137. The observed composite alternatives at this earlier jump do not shift the terminal prime, and supplying the exact endpoint alone cannot remove them.

All earlier row-161 cells were certified by the online run; only the new rightmost cell, left index 4,837,640, can turn nonbinary on this append. Its bad cylinders and prime-factor rejection lists are:

| Changed raw gap indices (zero-based) | Half-gap changes | New height | Complete rejection list |
|---|---|---:|---|
| 4837673, 4837674, 4837684, 4837686 | 9→7, 15→17, 3→5, 9→7 | 2 | 101, 593, 643, 1063, 1279, 78139, 140071 |
| 4837681, 4837682, 4837684, 4837686 | 76→78, 5→3, 3→5, 9→7 | 4 | 101, 593, 643, 1279, 3529, 23537, 140071 |
| 4837679, 4837680, 4837684, 4837686 | 16→18, 17→15, 3→5, 9→7 | 2 | 29, 101, 593, 643, 1279, 140071, 2864203 |

This is an exact three-cylinder enumeration at that cell, not just three counterexamples. The cylinders all change gaps 4,837,684 and 4,837,686, with their other two edits disjoint. The unique minimum **ceiling for one extra test** (i.e. smallest successful extra prime) is therefore **101**. Exactly {101,593,643,1279,140071} are possible choices for a one-test repair. The smallest choice retains the old ceiling 151. If measuring one raw magnitude rather than adding a test, either 4,837,684 or 4,837,686 suffices on the actual reply, and these are the only single-gap repairs. Zero new observations cannot repair the row relative to Q. None of this proves that 101 suffices for later appends.

## Replay

Use the singleton-restart method in the linked four-million certificate. For the open-path scan, the forced restart cut is 4,190,208, expected position 71,304,271. The last singleton at or before 4,194,304 is 4,194,302; truncate the seed to that singleton. Later exact reconstructions use no future bands. With cut 161, stop on the first append for which any open state has a required renewal deeper than 161. The highest open-register state count is 66 before that jump.

For the cylinder census, recompute forward reachability through append 4,837,802, retaining all terminal positions, and cut the local factorization at the forced layer 4,837,290, position 83,054,261. On the last width-162 cone, run the [factor collection over bad diagram leaves](https://github.com/eliottcassidy2000/math/blob/2ddf7769d826727723f33d35572092b5dfd0c89b/research/shannon-gilbreath-million-prefix-sharp-146-one-prime-augmentation.md), with this forced position as the local starting coordinate. At each bad leaf accumulate both the factor set and the indices where its prescribed options differ from the actual tape, as in the [mixed measurement replay](https://github.com/eliottcassidy2000/math/blob/fd38b83f55fca6126142ea6edaa78c42750908a8/research/nemenyi-gilbreath-two-million-mixed-prime-gap-frontier.md). Unspecified blocks can always stay actual. This yields the table and the common one-test and one-read intersections. The exact prime endpoint is audit output, not a checker input.

This is the first failure of a particular coarse panel at a particular depth, not the first failure of actual Gilbreath behavior.
