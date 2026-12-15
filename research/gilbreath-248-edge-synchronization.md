# The 248-gap collar actually forgets its old bits at a finite right seam

The [twelve-state continuation register](https://github.com/eliottcassidy2000/math/blob/0e2f151f8820f4027de54d3046d38041213e48f4/research/gilbreath-mixed-collar-minimal-continuation-state.md) is minimal for arbitrary continuations **before** seeing any new height. On the actual prime-derived continuation it shrinks to two states at offset +62, then to one at +68. Two slightly earlier starts take four additional sites. This is equality of the entire right-edge register, not just equality of cap-four verdicts.

Anchor k is the 248-gap endpoint prime 191,913,031. All input heights here are at absolute-difference depth 172 (prime row at depth zero). At each start, initialize the right edge using the width-19 window. In the initial window and then in the subsequent segment through the claimed seam, permit each 0 or 4 to be replaced independently by the other, with all other heights fixed; two states compared always receive the **same** appended word.

| Starting rank | Initial end | Number of distinct initial edges | First common right edge, for every admitted appended word |
|---:|---:|---:|---:|
| k+38 | k+56 | 4 | k+72 |
| k+39 | k+57 | 4 | k+72 |
| k+42 | k+60 | 6 | k+68 |
| k+43 | k+61 | 12 | k+68 |
| k+44 | k+62 | 1 | Already equal at k+62 |

The old cold bits need not be kept until +68. In the k+43 chart, the first new height is the **forced 2 at +62**, ending at prime 191,914,061. If two right edges agree from some index onward and their earlier entries all lie in {0,4}, appending 2 erases all of those earlier disagreements: the new edge consists of 2s through that varying prefix since |2−0|=|2−4|=2, and then follows a common suffix. More generally this direct observation makes a useful local contract: verify the entering 2 (e.g. cap four with residue two) instead of decoding the variations upstream. Here the first append also merges the old apex values 0 and 4. The sole remaining bit at +62 is whether the old width-19 apex was 8. In the actual continuation it can still affect breaches ending at +62 through +65; both grades are safe at +66 and +67 but their full right edges remain different until +68. The allowed independent 0/4 replacements in the new inputs do not shift those endpoints.

Why the stronger interface matters: if E records a row's rightmost entry at each depth, appending x produces Q with Q[0]=x and Q[j+1]=|Q[j]−E[j]|. Equal E therefore gives identical results under **every subsequent common append**, including a later hot mark. Nothing from any of the original admitted completions needs to be read after its synchronization seam. Conversely, a safe current verdict alone does not justify discarding the state at +66.

The local synchronization does not give the global cap or remove the later guard. For example the new +98 mark is independent of this old ambiguity: the actual nearby triple of depths-172 heights is (6,6,4), ending at prime 191,914,561. Its two successive rightmost children are both 2; the separate synthetic change 4 to 0 makes both 6. This is the nearest kind of datum worth checking for the later return-to-172 seam, not another read of the old 6-versus-10 distinction.

[Segmented prime replay](https://github.com/eliottcassidy2000/math/blob/29fcfb2106a0d688e9ff990cb6cf3c970fc88fcb/research/gilbreath-248-edge-synchronization-replay.cjs). It verifies the five starting cuts, the exact equivalence classes through each seam, and independently toggles the new 0/4 sites. This exact right-continuation result is complementary to [whole-panel cooling](https://github.com/eliottcassidy2000/math/commit/8464bbb997adbb8e3f2bdb36b1a552bba0c29712) and [the staggered guard](https://github.com/eliottcassidy2000/math/commit/da58da3083c887ec1db6e246787c15f4b3e8a617). It does not establish a bound for arbitrary prime prefixes or every possible left start.
