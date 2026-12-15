# Four adjacent Gilbreath cuts share one cap verdict, not one height

**FINITE-EXACT on a prime-derived row.** The [original width-17 collar](https://github.com/eliottcassidy2000/math/blob/2e671ad9c49b4373452c9c40ec0ccd819e3e953f/research/gilbreath_two_sided_cap_guard_exact_plateau_budget_20261215.md) has an adaptive two-read cap test. [The right-extension gluing calculation](https://github.com/eliottcassidy2000/math/commit/f5721ae13a965d636f4e69a7094683abe542f00b) and [arbitrary continuation register](https://github.com/eliottcassidy2000/math/commit/0e2f151f8820f4027de54d3046d38041213e48f4) concern different observers. Here all tests are translates of the same width, on one shared larger piece of the actual row.

Use the depth-172 row near ending rank k=10,655,463, where the ending prime is 191,913,031. Take the 33 entries ending at relative ranks 36 through 68:
```
2,0,2,2,24,22,24,24,0,2,0,2,4,6,4,4,0,0,0,2,2,2,0,2,0,0,2,2,0,0,0,2,2
```
At the 15 places with raw height zero or four let it toggle independently between those heights. This supplies mod-four residues and cap four at these places, with all other entries exact. These possible completions are synthetic, not alternative prime runs.

Recompute the depth-188 outputs for all width-17 windows starting at offsets 36,…,52 (ending-rank coordinates at the initial row). For every one of the 32,768 completions, the outputs vary only at start offsets 40 through 43; the other thirteen are constant. Let a,b,c be the flips at the physical addresses 44,48,50. The varying pack at 40,41,42,43 is exactly as follows, and no other flip changes it:
```
a+2b+4c    whole pack
0          10,12,12,10
1           6, 8, 8, 6
2           2, 4, 4, 2
3           2, 0, 0, 2
4           6, 8, 8, 6
5           2, 4, 4, 2
6           6, 8, 8, 6
7           2, 4, 4, 2
```
The original start 43 and its left neighbor therefore have the same breach predicate, while the start 44 to its right has height zero always. More strongly all four moving cuts have the common mux predicate c?¬a:¬b. In the branch with b=c=0, reading a distinguishes (central 10, left 12) from (central 6, left 8). That contrast transfers identically across the nonconstant cuts; outside that branch it is not a universal single-coordinate read. The exact central height is **not** a common register: masks 2 and 3 both give central height 2 but their inner heights are 4 and 0. A common unencoded cap verdict also loses information when gluing to a different partner, as the earlier right-extension example demonstrates.

For differences **within** the four-pack, the next fold never exceeds 2; the possible three-cell interior folds are (2,0,2) and (0,0,0). This does not certify the folds straddling the two ends or any unseen continuation. The finite finding fits the [boundary summary atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/capped-difference-word-boundary-summaries.md): reuse is justified across a specified displacement, not across a new unmarked boundary.

## Clean and one-wrong-reply prices

The clean common cap verdict needs exactly two adaptive binary queries (read c then the selected bit), while the complete four-pack takes exactly three, even with arbitrary XORs: the actual pack is unique on the three active bits. A fixed XOR sketch needs rank three even for the common verdict, since the mux has no nonzero translational invariance. A shift preserving the selector would have to preserve each of its two independent chosen bits. One changing the selector cannot compare those two independent bits as an equality on all inputs.

Allow one erroneous binary reply, with repeated queries permitted. Then the exact worst-case costs are:
```
target                     adaptive named bits   adaptive arbitrary XORs
all four cap verdicts               5                       5
entire four-height pack             7                       6
```
The five-read upper bound has a short direct protocol. Read c twice. If they agree, read the selected bit three times; if they disagree, the lie has been spent, so read c and then the selected bit truthfully. The six-read coded upper bound recovers three bits with the binary [6,3,3] code (use a rank-three parity check with six distinct nonzero columns). The exact lower bounds and seven-read named optimum are checked by finite minimax. The state is (S₀,S₁), bit sets of inputs compatible with exactly zero and one disagreement. A reply whose truthful half is P updates it to (S₀∩P,(S₁∩P)∪(S₀∖P)). A leaf is legal exactly when its union has a common output. Trying every available query and requiring both answer branches is exhaustive; restricting the original 15-variable problem to the three active flips gives the same lower bounds, since every other coordinate can be fixed. [Standalone sieve, fold, and minimax replay](https://github.com/eliottcassidy2000/math/blob/91a0aaa32d9d2732ac274ca11b46d2905c67f7c7/04-computation/gilbreath_sliding_mixed_collar_profile_and_noisy_read_20261215.cjs).

This is a local arithmetic fixture and observation model, not an infinite cap bound or a proof of the left wall.

## One faulty raw sum on the deeper conjunction

A different observer returns exact **raw contiguous sums**, not binary XORs, and a different target is the width-19 breach (starts 42 and 43), or the corresponding depth-190–198 local breach predicate in the supplied panel. The [clean interval study](https://github.com/eliottcassidy2000/math/commit/6dcb7ac51191764a2042f1d86fd9ffa57ca5b9ef) and the [deeper panel calculation](https://github.com/eliottcassidy2000/math/commit/cd7c50b3f0c1846e02d6e9744b272ae57ea6f0a6) give the same predicate: a=b=c=0. Its exact raw-sum prices in this supplied model are:
```
                         fixed       adaptive
one marked erasure         4             3
one arbitrary wrong value  6             5
```
For the upper bounds use the raw height at +44 and the raw sum over +48 through +50 (which includes the exact six). Their actual values 0 and 14 certify the conjunction. Repeat after an erasure in the adaptive observer; repeat each twice in the fixed observer. To handle a wrong value adaptively, take two copies of each and a third copy of the one that ever disagrees. Both sums cannot disagree, so at most five suffice. Three copies of each suffice nonadaptively.

For lower bounds fix every nuisance site except +46. The four variable raw heights at offsets (44,46,48,50), divided by four, are (a,d,1−b,1−c); arrange them in that order. Every contiguous sum, after subtracting the known constant and dividing by four, is a contiguous subset sum in these four places. A response outside its legal set gives the empty truthful half; otherwise partition the 16 inputs by that response. The same (S₀,S₁) minimax over ten nonempty contiguous choices verifies that four adaptive reads do not tolerate one wrong answer. Empty intervals give no information and cannot improve a worst-case bound. For a fixed bank, compare the two positive words with every negative word. A valid bank must meet each resulting distinguishing set at least twice for an erasure and at least three times for a wrong value. Exhaustive multisets of the ten queries give minima four and six. The adaptive erasure minimum of three also follows from the clean two-read lower bound by erasing the first response. The four-variable proofs remain lower bounds on the full tape, since a protocol must also work with the other nuisance bits fixed. [Small exact minimax and fixed-bank replay](https://github.com/eliottcassidy2000/math/blob/cb59cc427bd5b7fca10b2f22f7badbfcad23b501/04-computation/gilbreath_deep_collar_noisy_raw_interval_counts_20261215.cjs).

The nuisance address +46 is essential to this observer restriction. It is neither an additional active cap input nor an arithmetic failure of a verified prime row.

### Joint 55-window report: adaptivity saves two raw sums under a lie

For the [55-window main patch](https://github.com/eliottcassidy2000/math/commit/6dcb7ac51191764a2042f1d86fd9ffa57ca5b9ef), the four exact output classes on the active cube are (0,1,2,3,1,2,1,2), and the complete cap report merges 2 and 3. **Either joint report takes exactly six adaptive raw contiguous sums against one wrong reply.** The same four-variable minimax gives failure in five and success in six, beginning with offset +44. This is an exact equality on the original model, not just the four-variable restriction: between +44 and +50 the only toggles are those four model variables (+44,+46,+48,+50). Every one of the ten model queries lifts to a physical interval between its extremal named sites, with only supplied constants between them. Thus the finite protocol on the quartet computes the full report. One erasure takes exactly four adaptively by the clean three-read lower bound and repeating the erased read. This complements the [fixed eight-read cap bank](https://github.com/eliottcassidy2000/math/commit/d25b6ac769b56036d441fa1b5100c57db0bfd12a) and does not price the joined early satellite panel. [Replay of both exact minimax values](https://github.com/eliottcassidy2000/math/blob/0f42a0b52047baf469b43b02c4b929063ddaee0d/04-computation/gilbreath_deep_collar_noisy_raw_interval_counts_20261215.cjs).
