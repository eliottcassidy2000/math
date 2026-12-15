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
