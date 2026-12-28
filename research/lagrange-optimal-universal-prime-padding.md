# Optimal input-independent complementary prime padding

For an odd original order n>=9, the fewest complementary-pair additions in one schedule fixed on the labels and working for **every** regular input is
```
L = ceil(log2((n+1)/2)).
```
This sharpens the [logarithmic input-independent construction](https://github.com/eliottcassidy2000/math/commit/33fca45086ab041f42017ef18a4d9d2326be2e69). It is a different requirement from the [input-dependent two-vertex construction](https://app.slack.com/archives/C0CR5PHT4LR/p1798427583379239), which may inspect the old modules and split them in a single step.

At each step add x→y; among the old 2m+1 vertices let x beat any m and y beat the complement. Regularity is preserved and no new proper nonsingleton module arises. Indeed a new module with exactly one newcomer has a nonempty old intersection, which is an odd internally regular module, making the new size even; a module with both newcomers cannot have an old outsider because its two incidences are opposite. An old module survives exactly when its named vertices all receive the same incidence bit at every step.

Lower bound. Every prescribed triple can be a module of some regular tournament on any odd n>=9. At nine vertices use a directed triangle whose three slots are directed triangles, with the prescribed sites in one slot. Extend by complementary additions uniform on that triple: at all larger stages enough old vertices outside it are available to supply x's required wins. Thus if any three original labels have the same length-L signature, some input retains that module. At most two labels can use each signature, forcing 2^(L+1)>=n.

Upper bound. Write n=2m+1. Among L-bit strings, take m complementary pairs of words with each complementary orbit used at most twice. Total capacity in pairs is 2^L, and m<=2^L−1. In an orbit not filled to capacity add one extra word for the remaining original label. Translate all signatures by XOR with that extra word so it becomes zero; complement pairing and multiplicities are unchanged. Thus each bit has exactly m ones on the originals and each full signature appears at most twice. At step j choose those m old labels plus one from each of the first j−1 added pairs for x's wins. This is exactly the required count. Old nonsingleton modules all had size at least three because the original tournament was regular. They are all split by the signatures. No new modules arise, giving the claimed exact optimum within this extension model. For n=5,7 regular tournaments are already prime by the elementary module bound n>=3s for a proper module of size s>=3.

This preserves all original labeled arcs and all named subcards, and does not imply that a fixed two-vertex schedule is impossible in a model allowing other kinds of extensions. It also does not change the unresolved adaptive reconstruction upper bound.
