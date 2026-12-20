# Sharp two-read feedback gain for any collection of asymmetric binary star channels

[Cauchy’s reflected family](https://github.com/eliottcassidy2000/math/blob/6d226aa314d2c752885169d2ef37c149d03fe94c/research/cauchy-broadcast-asymmetric-two-read-feedback.md) attains (3−2√2)/2 as a supremum. That constant is in fact sharp over **all** finite stars of conditionally independent binary channels, with a fair root and at most two distinct leaf reads. The proof also gives the exact best advantage at every fixed starting channel. This does not assert the same bound for general asymmetric **trees**.

Relabel the first output or the roots so that P(A=0|S=0)=α≥β=P(A=0|S=1). Set b=β, c=1−α, and t=α−β=1−b−c. The maximum over all permissible additions of leaves of the two-read adaptive advantage over the best fixed two-leaf set is
```
t·min(b,c) / [2(t+min(b,c))],
```
with value zero if the numerator vanishes. No additional leaves beyond two are needed to attain the bound on the closed stochastic parameter space.

## One-sided reduction

An adaptive policy starts with A and chooses a second leaf B after A=0 and C after A=1. If they coincide, there is no gain. Each leaf’s outputs can be oriented so larger outputs favor root 1. Write B=(u,v) for its probabilities of output 1 under roots 0,1 respectively, and C=(1−w,1−z). Define twice the branch gains over the A-only decision as
```
U=bv−(1−c)u,     V=cw−(1−b)z .
```
If either is nonpositive, its branch gains nothing and the other branch’s selected leaf already matches the policy as a fixed pair. So assume U,V>0 and b,c>0. Replacing B by (0,U/b) and C by (1−V/c,1) preserves the policy’s success under its selected branches. It can only **lower** the three fixed pair scores:
- For AB the other branch gain, doubled, is the positive part of ((1−b)U/b + (t/b)u − t). Setting u=0 cannot raise it. For AC the mirrored calculation replaces z by zero.
- For BC the new one-sided pair has accuracy (1+max(U/b,V/c))/2: its two distinctive outputs force opposite roots, and the ambiguous transcript is settled by the larger probability. The original pair already has accuracy at least the strongest singleton, and v−u≥U/b, w−z≥V/c. Thus its score cannot be smaller than the new pair’s score.

The argument uses only these three fixed pairs, so adding arbitrary other candidate leaves cannot improve the upper bound.

## Sharp bound after reduction

Denote the new one-sided strengths by v=U/b and w=V/c, and let M=max(v,w). The doubled gap g over the best of AB, AC, BC is
```
min(cw−[(1−b)v−t]_+, bv−[(1−c)w−t]_+,
    t+bv+cw−M).
```
The first two bounds give g≤min(b,c)M. Also bv+cw≤(1−t)M, so the last gives g≤t(1−M). Their intersection bounds g by tm/(t+m) where m=min(b,c). Equality occurs with both one-sided strengths v=w=t/(t+m): if c=m, the first positive-part term vanishes, the second is bM−t(1−M), and all three displayed candidates are mM. If b=m use the mirror. The cases t=0 or m=0 have zero gain from the same bounds or from the branch being already certain.

For fixed t, m≤(1−t)/2, with equality at a symmetric A. Thus the best doubled gap is max_{0≤t≤1} t(1−t)/(1+t)=3−2√2, reached at t=√2−1. This recovers Cauchy’s reflected construction, now with a global star upper bound. For strictly positive transition probabilities the result is a supremum, approached by perturbing the one-sided channels. A dynamic tree may have correlations between B and C after conditioning on the root; the pair comparison and transcript-product steps here use star independence.
