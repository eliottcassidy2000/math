# A dimension lift carrying the unsigned Griesmer obstruction

The [rank-six bank](https://github.com/eliottcassidy2000/math/blob/a3feafc765e57fced86ec6d480b2ddc9a4f33d31/research/rank-six-griesmer-sharp-automatic-unsigned-cutoff-41.md) is not an isolated exceptional rank. It produces an exact unsigned obstruction in every larger rank. The construction is a full binary cube of suffixes, retaining the original column as a named prefix.

## Exact distance of the lift

For a binary multiset B of nonzero columns v in dimension k, let L_r(B) contain all (v,z), z in {0,1}^r, for each occurrence of v. Write n for its original length and d_p for the minimum nonzero functional weight over F_p. For r≥1, the resulting length is 2^r n and the exact margin over every prime p is
```
d_p(L_r(B)) = 2^r min(d_p(B), n/2).
```
For a functional (a,b) with b=0, each original decision is repeated 2^r times. If b≠0, pair suffixes along any one coordinate where b is nonzero. At most one member of each pair is zero, irrespective of v. The bound 2^(r−1)n is attained with a=0 and b supported at one coordinate. This is a gluing in named pairs, not a probabilistic statement about independent samples. It proves full column span as well whenever the old margin is positive over the field.

## When it preserves binary optimality

If n=2d_2(B)=g(k,d_2(B)), the lift is Griesmer-optimal:
```
g(k+r,2^r d) = (2^(r+1)−2)d + g(k,d) = 2^(r+1)d.
```
Here g(k,d)=Σ_(i=0)^(k−1) ceil(d/2^i); split its sum at i=r. Every odd-field margin loss below d is multiplied by 2^r.

In particular, for each k≥6 set r=k−6 and use the cited rank-six seed. The new bank has length 80·2^r, binary margin 40·2^r, and a mod-3 witness of weight 39·2^r. Even if another mod-3 functional does worse in the seed, the same witness gives the stated upper bound. Any rank-k automatic unsigned cutoff, if it exists, is therefore at least 40·2^r+1. This lower bound is 5/8 of the scale 2^k, plus one. In the lift, no functional mixing prefix and suffix can realize the loss: every offending direction must come entirely from the named prefix.

A useful converse check for proposed constructions: if a bank is already at binary Griesmer length and n>2d, its full suffix cube costs (2^r−1)(n−2d) more columns than Griesmer. Thus the length=twice-margin condition is exactly the budget at which this lift transports a Griesmer obstruction without paying extra. No arithmetic height or descent estimate is asserted.
