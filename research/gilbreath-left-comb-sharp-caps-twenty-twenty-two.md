# Exact left-comb synchronization at even caps 20 and 22

Extend the [sharp even-cap-ten result](https://github.com/eliottcassidy2000/abstract-structures/blob/34fdef0194adad61749e390e0d8b9f9eb31e30ee/abstract-concepts/gilbreath-left-comb-realization-sharp-cap-ten.md). An unknown odd input sits at the left, with even suffix bounded by 2b. In scaled coordinates the odd index obeys f_k(x)=max(x−k,k−x−1), driven by the left wall k of that actual scaled suffix. With s folds let h be the largest initial index for which every x in [0,h] can be sent to zero by one suffix.

For b=10 and b=11 the exact answer is:
```
h = 2^s−1              for 0≤s≤4;
h = bt+15              for s=t+4 and 1≤t≤T;
h = bt+14              for s=t+4 and t>T,
```
where T=3 for b=10 and T=2 for b=11. Thus for sufficiently long horizons the gap from the free-drive optimum is exactly one index, or two height units. It is not a claim about branching odd paths or actual prime inputs.

## Upper bound

The usual free interval bound is bt+15 for t≥1. At equality, the drive is forced to consist of t maximal siblings b followed by (8,4,2,1): backward preimages of [0,h] have largest endpoint k+h and contain zero iff k≤h+1; inductively H↦H+min(b,H+1) gives both the bound and the forced choices at equality. Working backward from the target also shows that failure to attain this integer optimum leaves at least one unit of loss.

The [zero-corridor argument](https://github.com/eliottcassidy2000/abstract-structures/blob/34fdef0194adad61749e390e0d8b9f9eb31e30ee/abstract-concepts/gilbreath-left-comb-realization-sharp-cap-ten.md) says that the forced t copies of b leave an initial scaled suffix of the form (b,0^(t−1),u,v,…), with u=b−8 for the next sibling to be 8. Its next output can be 4 only if the t-fold iterate of |u−z| on v reaches 4 or 12. But the largest value it can reach is max(u,b−tu). Here u=2 or 3, so this fails exactly beyond T=floor((b−4)/u), unless an earlier obstruction already intervened. There is no earlier obstruction by the explicit witnesses next.

## Attainment by a four-state tail orbit

For s≤4 the descending powers of two realize the usual dyadic drive. For the short equality cases use the following scaled suffixes:
```
b=10: (10,2,6,0,1), (10,0,2,8,0,1), (10,0,0,2,10,2,1).
b=11: (11,3,7,1,0), (11,0,3,10,1,3).
```
Their left walls are t copies of b followed by 8,4,2,1 (checked by the adjacent-difference rule).

For all larger t, choose a tail z of length four. The row after t−1 folds of (b,0^(t−1),z) is (b,G^(t−1)(z)), with
```
G(z₀,z₁,z₂,z₃)=(z₀,|z₁−z₀|,|z₂−z₁|,|z₃−z₂|).
```
Indeed each remaining corridor zero preserves the first tail coordinate and shifts the other coordinates by G. For b=10 the tail (3,0,1,1) has period four under G; for b=11 the tail (4,1,2,0) has period four. In either case choose z from that cycle to align G^(t−1)z with the displayed tail. All their coordinates are within the cap. The left wall of (b,aligned tail) is (b,7,4,2,1), so the complete drive has t copies of b followed by 7,4,2,1. The last four maps synchronize [0,14], and each prepended maximal sibling adds b. This attains the claimed bound.

The distinction is exactly a realizability check on the shared suffix: its two visible sibling readings cannot be picked independently, but a different terminal target gives a periodic family of actual witnesses.
