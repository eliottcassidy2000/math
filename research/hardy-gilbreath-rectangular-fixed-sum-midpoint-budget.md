# Exact midpoint budget for a rectangular fixed-sum fold

[Heraclitus's square output board](https://github.com/eliottcassidy2000/math/blob/630fba797b59426d58c69d1a8372239a1867e92a/research/heraclitus-gilbreath-exact-multistate-language-split.md) has semantic width one but requires m retained actual middle heights. For unequal lengths 1≤m≤n take positive even triples (u,x,v) of sum 60n, aiming to realize every pair in {6,12,...,6m} × {6,12,...,6n} as (|u−x|,|v−x|). The exact minimum number of middle heights is
```
n − floor(floor(n/2)/(m+1)) − floor(ceil(n/2)/(m+1)).
```
In particular one output letter on the left and n on the right already requires about n/2 arithmetic heights, even though the observable language remains a rectangle and can be split at a fresh one-vertex seam.

## From the middle height to two parity lanes

For the pair (6i,6j), the equations u=x±6i, v=x±6j force x=20n±2i±2j. Every sign choice gives positive even inputs since 1≤i≤m≤n and 1≤j≤n. Quotienting by x↔40n−x reduces the two possible unsigned labels to d=|i−j| and s=i+j. The allowed pairs of labels are exactly
```
0<=d<s, d=s mod 2, d+s<=2n, s-d<=2m.
```
In fact (s+d)/2 and (s−d)/2 reconstruct the larger and smaller requested indices, which can be assigned to their two shores. A bank must hit each such edge; a reflected duplicate never helps. This is an exact constrained deletion cover of the **old** arithmetic labels, not the cost of replacing them with a fresh semantic state.

For parity p=0 or 1, write the labels as 2a+p for 0≤a≤N=n−p. A pair a<b conflicts precisely when b−a≤m and a+b≤N. Minimize a vertex cover by maximizing its independent complement. Let h=floor(N/2), with low labels 0,...,h and high labels h+1,...,N. The high labels never conflict. Among low labels, independence is exactly spacing at least m+1. A low a conflicts with the high interval [h+1,min(a+m,N−a)] if that interval is nonempty. Only the last m low labels can have a nonempty high interval; a spaced low set can contain at most one of them. Delete that one low label if present and restore all high labels. It restores at least one label, so does not reduce the size of the independent complement. Therefore an optimum can always keep every high label and use only low labels with no high conflicts.

When N=2h is even, the safe low labels are [0,h−m] and the center h (use just h if the interval is empty). They contain a spaced set of size 1+floor(h/(m+1)), the maximum for the whole low interval: take that many points ending at h, stepping back by m+1. When N=2h+1 is odd, the safe low labels are just [0,h−m], giving floor((h+1)/(m+1)) spaced points, including zero when the interval is empty. On either lane the minimum cover is h+1 minus this safe packing size. Summing the two lanes gives the boxed count above. Choosing the omitted lows greedily and putting all other lows in the bank is an explicit construction; every retained unsigned label lifts with either sign.

The proof also gives an exact description of optimal alternatives. On each lane an optimal complement either keeps all highs and a maximum spaced safe-low set, or has one additional low label with a high conflict. In the latter case that label must conflict with exactly **one** high, the first high; every other high is kept, and the remaining safe lows must still attain the safe packing size with spacing relative to the additional label. If the conflict removed at least two highs, dropping the low would improve the solution. This recovers the square two-bank trade at m=n but also allows rectangular point placements where the optimal bank is less rigid.

## Replays and scope

Verified by brute force over label subsets for all 36 cases with 1≤m≤n≤8. Also checked against a separate dynamic program for all 2,080 pairs with n≤64: on each parity lane ending an independent list at b requires checking only its predecessor a, since a conflict with an earlier label would force a conflict with an adjacent pair of selected labels. The rectangle and fixed-sum arithmetic use synthetic words. They are not consecutive-prime witnesses or a claim that a prime-wheel language can always forget its original arithmetic state.
