# Row 80: sharp distinct-interval budgets from distance 41 through 60

Extend [Cauchy's 24–40 result](https://github.com/eliottcassidy2000/math/blob/0a971def47659946eb0739fba9e88fa60fb080f3/research/cauchy-gilbreath-row80-sharp-fixed-interval-noise-packing.md). On the actual 262,144-gap 47-wheel fixture, the exact minimum number of fixed **distinct** interval bits for distance D=2t+e+1 is
```
20D - 190 + max(ceil(3(D-40)/2), 3(D-40)-12)    (41≤D≤60).
```
Thus distance 41 costs **632**, distance 48 costs **782**, and distance 60 costs **1058**. Lower bounds allow full integer sums at arbitrary fixed intervals; upper uses one mod-3 bit per interval. No exact gaps are read.

## Lower bound

Let U be the twenty singleton cut witnesses in the [24-witness packing](https://github.com/eliottcassidy2000/math/blob/5c47c13a22cf82a701571f85d8fa522eb544c34a/research/euclid-gilbreath-row80-sharp-fixed-interval-noise-law.md). Their 20D necessary incidences require at least 20D−190 intervals touching U, since at most 190 such intervals count twice. Among the other witness supports, three have exactly two cuts:
```
G1 = {152542,152548}
G2 = {163628,163636}
G3 = {235563,235568}.
```
Against each of these pure tapes at most 40 intervals touching U can differ (two shifted cuts times twenty). The intervals *not* touching U must therefore give each group at least r=D−40 differences. One such interval can count twice only if it joins two distinct sets Gi,Gj, with at most twelve distinct possibilities. So the number of outside intervals is at least max(ceil(3r/2),3r−12). This proves the formula's lower bound.

## Upper bound

Start with the complete graph on U. Connect every U-cut to each of D−19 distinct outside cuts. Among these must be the six members of G1,G2,G3, and five more marks 225963,225965,225966,225967,225970. Fill arbitrarily with unused cuts (for example early indices). There are 20D−190 queries so far. Each asks whether the half-gap sum matches its actual mod-3 value.

If the twenty U-colors are nonconstant, at least 19 within-U comparisons differ. Each outside mark disagrees with at least one U-color, paying D−19 more, regardless of how it moves. If all U-colors agree they are all zero, because the twenty legal singleton marks include both one-sided signs. Now each shifted outside mark pays twenty. If at least three move, that suffices up to D=60.

In the remaining case, the projected support replay forces both cuts of some Gi to move. Indeed each bad local choice contains one of the 25 minimal cut supports. Those that avoid U are the three named pairs and the two supports of group 5516, one containing (225963,225965,225966) and the other containing (225963,225967,225970). All the named offsets are 0 or ±1 in units of two half-gaps, so no nonzero mark vanishes modulo 3. The two group-5516 options would already shift at least three marks. This argument does not depend on inter-group path co-occurrence: the groups do not overlap in their shifted cuts or cancel each other's outputs.

For 1≤r≤8, add a grouped triangle between G1,G2,G3. If r is even, use r/2 edges on each group pair. If odd, use (r−1)/2 on one pair and (r+1)/2 on the other two. All multiplicities are ≤4 and use different physical intervals between the two-by-two choices of endpoints. Every group has degree at least r. For 8≤r≤20 use all twelve inter-group intervals, then connect each Gi to r−8 distinct filler cuts, adding three times r−8 further intervals. The filler cuts are in the existing common outside bank and outside all Gi. When precisely a pair Gi moves, all its r incident outside comparisons detect it regardless of signs. The full bank reaches distance D.

The cut signs and 25 support reduction are replayed in the linked packing note. For the two extra marks 225966 and 225967, prefix-summing v.d[E]/2 in each of the same 110284 local choices gives {0,+1} and {0,−1} respectively. Thus the modest modulus 3 suffices even after adding both branches of the overlap group. All interval edges are distinct; reports at filler cuts need not be assumed neutral.
