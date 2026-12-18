# Fold repairs compose through signed margins, not majority votes

[Gauss's nearest signed-continuant decoder](./signed-continuant-fold-nearest-repair-distance.md) gives the exact distance to any single fold depth. Across several depths, nearest repairs chosen greedily can lose information, even if ties are resolved with full foresight. The missing register is one signed margin per block. It gives a joint distance law and exact worst-case greedy losses.

Gauge all blocks by one reference passing the deepest requested fold, so the constraints become constancy on nested blocks. If a block of b sites contains u positives, its signed margin is s=2u−b. Joining two blocks adds their margins. The extra optimal distance upon joining them is
```
 (|s₁|+|s₂|−|s₁+s₂|)/2.
```
It is zero for matching signs and the smaller absolute margin for opposite signs. This is not the b-cost for a failed opposite pair of **already repaired** subblocks; the two operations have different stored data.

## Sharp loss from throwing away margins

Take an ℓ-level parent built from m equal j-level children of size b=2^j, with j≥1 and ℓ>j, so m is even. First repair each child to its nearest constant state, then repair the parent by majority of those child votes. Allow all ties to be resolved favorably with knowledge of the original word.

If the score asks for **final Hamming error versus the original**, the worst excess over repairing the parent directly is
```
 max{0, (b−2)m/2 − b − 2}.
```
Indeed a wrong target sign is forced only when strictly more than half of the children have nonzero margins of that wrong sign (zero margins can vote correctly). Each such margin has magnitude at least two, and each remaining one can contribute at most b to the correct sign. The signed total therefore has largest possible magnitude on the correct side when exactly m/2+1 children are wrong by the minimum two and all the rest are unanimous. This construction attains the displayed positive bound; if the expression is nonpositive, no strictly worse final error is possible.

If the score instead charges **all physical edits performed**, even if an original sign gets restored later, the sharp excess is
```
 (b−2)m/2 .
```
Write P,N for the numbers of strictly positive and negative child margins, and S_+,S_- for their absolute sums on each side. The first repair pays (mb−S_+−S_-)/2; the second pays b min(P,N) with optimal tie handling. The direct parent cost subtracts the larger side from the weight, so the excess is b min(P,N)−min(S_+,S_-). Each nonzero margin has size at least two; hence the claimed bound, attained by equally many children with margins +2 and −2. Independent parents add their extrema; blocks created at earlier central folds that never merge contribute zero excess. At j=0 the raw one-site signs already retain their full margin, so there is no intermediate loss.

## Joint distance and the exact missing alphabet

For an independent fair sign word, let P_r(s;z_1,…,z_r) count assignments on a complete r-level merge block of total margin s, with z_i recording the incremental optimal edits at fold i. Start with P_0(−1)=P_0(1)=1. Then
```
 P_r(s)=Σ_(s₁+s₂=s) P_(r−1)(s₁) P_(r−1)(s₂)
                     z_r^((|s₁|+|s₂|−|s₁+s₂|)/2).
```
Multiply the summations over the terminal merge trees from the actual folded block-size list. This counts the entire vector of nested distances, rather than multiplying marginal histograms across depths that are not independent.

Retaining b+1 margin values per size-b block is sufficient for every later merge and is necessary if exact future cost increments must be decoded against an arbitrary equal-size sibling. If s≠s' and |s|≠|s'|, their own nearest costs differ. If |s|=|s'|>0, a sibling of margin −s gives opposite versus matching signs and distinguishes the incremental cost. Thus the margin cannot be replaced by the majority sign alone. This is an exact finite combinatorial repair model, not a statement about new prime realizations.
