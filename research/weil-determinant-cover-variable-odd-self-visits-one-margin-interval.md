# Variable and odd self visits reduce to one shifted sheet margin

The [fixed balanced-family packing theorem](https://github.com/eliottcassidy2000/math/blob/f3720f33fcd5bbcfbc0d4e2f037c812acfcb2918/research/ramanujan_det_cover_fixed_balanced_family_interior_cuts.md) assumes a fixed even family profile in every row. Here each of h rows may independently use **k=2, 3 or 4 visits in each self family**, with 12−2k mixed visits. This includes variable and odd profiles in the actual 12-slot transported split-line model. Suppose the most frequent label in each family has stock at least h. (This holds automatically if the common self-family total K is at least 3h, since each self family has three labels and the mixed total is at least 4h.) Under that precise hypothesis, three cuts, two parities and one interval give an exact positive packing test at every height.

Use F2² labels. Check the stock totals: X and Y each sum to K, M sums to 12h−2K, 2h≤K≤4h. Translate each family's most frequent label to zero; write `T_X,T_Y,T_M` for the original labels, and `C_g` for aggregate stock at translated label g. On rows with odd k the only relative XOR change is `t=T_X XOR T_Y`; mixed visits are even. For transformed sheet totals b, define the ordinary cut test
```
|b_i−b_j| <= U_ij ,
b_i+b_j = U_ij mod 2 ,
U_ij = sum of C_g over the labels g detected by the pair ij.
```
Only two congruences are independent. If t=0, apply the cut test directly to the requested a. Otherwise there is a unique sheet j whose individual bit flip has relative label t. Keep b_i=a_i for i≠j, and test whether there is an integer b_j in the interval
```
[0,h] intersect [a_j−O,a_j+O] intersect
  all [a_i−U_ij,a_i+U_ij] for i≠j,
O=min(K−2h,4h−K).
```
It must satisfy b_j−a_j≡K mod 2 and the cut congruences. The cut between the two unchanged sheets must also pass. All of that is directly checkable by a single interval with a parity.

If the row profile itself is prescribed, let o be its exact number of rows with k=3 and replace the moving-bound condition by |b_j−a_j|≤o≤min(a_j+b_j,2h−a_j−b_j), with parity b_j−a_j≡o. Equivalently add the upper and lower endpoints for b_j given by those two inequalities. Choose (o+b_j−a_j)/2 of the original zero bits and (o−b_j+a_j)/2 of the original one bits to form the odd rows, then permute the constructed transformed words to place these at the prescribed rows. The subsequent family allocation depends on the capacities at those rows, not on any previous word order. If t=0 the prescribed profiles have no extra effect once their total K agrees.

## Necessity and construction

For any valid row list, set o to the number of odd rows. Writing the three counts of row types as n_2,n_3,n_4 gives o=n_3, K=2h+o+2n_4. Hence 0≤o≤O and o≡K mod 2; conversely these conditions allow exactly such a row profile. Passing from original to translated relative types flips precisely sheet j on those odd rows when t≠0, so a_j and b_j differ by at most o and their difference has parity o. The necessary geometric XOR and counting cuts then give the stated test.

For sufficiency, first use the nested-tail construction in the cited theorem on the transformed marginals b. It uses only two nonzero relative types; the three cuts pay for their single labels or complementary pairs. The two parities make it possible to leave an even number of every unused nonzero label. This part of the construction concerns only the aggregate translated stocks.

Assign actual row profiles next. If t=0, choose any o with the allowed parity and range and distribute the profiles arbitrarily. If t≠0, take o=|b_j−a_j| and flip the desired bit in exactly that many rows. There are enough rows of the required bit value because both counts lie in [0,h]. Mark those o rows as k=3, choose (K−2h−o)/2 other rows for k=4, and give the rest k=2. The interval guarantees the required number of other rows. This realizes the original sheet totals after translating back.

Finally restore family names in the reserved labels by the cited parity transfers. For each nonzero label, place its at-most-one reservation per row into families with that stock, then pair families whose count has the wrong parity. Transfer one at a reserved row, or place one from each of two empty families in a single row. These moves preserve the row parity and leave at most one reservation per row, label and family. In a self family there are at most two different translated nonzero labels. Add a single zero exactly when the visit-capacity parity does not match the number already reserved. This fits every self row (at most two slots at k=2, and at most three at k=3 or 4). In the mixed family there are at most three nonzero labels, so parity padding always fits into its minimum of four slots. At most one zero per row is reserved, and each leading stock has at least h zeros. The remaining stock and capacities are even separately in each family, so fill with identical pairs. The original labels then give exactly the required relative and absolute sheet bits.

No claim here about k=0,1,5,6 in mixed profiles, insufficient leading stocks, or effectivity on the pinned surface. The reusable move is to record the family translation as a *known one-sheet toggle*, not discard it when the parity of a row changes. Compare the [fixed-sheet projection interval](https://github.com/eliottcassidy2000/math/blob/192571f87076e6ec351a39be748ba050b9d7f8a6/research/weil-determinant-cover-all-mixed-one-named-sheet-projection-saturated.md) and the [nine-swap marked-hub distinction](https://github.com/eliottcassidy2000/math/blob/22d492c011c948fabac9a0d10ad4ced23b35d069/research/weil-hoffman-singleton-nine-swap-distance-with-hub-held.md).
