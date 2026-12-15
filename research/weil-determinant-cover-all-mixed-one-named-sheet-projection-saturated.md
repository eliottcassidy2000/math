# Forgetting the word histogram is safe on a fixed-sheet face

For positive sums of transported all-mixed split-line tests, the [fixed-word cone theorem](https://github.com/eliottcassidy2000/math/blob/0b8874a72b8ebfcccb9907263542bc3ddacea88b/research/determinant-cover-fixed-word-packing-saturation.md) remains true after forgetting the entire word histogram **if one sheet total is 0 or h**, where h is the number of lines. Every integral marginal request on that face satisfying the stock degree equation and the two global relative parities packs if it is fractionally feasible. Equivalently a positive integral multiple packing implies an integral packing of the original request, provided those parities hold. This treats all heights; it does not assert normality in the interior or with self-node visits, and does not assert effectivity on the pinned surface.

Permute the sheets and, if needed, complement all three bits simultaneously. Permuting the reference just acts by a linear permutation of the nonzero relative labels and the corresponding stock columns; simultaneous complement leaves each relative label unchanged. We can therefore take the fixed sheet to be the first, with bit 0. Let the other sheet totals be a,b, and let t be the count with both bits 1. Then
```
N0=h-a-b+t, N1=a-t, N2=b-t, N3=t,
max(0,a+b-h) <= t <= min(a,b).
```
In a fractional packing the fixed sheet remains fixed on each row, since the total is extreme. The capacity test for its relative histogram depends on t and the total s reserved in the pairs that contain stock label 0.

Define B1=M1-b, B2=M2-a, B3=M3-a-b, D=a+b, and put
```
L=max(0,-B1,-B2),   U=min(M0,M1+b,M2+a),
C=max(-B3,-B1-B2-B3),   E=B3+2D.
```
Substitution in the eight fixed-word capacity cuts gives the two constant conditions M1+M3>=a and M2+M3>=b, the lower bound t>=-(B1+B2)/2, and
```
max(L,C-2t) <= s <= min(U,D-t,E-2t).
```
For clarity, the empty subset cut is s<=D-t. The three singleton cuts give M1+b, M2+a, E-2t; the two-element cuts give the two stated constants and 2t+B1+B2>=0. The three-element cut gives s>=-B1-B2-B3-2t. The other lower term comes from the nonnegative pair capacities.

Eliminate s. In addition to the constant cuts L<=U and C<=E, the exact interval for t is
```
max(0,a+b-h,-(B1+B2)/2,(C-U)/2,C-D)
 <= t <=
min(a,b,D-L,(E-L)/2).
```
The global parity equations with even total stock imply B1≡B2≡B3≡M0 (mod 2), as in the fixed-word theorem. Thus C and U have this same parity, and **every lower endpoint shown for t is integral**. Every nonempty real interval therefore contains its smallest allowed integral t, regardless of the parity of its upper endpoint. At this t apply the fixed-word rounding theorem to obtain integral rows. This proves the projection statement.

The critical distinction is between a projection that fixes one entire physical sheet and an arbitrary loss of the word names: the former leaves only one Ferrers intersection count. Compare the [marked Zeckendorf cube](https://github.com/eliottcassidy2000/math/blob/9c60df9578d1259b6a6baa1a578891c0e9a8c9be/research/weil-zeckendorf-ferrers-three-norm-preserving-sheet-switches.md), where the same extremal face keeps a two-bit address, and the [named Moore pairing hole](https://github.com/eliottcassidy2000/math/blob/44546234eaa0f5f29dd5f9d121a61738540f7499/research/weil-moore-marked-block-parity-hole-in-first-pin-budget.md), where even named fractional conservation cannot produce the marked integral partitions.
