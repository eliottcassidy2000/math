# An exact integrated height on the source-forced nonscalar XOR core

The [median rank table](absolute-shtuka-source-xor-median-four-column-rank-table.md) extends along one full diagonal of thresholds. This gives an exact source J on an overlapping four-column matrix, without computing either internal triple defect and without any common scalar score law on the four named paths. It is a conditional consequence of the pinned axioms, not a proof of their existence or a bound for the arithmetic defect.

Use the three one-bit XOR views on two bits as before. Use the full-address input path scaled by 1/2, through [M64137.v563462](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M64137.lean#L75-L93), as the fourth path. Its entropy height function is half the unscaled one, which is sufficient to apply the source covariance formulas without assuming any independent scaling rule on subobjects. Choose three distinct projective view directions in a plane, and any nonzero address direction in that plane. A concrete integral matrix with identity columns is [[1,0,1,1],[0,1,1,-1]].

At threshold b on all four paths, set a=log 2, p=P(N(0,a)≥b), w=P(N(0,a/2)≥b). The source two-view reports are independent, while a view and the scaled address have the pair law (G,(G+G')/2) with G,G' independent N(0,a). Hence the individual thresholds U_i,W have dimensions p,w, each view-pair meet has dimension p², and
```
m = d(U_i∩W) = (w+p²)/2.
```
Indeed both G,G' above b implies their average is above b, both below implies it is below b, and exchange gives the middle contribution to the selected view exactly half the rest.

## Gate identity at every b

The two intersections U_i∩W and U_j∩W overlap inside W in dimension at least 2m−w=p², the entire dimension of U_i∩U_j. Thus U_i∩U_j lies inside W and the two internal intersections span W. The quotient views are pairwise transverse. Exactly as in the median case, a relation in the projected plane whose image lies in W must come entirely from the three internal views, because the unique view-column dependence has nonzero coefficients at all three marks and the quotient views have zero common intersection.

Write t=d(U₁∩U₂∩U₃), not assumed known. The three-view plane join has rank 3p−t; its internal restriction has rank 3m−t. On projecting that internal restriction along the address direction, at least two views survive and span W, giving rank w. Therefore the total four-column rank after appending the address is
```
3p−t + w − (3m−t−w)
  = (3/2)p + (1/2)w + (3/2)p(1−p).
```
This cancels the *same marked* unknown triple term for every threshold, not via averaging over different lifts. At b=0 it gives the earlier 11/8 result.

## Exact integration

In the rank-two source definition [w445076](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M17294.lean#L27-L34), subtract 2·1_(b<0). The first two terms integrate to zero after their share of this subtraction, since the corresponding scalar normal marginals are centered. For independent G,G' with variance a,
```
∫ p(1−p) db = E[(G−G')_+] = √(a/π).
```
Thus the unshifted source height is exactly (3/2)√(log 2/π). A common shift β on all columns adds 2β. This calculation does not give arbitrary unequal shifts, their independent derivatives, the arithmetic side of the height axiom, or existence of the source.
