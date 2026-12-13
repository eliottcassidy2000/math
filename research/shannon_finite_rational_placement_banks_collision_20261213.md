# No size-independent finite rational placement bank recovers all ordered block shapes

A [single size-dependent rational scalene placement](https://github.com/eliottcassidy2000/math/commit/d1c627fa024f4d7af08f34b58e34ac3d08ff778a) recovers ordered block shapes once a bound on total area S is known. The size dependence cannot be removed by using any fixed finite bank of rational placements. The collision can preserve the entire unweighted row-width and column-width histograms, not just their totals.

## Statement in the marked block model

Fix any nonempty finite bank of triangular placements with positive rational side lengths. There are two distinct multisets of positive integral ordered block shapes with the same inner width, outer row and column totals, retained area, block count and the same two width histograms, whose **entire** reliability curves coincide at every placement in the bank. They may be chosen with square outlines. Include an equilateral placement in the bank if its entire curve is to coincide too.

In contrast, outside a countable set of ratios, a single *fixed real* scalene placement separates all integral ordered shapes at all sizes when the norm and inner width are known. This last claim is about exact inversion, not numerical stability or an implementable irrational measurement.

## Signed grid construction

Represent the shape (u,v)=(2^i,2^j) by (i,j). Its area weight is 2^(i+j). Up to a common constant, the conjugate's observable at a placement has the form
```
−(D−a)i − (D−b)j,
```
where D is the half-perimeter and a,b are the row- and column-wire lengths. Nondegeneracy gives D−a,D−b>0. Rational placement gives a positive rational ratio, and the scalar observable is therefore proportional to −(m i+n j) for positive integers m,n depending on the placement.

For the bank of labels (m_r,n_r), form the nonzero integer polynomial
```
P(X,Y)=(2X−1)(2Y−1) ∏_r (X^(n_r)−Y^(m_r)).
```
Write c_ij for the coefficient of X^iY^j. Choose L≥max(i+j) across its support and put d_ij=2^(L−i−j)c_ij. These are signed integer multiplicities. Make one mask from the positive d_ij, and the other from the absolute values of the negative d_ij. They are distinct because P is nonzero.

* For any retained placement, substitute (X,Y)=(z^m,z^n). The corresponding factor vanishes identically. Hence for each projected observable, the summed *area-weighted* difference of multiplicities is zero. The two masks give the same finite area-weighted observable law and thus the same entire reliability curve.
* P(1,1)=0 gives equal area. Evaluating P(X,1/2)=0 shows that for every row width 2^i the sum over j of d_ij is zero (up to the harmless factor 2^(L−i)). Evaluating P(1/2,Y)=0 gives the column-width histogram in exactly the same manner. This also forces equal block counts.
* If the common outer totals are R,C, scale every row width by C and every column width by R to make both outlines RC×RC. This multiplies area weights by one common factor and translates every scalar observable by one common constant, so the coincidences survive.

For the real-placement contrast, two distinct integer pairs (u,v) and (u',v') can have the same observable for at most one positive ratio (D−a)/(D−b): the equality is a linear equation in that ratio with constant logarithms of integer ratios. Excluding the countable union of those exceptional values makes the scalar labels injective at every size. The existing conjugate inverse then decodes the weighted law and hence each multiplicity. The polynomial construction shows that changing to finitely many rational probes does not yield this size-independent injectivity.
