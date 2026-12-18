# Field degree required for every intermediate rank of the last Witt carry

For the degree-m=p^r Witt read on exactly m positive factors, the [Frobenius-span theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/fed3bd4c17827cc0f039b11ab285b5e033e6b011/sources/witt-mixed-all-factor-carry-purely-inseparable-rank.md) gives the optimum over old corrections at a fixed field, and the field needed for rank one. Here is a sharp extension-cost staircase between the two extremes. It concerns a single marked read, in the finite coefficient model, not an extension or a transport for the Lean certificate itself.

Let K have characteristic p, and normalize the nonzero coefficient list to (1,x_1,...,x_s). Fix 1<=q<=s+1. Put
```
F=K^m(x_1,...,x_s),        D=[F:K^m],
D_(q−1)=max [K^m(x_i : i in J):K^m],    |J|=q−1.
```
The empty-set value is one. Any finite extension E/K on which a corrected carry has rank at most q must satisfy
```
[E:K] >= D / D_(q−1) >= D/m^(q−1).
```
In particular, if the m^s monomials with exponents from 0 to m−1 in the x_i are linearly independent over K^m (e.g. independent rational indeterminates over F_p), the **exact least degree** is
```
m^(s+1−q).
```
For m=4 with three independent ratios, the degrees for ranks at most 4,3,2,1 are respectively 1,4,16,64.

## Lower and upper bounds

Suppose a corrected carry has rank at most q over E. By the last-factor diagonal formula, the span of (1,x_1,...,x_s) over E^m has dimension at most q. Keep 1 in a basis and extend it with at most q−1 of the displayed ratios. Thus F lies inside E^m(x_i:i in J) for some J with |J|<=q−1. By Frobenius, [E^m:K^m]=[E:K], and by base extension
```
D <= [E^m(x_i:i in J):K^m]
   <= [E:K] [K^m(x_i:i in J):K^m].
```
This proves the general bound. When the ratios are m-independent, adjoining the mth roots of any s+1−q of them costs at most m^(s+1−q) and makes those coefficients multiples of 1 over E^m. At most q−1 other ratios then need to remain in the span. The lower bound now forces equality of degrees and rank exactly q. At q=1 the construction adjoins all the needed roots, and its degree is D even without independence. A separable extension alone does not reduce the optimum: E^m/K^m is separable and therefore linearly disjoint from the purely inseparable extension K/K^m. The spans keep their dimensions. See the [standard inseparable-degree conventions](https://stacks.math.columbia.edu/tag/09HD).

In the m-independent case, equality of degrees also forces E^m ⊂ F: for an E-basis selection J as above, the intermediate field E^m(x_i:i in J) has both degree ≤D over K^m and contains F, so it equals F. Thus an optimal extension is contained in the purely inseparable ratio-root field F^(1/m), even though different subsets may attain the same degree.

## Rechoosing a correction is essential

This degree result is about the best correction **after** extending scalars. For each correction already defined over K, its first flattening rank is unchanged by extension. The Frobenius diagonal bound applies to that flattening, not just to exact tensor rank. Therefore no such old correction, once fixed, can acquire border rank below the original K^m-span dimension after scalar extension: matrix rank is a closed lower bound on border rank. The lower optimal rank over E may require a genuinely new old correction, not merely new coordinates on the original tensor.

There is also a canonical support at a minimum flattened rank. Let V be the linear-input space and F_c(v)=Σ c_i v_i^m. Its kernel is a K-subspace of codimension the K^m-span dimension: choose a K^m-basis of the coefficient span and take the mth roots of the resulting coordinate coefficients to write F_c as independent linear forms raised to mth powers. The first-slot radical is contained in this kernel, since a radical vector gives zero on the repeated diagonal. If the flattening has the minimum rank, the radical is exactly that kernel. Thus all minimum-rank corrections use the same essential quotient of V over the chosen field, even though their individual line decompositions need not be unique. This separates descent of the read from descent of a decomposition, complementing the [split-point border-rank calculation](https://github.com/eliottcassidy2000/math/blob/ddd51ebf32ce55ac7bd9b835f70d38db5be7fe4d/research/littlewood-witt-product-carry-exact-higher-tensor-rank.md).
