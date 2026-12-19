# Two numbers determine every four-column median rank on the source XOR core

Keep the three view subobjects U_i and the full-address subobject W of the [two-bit median gate](absolute-shtuka-source-xor-median-gate-rank-routing.md), still using the original named paths. Let
```
t = d(U₁∩U₂∩U₃) = 1/8 + δ_in,
s = d(U₁+U₂+U₃) = 7/8 − δ_out.
```
Every rational coefficient matrix with those four columns used once at the median has an exact rank formula from t and s. Conversely a rank-one and a rank-two probe on the three views alone recover s and t. This is a rank table, not a claimed evaluation of the two numbers in the full source.

Use normalized scalar dimension and combine parallel view columns into groups when helpful. A zero column contributes zero.

## View columns alone

An independent set of nonzero view columns contributes 1/2 each. A parallel pair contributes 3/4. Three parallel views give s. Three views of rank two in distinct directions give 3/2−t: their only coefficient relation has full support so its kernel is the triple intersection. Three views of rank two with a parallel pair give 5/4.

## Append the W column

If it vanishes, use the view chart. If its direction is outside the span of the view columns, add 1/2. If all present view directions form an independent set, expand the address direction uniquely in that basis. For one, two, or three nonzero coefficients, the lost intersection with the W line has dimension 3/8, 1/4, or t respectively. The same rule handles independent groups of parallel view columns by replacing each group by its sum: a group of size at least two contains W, so its restriction is W and adds no constraint to the intersection. This also handles the all-parallel case. These statements follow from uniqueness of the coordinates and U_i∩U_j⊆W.

One case remains: three distinct view directions spanning a plane, and a nonzero W direction in that plane. Here the complete rank is **11/8**, whether or not the W direction is a fourth projective direction. Indeed in the quotient by W, any relation among the projected views sharing that plane must be a scalar vector carried by all three view quotient subobjects. Those quotient subobjects are pairwise disjoint. Therefore a point of the old view image lying along the W direction was produced wholly by A_i=U_i∩W. Their plane image has rank 9/8−t. Project the entire plane along the W direction: at least two distinct A_i remain, because at most one former direction was parallel to W. Any two A_i sum to W, so this projection has rank 1/2. The actual intersection with the W direction is therefore 5/8−t. Adding the W column gives (3/2−t)+1/2−(5/8−t)=11/8.

## What to measure

A single row with the three nonzero view columns gives s. The triangle matrix [[1,0,1],[0,1,1]] gives 3/2−t. Both are admissible integer probes (and the latter contains two identity columns). These determine the entire four-column median table above, without assuming one classical score law. If an application needs only probes using the plane case with the marked address attached, its rank is already fixed and neither missing scalar has to be read. Repeated probes, nonmedian thresholds, and the arithmetic height remain beyond this table.
