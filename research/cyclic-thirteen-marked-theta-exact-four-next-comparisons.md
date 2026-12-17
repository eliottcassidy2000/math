# The marked ten-edge theta needs exactly four new comparisons at its next ternary digit

The [optimal score-preserving mod-9 theta](https://github.com/eliottcassidy2000/math/blob/ed2b41d223747fc7e5dd8675c21b5cca8f2277c4/research/cyclic-thirteen-score-preserving-ternary-exact-ten.md) uses three paths from 0 to 9:
```
(0,9)                 +6
(0,4,1,6,12,9)        −3
(0,10,2,11,9)          −3
```
The [next-digit obstruction](https://github.com/eliottcassidy2000/math/blob/39f33ddef8e06616cbc29c392baf7bed320b1dda/research/cyclic-thirteen-marked-theta-next-digit-refuel-obstruction.md) excludes three new addresses. **Four suffice**: use (1,11), (2,5), (4,11), (5,10). This is the exact cost of keeping the named theta at mod 9, not a global minimum over other optimal mod-9 repairs. The following gives a direct matching certificate in the quotient by all reusable old addresses.

## Explicit next digit

Use the signed circulant with forward set {1,3,7,8,9,11}, add the path circulations above, then add 9 times these coefficients to upper entries, with antisymmetry on lower entries:
```
(0,9):1  (0,4):1  (1,6):2  (6,12):2  (9,12):1  (0,10):1  (2,10):1  (2,11):1  (1,11):1  (2,5):1  (4,11):1  (5,10):1
```
With these nonnegative coefficients, the only nonzero integer row sums are +27 at 0,1,2 and −27 at 10,11,12. To keep the runner scores **exactly**, add 27 along each directed path (10,0), (11,1), (12,9,0,10,2). These paths use no new address, are invisible modulo 27, and cancel the row sums. The leading-six pivot remains a unit at 3 and its modular Schur complement vanishes. Thus this is an actual integer circulation realizing the third-digit comparison on three planes.

## Quotient calculation and lower bound replay

Use the leading six indices I=0,…,5 and J=6,…,12. Let X be the integer theta table before installing 9-times corrections. For a matrix split as (P,B;−Bᵀ,D), form S=D+BᵀP⁻¹B modulo 27 with P inverted modulo 27. The upper triangle of S/9, modulo 3, in lexicographic J-pair order is
```
2,0,0,1,0,0,2,0,0,2,1,0,0,1,1,0,1,2,1,0,2
```
Let K have columns (−P⁻¹B;I) modulo 3. A new upper-entry edit on i,j contributes to a 34-vector: the first 13 entries are the row incidence e_i−e_j, the last 21 are upper-triangle coordinates of Kᵀ(e_i∧e_j)K. The target is zero in the first block, minus the displayed vector in the second. This is the differential of the Schur complement: in the old kernel chart, changing by 9 times a matrix contributes only its restriction to first-digit K, because all quadratic terms vanish modulo 27.

Reduce the target and all candidate vectors by the span of the ten old vectors (which has rank ten). The quotient has 24 coordinates. For each of the 68 unused edges retain both possible nonzero multiples. Then the following complete meet-in-the-middle test counts the addition budget. Use an exact ternary vector key; the half-sums are computed only on distinct candidate edges, and the two halves must have disjoint edge sets.
```text
for k = 0,1,2,3,4:
    bank = {sum of each signed floor(k/2)-subset of unused edges:
            all its underlying edge sets}
    for each signed ceil(k/2)-subset S:
        if target - sum(S) in bank with a disjoint underlying edge set:
            return k and S union that set
```
The bank sizes at those budgets are 1,1,136,136,9100; only k=4 succeeds. One successful four-set is the displayed set with coefficient 1 on every new edge, and the first 8 edits in the preceding list solve the old-vector residual. The difference between a small mod-9 witness and a small extension of that witness is therefore exact here. All modular and integer claims above were checked with the declared pivot and literal row sums; none concern physical Mondrian tiling.
