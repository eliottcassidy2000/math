# Angular determinant increments stabilize before the Smith plateau

For the angular incidence matrix of E_a=C_(p^a)×D, fix p odd, a nontrivial weight η, and a nonzero finite abelian p-group D of exponent p^b and order p^n. The [rank-two law](https://github.com/eliottcassidy2000/math/blob/fb6b73aca8ccde90db520967ebb8dadeda50574b/research/scalar-angular-two-long-rank-two-smith-conjecture.md) and [reciprocal duality](https://github.com/eliottcassidy2000/math/blob/877ea21d7eda40e68b046ec22bf1e75362fef343/research/scalar-angular-incidence-reciprocal-smith-duality.md) give a simple Smith insertion for a>n. There is a stronger *determinant* stability: writing V_a=v_p det X_η(E_a),
```text
V_a−V_(a−1) = (a−1)|D| + κ_η(D)    for every a>b.
```
The intercept is the valuation of a single |D|-by-|D| matrix on the **short** chart, independent of a. In general the easy Smith insertion itself does not extend to a=n.

## Exact block triangularization through the quotient

Split the rows by character order <p^a versus exactly p^a. The first rows are all characters of E_(a−1), with their unchanged order weights. On columns they factor *exactly*, not merely modulo p^(a−1), through the map P on cyclic marks given by projection to E_(a−1). A zero projected generator gives zero; changing a nonzero generator to the chosen marked generator multiplies its column by the corresponding Teichmüller unit. This map has a unit column for each target mark, hence splits integrally.

Consider columns whose first-coordinate order is >p^b. A projected cyclic mark with first-coordinate order p^e, e>=b, lifts to a **single** cyclic mark of that type. Indeed lift one generator; the other normalized lifts differ by changing the top digit of the first coordinate. Multiplication by 1+j p^e acts transitively on those choices and fixes the D-coordinate because the latter has order dividing p^b. Conversely no column whose first-coordinate order is <=p^b projects to one of these marks. It follows that the entire kernel of P lives in the short chart. On that chart identify the first coordinate as p^(a−b)z, with z mod p^b. Its projection, with exactly the same generator-unit rule, is the standard quotient of cyclic marks
```text
C_(p^b)×D  →  C_(p^(b−1))×D .
```
These identifications are independent of a. A top row has marked dual generator (1,w), w∈D^ (the dual group). On the short chart, remove its row weight p^(a−1); its entry is obtained from the root-of-unity pairing with angle z/p^b + <w,v>, using η on nonzero p-th phases and zero elsewhere. This too is independent of a. Restrict that unit-weight row map to an integral basis of ker P on the short chart. This is the claimed square T_η(D): the row count is |D| and the total mark count increases by exactly |D|, since the new top order contributes |D| marks and the count of all lower-order marks is unchanged. In a lifted quotient basis followed by this kernel basis the full matrix is
```text
[ X_η(E_(a−1))     0             ]
[ p^(a−1) R_a       p^(a−1) T_η(D) ] .
```
The determinant formula follows. This does not claim the lower-left block can be cleared integrally, which would be a stronger Smith statement.

## Borderline exact Smith recovery

For n>b, take the transition a=n. Truncation at n−1 fixes the low factors s<=n−2. Apply the same truncation at inverse weight and then reciprocity: the H old factors s>=n move up one. The only unassigned new exponents are n−1,n. If the old multiplicity at n−1 is u, they jointly have multiplicity |D|+u. The determinant identity shows that the new multiplicity at n is exactly κ_η(D)−H; the remaining factors are at n−1. This uses T_η(D), not an extrapolation of the late insertion law.

For validation, exact p-adic elimination gives these triples (V_b,V_(b+1),V_(b+2)); subtracting (a−1)|D| from consecutive differences gives the same intercept:
```text
p=3, D=C9×C3,  j=1:  (98,190,309),   κ=38
p=3, D=C9×C9,  j=1:  (325,633,1022), κ=146
p=5, D=C25×C5, j=1:  (406,840,1399), κ=184
p=5, D=C25×C5, j=3:  (318,690,1187), κ=122
```
At (p,D,j)=(3,C9×C3,1), a=n=3, the old Smith multiplicities are (3,11,21,11,3). Here H=14 and κ−H=24, so the new middle exponents 2 and 3 have 24 factors each, not 27 and 21 as a naive early insertion would predict. The full new list is (3,11,24,24,11,3).

This is a scalar Fourier calculation. It does not identify an integral basis for the actual Lean projective endpoint.
