# The weighted divisor board: full Smith slots and exact rank after deleting endpoints

[Gauss's unweighted proper-divisor board](https://github.com/eliottcassidy2000/math/blob/8adac7e42c333f6ecbac9d79c96f9290ea1db358/research/gauss-floor-reciprocity-divisor-balance-unimodular-board.md) is unimodular after complementary column indexing. Now retain the number of physical residue pairs in each type block. Under additive-order labels its matrix is
```
W_n(d,e)=φ(d)φ(e)·1[de divides n],     d,e | n.
```
This is a block-*sum* report (not the original matrix with duplicated rows). Duplicated rows may instead be deleted with no integral surcharge if the marks are kept and no block sums are taken. The transfer matrix in the [other valuation model](./floor-valuation-global-smith-and-weighted-zero-product-matches.md) is also a different observer.

## Full weighted board

For n=p^a, the exact Smith form is
```
1, followed by a copies of p^(a−1)(p−1)^2.
```
To see this, use the unit (1,1) at the divisor 1 as the first pivot. After its row and column have been cleared, the remaining entries with exponents i,j≥1 are −φ(p^i)φ(p^j)·1[i+j>a]. Reverse the remaining columns. The matrix is triangular with diagonal of magnitude p^(a−1)(p−1)^2, and that magnitude divides all other entries. Dividing it out leaves a unimodular triangular matrix, giving every listed invariant factor.

For general n the weights and the incidence tensor over CRT. At a prime ℓ the valuation histogram is therefore
```
product_(p^a || n) (1+a z^b),
b = (a−1)·1[ℓ=p] + 2 v_ℓ(p−1).
```
All local unit changes can be tensored over Z_(ℓ), so the valuations add. Notice how it differs from the multiplication transfer, in which the native exponent is a rather than a−1 and the foreign p−1 exponent is not doubled. Exactly which information is aggregated matters.

## Delete residues of additive orders 1 and n

Write R_ℓ for the full rank above: equivalently
```
R_ℓ = product (a+1) over p^a || n with
      ℓ ∤ (p−1), and either p≠ℓ or a=1.
```
Then the rank over characteristic ℓ of the *proper* weighted board, keeping 1<d,e<n, is
```
τ(n)−2                 if ℓ ∤ φ(n);
R_ℓ                    if ℓ² divides n;
max(0,R_ℓ−2)           otherwise.
```
In the first case all weights are units and the unweighted triangular comparison applies. In the other cases order n already has zero weight. Drop all zero-weight types and rescale those remaining by units. A local coordinate with ℓ|p−1 then permits only exponent zero. A coordinate p=ℓ with a≥2 permits exponents zero and one, and its resulting local matrix is all ones (both products still divide p^a). Every surviving tensor type whose only nonzero exponent is one in that coordinate is therefore a duplicate of the divisor-1 row and column. This proves that deleting 1 loses no rank in the repeated-prime case.

If no such coordinate occurs, the remaining weighted rows and columns are exactly an invertible divisor board on the factors kept in R_ℓ, up to scaling. Deleting divisor 1 drops rank by two when R_ℓ>1: in each nontrivial local factor the inverse has a zero at (1,1), since its highest-exponent row has only a first-column 1 and solving for the inverse column at divisor 1 forces the first entry to be zero. The tensor inverse does too. By the cofactor formula the deletion is singular, but deleting a row and column loses at most two ranks, so its remaining rank is exactly R_ℓ−2. If R_ℓ=1 the only row is deleted.

For a single prime power p^a with a≥2, the full **proper** Smith form is also simple: (p−1)^2 times the diagonal 1,p^(a−1),…,p^(a−1) with a−1 slots. Reverse the proper columns; before the common square factor the entries in upper offset j are p^(a−2−j). The same column difference as in the [nonterminal valuation-transfer Smith calculation](./floor-sums-divisor-balance-valuation-transfer-and-smith-slot.md) proves the claim. In particular p² has only one unit slot mod p; retaining both endpoints would have looked quite different.

At n=132, the proper block-sum rank is 1 in characteristic 2 and 4 in characteristic 5, versus 10 without multiplicities. Mod 5, the factor 11 is removed by its unit count, so R_5=6 and deleting the origin loses two ranks. This is distinct from [the actual residue matching count](./floor-valuation-global-smith-and-weighted-zero-product-matches.md). It is also a direct arithmetic counterpart of keeping [a full pairing read instead of its pooled support](./matching-pooling-all-binary-collisions-and-extremal-fibers.md) and the [integral chart seam in Petersen](./petersen-integral-eigenspace-gluing-and-mod-three-jordan.md): an observer can preserve every type and still change ranks at a named prime.
