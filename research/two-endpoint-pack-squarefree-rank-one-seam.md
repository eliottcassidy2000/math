# Two-endpoint pack bank: a squarefree rank-one seam

Work over F2 on a quotient tournament Q with distinct ordered marks i,j. Use the walk budgets of the [two-endpoint decoder](https://github.com/eliottcassidy2000/each-problem/commit/dd255b4d09465212f3852d43735cefad28dbe198): each mark appears once or twice, and each other vertex appears at most once. For the connecting bank, a single walk starts at i and ends at j. For the pack bank, one walk starts at i and the second ends at j, and the visit budgets apply across both walks combined. Singleton walks are allowed. This is a quotient calculation, not a claim about arbitrary graphs or Hamilton extrema.

Let R=F2[z_v:v outside {i,j}]/(z_v^2). Each visited outside vertex contributes its variable. Define U_i,U_j as the generating polynomials of tails leaving a mark and then using only outside vertices, with the empty tail included. Define V_i,V_j as the analogous heads ending at a mark. Define a,b,c,d as the effective steps i→i,i→j,j→i,j→j, respectively: at least one arc, with all intermediate sites outside the marks. A direct edge contributes the constant 1. In this ring colliding outside supports vanish, including collisions between the two walks.

With row index the extra i visit and column index the extra j visit, the connecting and pack banks are
```
C = [[b, bd], [ab, abd+b^2 c]]
P = [[U_i V_j, V_j Y], [U_i X, X Y]]
X = a V_j + b V_i
Y = d U_i + b U_j.
```
Thus P is rank one over R, and is **independent of the reverse effective step c** (even allowing independent presence of the two direct arcs in the formal walk model). The reverse step remains in C only in the double-return entry. This is the cancellation behind joining across the reverse arc: it is visible in the connected read but not in the pack polynomial. Within an actual tournament, reversing the arc also changes b, so this does not assert invariance under reversal of the physical edge.

## Proof

Use formal variables x,y for the extra marked visits, truncating at x²=y²=0. Before multiplying the first and second walk polynomials, factor out their obligatory starting and ending marks. The first walk polynomial is
```
U_i + x a U_i + y b U_j + xy(a b U_j + b c U_i).
```
The second is
```
V_j + x b V_i + y d V_j + xy(b d V_i + b c V_j).
```
The coefficient of xy in their product contains b c U_i V_j twice and these are its only c terms. The four remaining product coefficients give P. The connecting polynomial follows by listing the marked subwords ij, iij, ijj, iijj and ijij.

## What survives evaluation

The all-subsets bank sums the squarefree coefficients, and the full bank selects the top coefficient. Neither evaluation is multiplicative. Already the directed triangle i→k→j→i gives full-rank 2×2 scalar pack banks: mask 7 for all subsets and 6 for full support, in bit order 00,10,01,11. The two scalar connecting banks do not determine the pack banks: on three vertices labelled i,j,k, orient each lexicographic pair from lower to higher iff the corresponding bit of the mask is one. Masks 0 and 4 both have no connecting walk from i to j, but their pack masks (all,full) are (0,1) and (1,0) respectively.

The effect of a physical arc reversal on the single-extra-visit pack entries is universal. Changing the direct i→j bit adds U_i V_i to P10 and U_j V_j to P01. These both equal the product of (1+z_v) over outside vertices: on each chosen support, joining the head and tail at their root counts the ordinary Hamilton paths of that induced tournament, an odd number by Rédei. Thus reversal toggles **both** single-extra-visit entries in the full bank, and toggles neither in the all-subsets bank when any outside vertex exists. The change of the double-extra-visit entry is a B-dependent expression, not a universal scalar.

## Replay

All 1,098 labelled quotients of orders 2 through 5 with marks 0 and 1 were checked by separately enumerating the one-walk and two-walk banks and evaluating the four squarefree entries in each. In a direct replay the first walk is enumerated from i, the second backwards from j; keep a pair exactly when their outside masks are disjoint and their combined budgets do not exceed two per mark. For the polynomial replay compute a,b,c,d,U,V by ordinary walks with no repeated outside vertex and no interior marks, then multiply by disjoint masks using XOR. Both all/full banks agreed throughout. The rank-one statement is about the ring before either scalar evaluation.