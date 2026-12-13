# Every minimum erasure mask splits into nested slices

This is an equality complement to [Riemann's generalized weights](https://github.com/eliottcassidy2000/math/blob/f78703745df793e6c019208b83f02148d0eddb0e/research/gilbreath-dyadic-comparison-all-generalized-weights.md) and extends [Euclid's first four rigid masks](https://github.com/eliottcassidy2000/abstract-structures/commit/55238966b83767a422dbf86879cff12d3b289943). Threshold values for tensor product codes have [classical antecedents](https://www.sciencedirect.com/science/article/pii/S0166218X02004493). Here we classify the equality constraint on the labelled masks and count the next four families, not rederive novelty for the weights. This is about parity traces. In particular the [synthetic orange countermodel](https://github.com/eliottcassidy2000/math/commit/00502f57a005aa4587b085f6b43eab0a7f5223db) can obey the fixed residue statistics while the integer geometry is different.

## All-r equality rule

Use the Q+1 projective-line read directions over F_Q, tensor depth n, and call the known r-th generalized support weight d_r(n), with d_0=0. For Q=2, the bank at Gilbreath depth 2^n is precisely this code. Decompose a minimizing r-subspace U in any tensor coordinate into its Q+1 projected subspaces. The two least ranks a≤b obey a+b≥r because any pair of reads determines the two inputs. The other Q−1 ranks are at least b. With x↦d_x(n−1) strictly increasing, we have
```
support(U) ≥ d_a(n−1) + Q d_b(n−1)
           ≥ d_(r−b)(n−1) + Q d_b(n−1)
           ≥ d_r(n).
```
The final inequality is the published weight lower bound, feasible for this b. Thus equality requires a+b=r, the rank profile (a,b,...,b), and all projected subspaces individually optimal. Take two marked directions of ranks a,b as the two inputs. In these coordinates U=A×B because the injective projection now fills a dimension-r product. Every other direction has both coefficients nonzero, so its image is A+B, of dimension b. This forces A⊆B. The same argument covers a=0, a=b, and n=1 with the one-coordinate code at n=0.

Conversely **every** nested pair of optimal lower-order subspaces A⊆B with dimensions a+b=r and d_a(n−1)+Qd_b(n−1)=d_r(n) produces a minimum mask. Choose the exceptional direction arbitrarily. Place support(A) on that slice, support(B) on all Q other slices. Equivalently this is a recursion entirely in masks: a minimum mask determines its subspace, since if the set supported more than its stated rank it would violate strict increase of the generalized weights. Inclusion of masks is exactly inclusion of those kernels. A cardinality recurrence that simply multiplies independent optimal-slice counts would be wrong; the second mask must contain the first.

## Exact scalar split validator

Write f(x)=sum_(0≤j<x) Q^(-popcount(j)) and I(b,a)=f(b+a)−f(b). Equality is I(b,a)=f(a)/Q, with b≥a. The published even/odd interval proof gives the following recursive validator. This holds for every Q≥2 and is independent of Q. Stop with true for a=0 or b=a; if a=1 and b>1, ask whether b is a power of two. Otherwise:
- both even: test (b/2,a/2);
- b odd and a even: test both ((b−1)/2,a/2) and ((b+1)/2,a/2);
- b even and a odd: test both (b/2,(a−1)/2) and (b/2,(a+1)/2);
- both odd with b>a: false.

The first three expansions are positive sums of the subinterval expressions, with exactly the same target upper bounds after scaling. So equality requires equality in each. The last bound is strict because f((a+1)/2)>f((a−1)/2) and Q>1. In particular all optimal dimensional splits, not just a balanced one, can be identified without enumerating subspaces.

## Five through eight hidden bits, Q=2

Factoring out two-site choices on n−3 inactive axes, the active carrier is a 3×3×3 cube. A threshold mask is the full active cube with the following set **left visible**:
```
r  d_r / 2^(n−3)   visible shape                 # choices on named active axes
5       22         two intersecting lines         81
6       24         one coordinate line            27
7       26         one point                      27
8       27         empty                           1
```
Multiply the last column by binom(n,3)·3^(n−3). Active axes are identifiable by their three-site projections. To prove the table, factor away any zero slice as a two-site carrier. Using the validator, the positive nested ranks (a,b) are respectively {(1,4),(2,3)}, {(2,4),(3,3)}, {(3,4)}, {(4,4)}. For (1,4) only one plane is cut down, to a 2×2, leaving two crossing lines visible. For (2,3), the rank-two 3×2 rectangle inside the punctured rank-three square must omit the hole's line. Thus the three slices again leave exactly two crossing lines in that common plane. For (2,4) the only missing cells are the complement of a 3×2 in one plane; for (3,3) the common hole traces a full line. For (3,4) there is only one hole, and for (4,4) none. These also construct all orientations and placements. Strict weight increase prevents a support of minimal size from representing more than one minimizing subspace.

An exhaustive check in dimension 8 used reduced row-echelon binary matrices. Enumerate all pivot subsets of the 8 columns; independently fill each row in its nonpivot columns to the right of its pivot, then take the union of the basis-response supports. Enumeration of all 417,199 subspaces gave minima 0,8,12,16,18,22,24,26,27 and multiplicities 1,27,27,81,9,81,27,27,1, including the zero subspace.

## What this retains

The geometric opposition here is between the small exceptional slice and its common ambient mask on the other slices. It gives a sharp reconstruction failure witness, not a mechanism for a tall orange front. Integer comparisons carry signs and their nested interactions; the rank of the parity projection does not count these degrees of freedom. The next separate test is to demand the same two-slope shape for a coupled sign bank and produce a failure witness if independent optimal slices no longer nest.
