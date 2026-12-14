# When can the shortest Grassmann circuit coefficient register work?

**Exact finite classification of the degree-k boundary.** For m>k, the optimal exact fixed-count rank probe has coefficient degree exactly k only in the following cases:

- k=2 and m=q+1;
- q=2, m=k+1 odd, with k≥2 (including the binary two-plane case already in the first item).

For q>2 and every k≥3, an arc with k independent columns at a time necessarily has a full-support vector in its row code, so the degree-k probe fails. This extends the [circuit arc-and-blocking criterion](https://github.com/eliottcassidy2000/math/blob/8d3f26d9a024898e19f59f66f857496bff7c96fc/research/ramanujan_grassmann_circuit_optimal_linear_register_arc_gate_20261214.md), which also gives degree two on points/hyperplanes and the full k=2 formula. Here the target is exact recovery of the common fixed count; mere separation can require less.

## A two-coordinate torus forces full support over q>2

Let C be a k-by-m full-row-rank matrix with every k columns independent, k≥3, and normalize its first k columns to the identity. Any extra column has every entry nonzero, by replacing one identity column. Also the ratios of its first and second entries are distinct as the extra column varies: otherwise two extra columns together with identity columns 3 through k are dependent. So there are at most q−1 extra columns.

Fix the last k−2 row coefficients to nonzero values. Choose them so that their scalar product with one extra column's last k−2 entries is nonzero: after fixing all but one of these coefficients, at most one of its q−1 possible nonzero values makes the scalar product zero, and q>2. Now vary the first two row coefficients x,y in (F_q*)². The k identity coordinates of the resulting codeword are already nonzero. Each extra column excludes at most q−1 pairs (x,y) because its equation at zero is a nondegenerate affine line. For the extra column with nonzero constant term, at least one nonzero x forces y=0, so that column excludes at most q−2 torus pairs. With at most q−1 extra columns the union is strictly smaller than (q−1)². A nonexcluded pair gives full support. No classification of long MDS codes is needed.

For q=2 and k≥2 the normalized extra column can only be the all-ones column. There is at most one such column by independence, so m=k+1. The row code is then the even-weight code of that length. Its only possible full-support word is the all-ones word, present exactly when m is even. This proves the remaining classification. The k=2,q>2 case is the projective-line blocking condition from the source; k=1 can never use degree one, as every valid singleton-column read would have full support.

## Explicit optimal degrees in three ranges

1. **Short field-length range.** For q>2, k≥3 and m≤q+1, the optimum is k+1. Use k+1 rows of the classical evaluation columns (1,t,…,t^k) at distinct finite t, and include (0,…,0,1) if the point at infinity is needed. Any k columns are independent by a Vandermonde minor, even when infinity is present; for that case the first k−1 rows separate the finite columns and the final row retains infinity. Since the dimension exceeds k, there is no full-support condition.
2. **Binary three-planes.** The optimum is max(4,1+ceil(log₂ m)). In degree e, column independence says the nonzero columns are distinct and no column is the sum of two others. If a is any column, the set of columns and its translate by a are disjoint, so m≤2^(e−1). Conversely any nonzero affine coset of an (e−1)-dimensional linear hyperplane has no such triples, and one may take m members including a basis. Degree three can only fit m=4 and fails the full-support test just proved. For example nine binary circuit marks need exactly five coefficient slices for the three-plane chart.
3. **Next-to-top chart.** For k=m−2≥3 the optimum is m−1 for every field. Degree k fails by the first classification. A basis of the even-sum hyperplane, over any field (row vectors whose coordinate sum is zero), has any m−1 columns independent since the dual check vector has full support. In particular it satisfies every k-column test, and its dimension exceeds k. For k=2,m=4, the separate projective-line formula gives degree two only over q=3, and degree three otherwise.

The elementary torus argument is a useful guard dictionary: after the chosen coordinates are held nonzero, a nonzero affine offset buys a missing point relative to the homogeneous fiber. Counting only the number of forbidden lines would lose precisely that unit. The coefficient register remains a marked, finite construction, not gluing across arithmetic primes or an absolute-shtuka construction.
