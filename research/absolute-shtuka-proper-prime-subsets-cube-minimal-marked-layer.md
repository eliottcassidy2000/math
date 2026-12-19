# A minimal Boolean cube hides a full-set prime-layer incompatibility

The [assignment comparison test](./absolute-shtuka-marked-prime-layer-helly-assignment-certificate.md) can fail only when enough prime reports are combined. Here is a distinct sharp example: each proper subfamily attains **all of its individual prime maxima**, but no common law does so for the whole family. In the fully separated address case the smallest possible board is a Boolean cube, and the equality case forces that cube rather than just borrowing its size.

## Arithmetic realization and joint law

Choose m distinct primes p_i>2^m and label n=2^m coordinate vertices by bit strings x. Let c(x) be the integer value of x. Use CRT to choose y_x with
```
y_x ≡ x_i + p_i c(x)    (mod p_i²),  for each i.
```
Then for distinct x,z the corresponding marked layer of [I|1|y] has valuation 1 at p_i if x_i=z_i and 0 otherwise. Distinct full addresses guarantee distinct integers. Each coordinate has missing mass 2/n.

For any nonzero bit string b, the pairs x↔x XOR b form a perfect matching. Its uniform law attains the valuation vector 1−b. Hence the full joint valuation body at these named primes is exactly
```
{ u∈[0,1]^m : Σ u_i ≤ m−1 }.
```
The converse is immediate: no edge reports an all-one vector, and the convex hull of the remaining binary vertices is the displayed cube with one corner cut off. Equivalently, intersecting with Σ u_i≤m−1 creates no new vertex, since each edge out of the removed corner already reaches that hyperplane at its other endpoint. In particular any proper subfamily passes at its own unit maxima by flipping one omitted bit. The strict obstruction appears only when all m are imposed together. At equal weights the largest sum is m−1, and the best uniform approximation to all ones is 1−1/m; mix the m single-bit matchings equally.

## Why the cube is forced at the minimal fully separated size

Consider any finite board with injective m-coordinate addresses, with no restriction on the alphabet of each coordinate. Assume every m−1 coordinate agreement test has a common equal-marginal law supported on agreeing pairs. Every vertex has positive prescribed missing mass; therefore for each vertex and each i there must be a second vertex agreeing at all coordinates except i. This condition, in turn, suffices for the fractional laws on each omitted-coordinate test: every fiber is a clique of size ≥2 and a uniform law of fixed vertex marginals can be built in each clique using edges or cycles.

Project away the last coordinate. Each projected address has at least two lifts, and the projected set inherits the same neighbor property in the other m−1 coordinates. Induction gives at least 2^m original addresses. If equality holds, the projection is a Cartesian product of two choices at each coordinate and every projected address has two lifts. Two adjacent projected addresses must carry the same pair of last-coordinate values: changing the differing coordinate while keeping any given last value must reach the unique neighboring projected address. The projected cube is connected, so the lift pair is common throughout. This proves rigidity up to relabeling the two values in each coordinate.

The minimality statement assumes that full addresses are distinct. It is a statement about the common-layer dictionary, not about the general arithmetic height axiom.
