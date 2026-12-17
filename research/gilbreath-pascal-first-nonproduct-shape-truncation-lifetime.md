# Exact lifetime of the first nonproduct Pascal shapes after a truncation

**PROVED for marked subset zeta over every field.** Combine the [full-cube first-nonproduct classification](https://github.com/eliottcassidy2000/math/blob/f1c9386729f29d38e25152010abff4dcadebca8d/research/littlewood-gilbreath-pascal-first-nonproduct-minimum-support.md) with the [exact fixed-budget plateau](https://github.com/eliottcassidy2000/math/blob/5f8956842d0b20be8375bf9ae8344cb71c0dbc5a/research/gilbreath-truncated-pascal-every-budget-plateau-and-dyadic-frontier.md). It is possible for the optimal support size to be unchanged while *every* nonproduct lower shape is already excluded.

Let N=2^r, d=2^j with 2≤j<r, and u=N/d. Allow 3d/2+1 coefficients in the prefix of width N+t with 1≤t≤N. Demand total output weight u, the minimum on the initial plateau. Then **a nonproduct shape on the lower full cube exists exactly for t≤u−1**. When u≥4, at t=u−1 it occurs in exactly j normalized full-prefix vectors. For u=2 the last width is t=1, and all first-threshold full-cube shapes survive there. By contrast, coordinate products continue to realize the same output count through t=(d/2+1)u.

## Proof

The full lower cube uses at least u outputs, because 3d/2+1<2d. Therefore the upper output must vanish and lower weight is u. Since t>0, cancelling that upper apex costs at least one upper coefficient. A nonproduct lower shape consequently has weight exactly 3d/2 in its coefficient support, leaving exactly one upper coefficient. By the first-threshold classification its normalized form is

    product_(i in S)(1−x_i) · (1−x_b−x^T),

where |S|=j−1, b is a singleton outside S, and T is nonempty and disjoint from S∪{b}. Upper cancellation amounts to adding the negative restriction of the lower coefficients to the first t masks; subset-zeta on that downset is invertible. This restriction has weight one iff all the nonconstant coefficients have index≥t.

The smallest positive coefficient index is the minimum of the indices of the j singleton masks in S∪{b}, and the index of T. If any singleton is not among the highest j coordinate bits, its index is at most u/2. If they are all highest, T can only use low bits, so its index is at most u−1. The maximum possible smallest index is exactly u−1: take all highest j coordinates for the singleton masks and all the low bits for T. This yields the last allowable truncation and, with a single upper constant −1, every shorter positive truncation.

If u≥4, then u/2<u−1. Equality forces the high singleton set and all low bits in T. There are j choices of b, and exactly one choice of S for each. Because T then has at least two bits, the singleton and nonsingleton terms cannot swap roles, so these j vectors are distinct. If u=2, at t=1 the restriction of every normalized input is just its constant, giving the asserted full threshold count. This is a shape count, not a prime realization or a claim that the full plateau ends there.

For instance at N=128, d=8 and budget 13, the support-16 plateau persists to width 208. But a nonproduct lower shape persists only to width 143, where there are exactly three such shapes; at width 144 a support-16 witness already has to use a coordinate-product lower shape. This is the truncation counterpart of keeping the marked shape rather than just the support size.
