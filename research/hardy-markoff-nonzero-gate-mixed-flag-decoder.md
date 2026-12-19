# A nonzero gate repairs triangular flags even with a mixed monomial

Consider an equation over F_q
```
D(y) − M(y) = 1
```
with positive diagonal exponents and one mixed monomial M of nonempty support. More generally M can be a sum when its terms share a variable. The weighted flag is the count after the product-triangular substitution in a named coordinate order. Suppose the oracle may also query the augmented equation
```
D(y) − M(y) z^(q−1) + z = 1.
```
When there is one mixed monomial, this still has one mixed monomial and adds one diagonal linear term. The augmentation assumes only q, not the hidden original exponents. From the original flags for all orders, n−1 extra scalar reads of this single augmented equation recover the entire original support profile. This extends [the linear dummy decoder with no mixed term](https://github.com/eliottcassidy2000/math/blob/ec796709cc886e640680b39152196b17dd1559c5/research/erdos-markoff-weighted-flags-linear-dummy-exact-recovery.md).

## Which supports survive the gate

The positive power z^(q−1) is 1 at nonzero z and 0 at z=0. Hence on a named support S∪{z} the count is exactly (q−1)^|S|−U(S): choose the original entries of support S, and solve for the unique z=1−(D−M)(y), rejecting just z=0. For support S omitting z the count is for D alone, and need not be U(S). But it **is** U(S) whenever S omits a variable present in each mixed term.

Choose the base order with such a variable last. With the dummy inserted after j original coordinates for 0≤j≤n−1, every prefix not yet containing z omits that last variable. Therefore all queried prefixes use exactly the same original or complementary support profiles as the pure-diagonal decoder. In particular it would be incorrect to assume the same formula for z inserted last and the full original support encountered with z=0.

## Exact decoder

Let U_i denote the exact-support count of the i-th original prefix, W the original flag in this order, and W_j the augmented flag with z after j original coordinates. For a proper prefix of length j in dimension N, the weight is q^(N−j−1) because one zero is fixed and the remaining coordinates after it are free. Full support has weight one. Thus
```
W_0 = q^n − W,
W_(j−1) − W_j = q^(n−j) [(q−1)^(j−1) − U_(j−1) − U_j],
    1≤j≤n−1.
```
The first identity follows by summing complementary prefix counts, whose ungated total q^n counts all assignments. The second compares adjacent insertions, which change only prefix j. Since U_0=0, querying W_1 through W_(n−1) recovers the proper prefixes successively; W then gives U_n. For any rank j, swapping consecutive coordinates across that rank in original flags gives the difference between the two resulting j-subsets, scaled by q^(n−j−1). The Johnson graph is connected, so the recovered prefix anchors all support counts of that rank. No extra queries for other orders of the augmented polynomial are needed.

Independent direct replay checked 120 prime-field mixed examples (q=2,3,5,7; n=2,3,4), including mixed terms missing some original variables and hidden positive exponents. The functional proof works over every finite field. This is an oracle transfer, not a fast root-count algorithm, and makes no claim that every external theorem about triangular equations covers the augmented exponent range.