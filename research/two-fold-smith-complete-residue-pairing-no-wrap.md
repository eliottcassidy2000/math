# A no-wrap factorization for moments on two folded exponent packets

Let periods r<s be coprime. Compare equal-rank multisets of nonnegative exponents in [0,E] by residue histograms mod r and s and by moments through degree m≥1. Suppose E<2s. Then every signed difference is uniquely
```
P(x)=(1−x^s)Q(x),   deg Q≤E−s.
```
The two blocks of Q do not overlap. The positive mass of P equals the full coefficient ℓ¹ mass of Q. The second fold is equivalent to **Q having the same signed coefficient total in every residue mod r**: in Z[x]/(x^r−1), the vector of residue totals must be invariant under shift by s, which is one r-cycle. Since the first moment is retained, Q(1)=0, so that common total is zero. Consequently
```
P(x)=(1−x^s)(1−x^r)R(x),   deg R≤E−r−s,
```
and the rank cost is exactly ||(1−x^r)R||₁. Matching moments through degree m is equivalent to R vanishing at 1 to order at least m−1. This gives a narrower finite extremal problem than comparing full Smith lists, without assuming the signs of the overlaps in the shorter word.

More generally, if gcd(r,s)=g, the residue totals of Q are constant **within each of the g cosets** of the generated shift. The root at 1 forces their sum to vanish, not each one. This is the precise obstruction to the product factorization and explains why extrapolating the coprime proof gives a wrong threshold. This is equivalent to divisibility of Q by (x^r−1)/(x^g−1), and one can keep the coset totals as an explicit extra register.

## A sharp consequence at any moment depth

If r>m−1 and s>r+m−1, the first possible degree width is E=r+s+m−1, and at that width there is a collision **if and only if the rank is at least 2^m**. Indeed the product factorization forces R to be a nonzero integer multiple of (1−x)^(m−1) at that width. Its two r-shifted copies in Q are disjoint, so the ℓ¹ mass is 2·2^(m−1)=2^m, attained by a unit multiple. The additional s-shifted value also stays disjoint because E<2s. At widths below that, degree alone rules out collisions.

The [two-moment sharp frontier](https://github.com/eliottcassidy2000/math/blob/fee67e58c92297b0ff6b1ab0680f596a6cb3ef91/research/two-folded-smith-packets-first-and-second-moment-sharp-width.md) shows that extending further in width can sharply reduce the rank. The formula above isolates the exact first-width rank cliff for every moment count. It concerns the folded observer, not Project 11's actual quotient.
