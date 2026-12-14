# The binary two-plane circuit reverses at every nontrivial precision

Use the [Grassmann image-circuit bank](https://github.com/eliottcassidy2000/math/blob/74363d69620ec79a5ca973ecf1416e19e6759154/research/ramanujan_grassmann_duality_arbitrary_arity_transvection_circuit_20261214.md) with \(m\ge3\) returns over \(\mathbf F_2\), on two-planes (original bank) and complementary planes (identified with two-planes for the dual bank). Let \(F_m(a)\) be the original minus dual \(\log_2\) image size of the full norm modulo \(2^a\). The [full orbit polynomial](https://github.com/eliottcassidy2000/math/blob/2f84386da7963096cae69c80d92e987a271fe4c5/research/ramanujan_grassmann_circuit_fixed_gap_but_equal_norm_rank_20261214.md) gave examples of repeated sign changes. The pattern is exact:

- \(F_m(1)=0\).
- For every \(2\le a\le m\), the sign is \((-1)^{m+a}\). Each step after mod 4 reverses the ordering until mod \(2^m\).
- For \(a\ge m\), the difference stays positive at \((2m-3)(2^{m-1}-1)-1\).

Thus the number of reversals grows without bound, even though the carrier and named return bank are unchanged during the comparison. This is a finite framed statement, not an absolute-shtuka realization. It is also a different family from the [triangular class-two Smith comparison](https://github.com/eliottcassidy2000/math/blob/648a3469efe011d08e6ff49a1fc0f8d457a892c2/research/triangular_artin_full_norm_smith_three_precision_reversals_20261214.md), whose binary norm has a fixed number of reversals.

## Reverse the orbit levels and alternate their signs

Let \(c_j\) be the difference of the *numbers of orbits* of size \(2^j\). Put \(R_m(z)=\sum_j c_j z^{m-j}\) and \(B_m(z)=(-1)^{m-1}R_m(-z)\). One orbit of size \(2^j\) contributes a single nonzero Smith entry \(2^{m-j}\). Thus
\[
F_m(a)=[z^{a-1}]\frac{R_m(z)}{(1-z)^2}.
\]
Write \(H=2^{m-1}\). Substituting \(q=2\) in the orbit polynomial, dividing element-count coefficients by \(2^j\), and reversing/alternating gives
\[
B_m(z)=H\bigl((1+2^{1-m}z)(1+2z)^m-(1+2z)(1+z)^m\bigr)
       +(-1)^{m-1}(H-1)z(1+2z).
\]
For the coefficient check, in the support sum \(H_h=1\) and \(2E_h\) equals 2 for even \(h\) and 0 for odd \(h\). Temporarily treat the original rank at \(h=m\) as \(m\), as at the other supports. The resulting coefficient of \(z^k\) in the transformed polynomial is
\[
H\left(\binom m k(2^k-1)-\binom m{k-1}(2-2^{k-m})\right).
\]
At \(h=m\), its true rank is \(m-1\); that correction is precisely the displayed multiple of \(z(1+2z)\). The apparent extra \(h=0\) term in the binomial sum equals the Gaussian rank-zero contribution, since \({m\brack2}_2-{m+1\brack2}_2=-H(2^m-1)\). This yields the identity at all degrees, including the constant and terminal levels.

## The finite coefficient dominance

Define \(A_m(z)= (1+2z)^m/(1+z)^2-(1+2z)(1+z)^{m-2}\). Then
\[
A_{m+1}=(1+2z)A_m+z(1+2z)(1+z)^{m-2}.
\]
For \(1\le k\le m-1\) its coefficient satisfies \([z^k]A_m\ge k-1\), and \([z]A_m=m-2\). For the former inequality start at \(m=3\); induction maintains the previous coefficients through degree \(m-1\) because the constant coefficient is zero and the available lower coefficients are nonnegative. At the new boundary, the exact formula \([z^{m-1}]A_m=m-2\) follows by expanding \((1+2z)^m=((1+z)+z)^m\): after division, only the term with \(z^{m-1}\) can contribute there, giving \(m\), and the subtraction costs 2.

Now \(B_m(z)/(1+z)^2\) consists of \(HA_m\), the extra summand \(z(1+2z)^m/(1+z)^2\), and the top-support correction. The extra summand has nonnegative coefficients through degree \(m-1\): the binomial expansion just used has no negative-power terms before degree \(m-1\) even before the extra factor of \(z\). At degree \(k\ge1\) the correction has absolute value \((H-1)|2-k|\), by the coefficients of \(z(1+2z)/(1+z)^2\). For \(2\le k\le m-1\), the term \(HA_m\) is at least \(H(k-1)>(H-1)|2-k|\); at \(k=1\) it is at least \(H>H-1\). Thus every coefficient at degrees 1 through \(m-1\) is strictly positive. Translating the alternating sign back with \(k=a-1\) proves the claim.

Finally \(R_m(1)=0\) by evaluating \(B_m(-1)\). Once \(a\ge m\) all orbit levels enter linearly, so \(F_m(a)=-R_m'(1)\); differentiating at \(-1\) gives the stated plateau. For \(m=3\) this reproduces the signed differences \(0,-8,+8,+8,\ldots\) at precisions \(1,2,3,4,\ldots\). An independent arithmetic replay of the source orbit polynomial verified the transformed coefficients and the sign inequalities for \(m=3,\ldots,100\) (5,145 coefficient tests). The proof does not use that range cutoff.

The [marked matrix atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) supplies the distinction between an end-of-bank statistic and marked intermediate levels. Here precisely those levels create the reversals: evaluating only the free-orbit coefficient gives equality, and only the total eventual offset gives the opposite impression of a stable comparison.
