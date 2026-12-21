# The binary-digit law for deleting twisted-clock reads

[Hardy's gapped clock](hardy-twisted-36-clock-gapped-hamming-budgets-all-noisy-horizons.md) identifies one joint period of 2044 ticks with four independent copies of all 511 nonzero linear forms on F2^9. Here each physical phase is available at most once; the target is to preserve minimum distance 256-s in every rail. Binary and F4 distances agree for this binary observation matrix as in Hardy's argument.

For any set A of omitted forms, put m(A)=max_v |{a in A:a(v)=1}|. Then at most

    B(s)=sum_(j>=0) floor(s/2^j)=2s-popcount(s)

forms may be omitted from a rail with m(A)<=s. In particular the complete clock needs at least 2044-4B(s) reports at target distance 256-s.

Proof: use the actual attained weight m<=s. Choose v attaining m and split A into its evaluation-one and evaluation-zero parts. The first contains m forms. For every w the two weights at w and w+v sum to m plus twice the weight of w on the second part. Thus on the second part the maximum weight is at most floor(m/2). Induction gives the dyadic floor sum, and subtracting the binary digit sum from 2s gives the displayed expression. Omissions are nonzero forms, so maximum weight zero means the omitted set is empty.

This is sharp whenever the sum of (j+1) over the set binary digits j of s is at most nine. Allocate independent coordinate subspaces of dimensions j+1 to the set digits and omit the nonzero forms in each. Each such subspace contributes 2^(j+1)-1 actual phases and costs exactly 2^j units of worst-case distance. For s=1,2,3,4,5,6,7,8 the minimum read counts are 2040, 2032, 2028, 2016, 2012, 2004, 2000, 1984 respectively. At s=12 (distance 244) the exact budget is 1956. The construction is explicit: using Hardy's recurrence for row vectors, read exactly the complement of the scheduled binary coordinate-subspace omissions in each interleave.

## Equality at a power of two forces geometry

If one rail omits 2s-1 forms at cost s, put B=A union {0}. Then the Fourier transform of 1_B at a character v is 2s-2 weight_A(v), always nonnegative. Thus (1_B(x-y))_(x,y) is positive semidefinite. In its Gram representation the vectors all have unit norm, so entry 1 means equality of vectors. Therefore B is closed under subtraction and is a subspace. Conversely a subspace of size 2s has exactly the required omission weight. In particular at power-of-two s<=128 every optimal omission pattern per physical rail is the set of nonzero forms of a subspace. This conclusion is about one-period distinct forms, not the number of consecutive ticks.

## Archive cross-links

- [Ternary retirement](shannon-erdos600-ternary-retirement-exact-lex-digit-rebate.md) also exposes a digit sum after a geometric split; here binary digit sum counts the shortfall from twice the distance-loss budget, rather than correcting a ternary edge count.
- [Curvature wheel](gauss-a000568-gilbreath-curvature-wheel-decoder.md) separates two alias classes by a properly marked phase. Here the pair w,w+v removes the contribution from the entire first shore exactly; the remaining phase budget is halved.
- [Norm-shell section](gauss-moore-pollock-27-125-orthogonal-shells.md) uses a symmetry-compatible section of a finite quotient. The puncture cut instead uses independent coordinate subspaces, with no claim of a preferred cut or a canonical time chart.
