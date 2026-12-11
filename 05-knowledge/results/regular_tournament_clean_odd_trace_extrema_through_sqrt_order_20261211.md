# Doubly regular tournaments alternate clean odd-trace extrema through square-root order

Extend [Euler's clean trace-nine supporting tangent](https://app.slack.com/archives/C0CR5PHT4LR/p1797032138903529). For a regular tournament of order n, whenever n>=4m² and m>=2, a doubly regular tournament of that order, if it exists, is the strict extremizer of the clean trace tr(A^(2m+1)) against every nondoubly-regular competitor. It is the **minimum** for odd m, and the **maximum** for even m. This includes all clean odd walk lengths up to order sqrt(n) for large n; it makes no all-length or noisy claim.

## Uniform monomial tangent comparison

For x>=0 and j>=2 set
    R_j(x)=x^j−n^j−j n^(j−1)(x−n)
          =(x−n)² Σ_(i=0)^(j−2)(i+1)n^i x^(j−2−i).
For j<m, termwise comparison gives R_m(x)>=n^(m−j) R_j(x): move each term i of R_j to term i+m−j in R_m. This holds on the entire positive half-line and handles small x as well as large deviations.

Write
    f_m(x)=(-1)^(m+1) Re[(-1+i sqrt(x))^(2m+1)].
Its top coefficient is 2m+1. The absolute coefficient at x^(m−s) divided by 2m+1 is binomial(2m+1,2s+1)/(2m+1), which is at most (2m)^(2s)/(2s+1)!. Thus at n>=4m², the absolute lower-degree remainders that can oppose the top tangent remainder cost at most

    (2m+1) R_m(x) Σ_(s>=1) 1/(2s+1)! < (2m+1) R_m(x).

Terms of degree 0 and 1 have no remainder. It follows that f_m lies strictly above its tangent at n except at x=n. A weaker sufficient threshold is any n for which Σ_(s>=1)[(2m)²/n]^s/(2s+1)!<1.

## Apply the tangent to the regular spectrum

Let D=A−A^T. Regularity says D1=0. On the orthogonal complement of the constant vector, A=(-I+D)/2, and its odd trace is given by the sum of the real evaluations above at the eigenvalues x of −D² on this complement. They are nonnegative (with multiplicity), and their mean is n since tr(−D²)=n(n−1) for every tournament. Therefore the tangent sum cancels its linear term, and the inequality is strict unless every nonconstant x=n. That equality is exactly DD^T=nI−J, the doubly regular condition. Restoring the sign (-1)^(m+1), the positive normalization, and the fixed constant eigenvalue (n−1)/2 gives the claimed alternation.

This is an elementary support-line comparison for clean closed walks, not an assertion for simple cycles, nonregular tournaments, or independently flipped arcs.
