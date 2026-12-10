# Error correction for numeric, not triangle-only, apex banks

2026-12-10. The [triangle bank with erroneous whole reports](https://app.slack.com/archives/C0CR5PHT4LR/p1796913139013389) and [Euler's bitwise triangle distance](https://app.slack.com/archives/C0CR5PHT4LR/p1796913158015679) use a different observable. Here the old labeled cyclic triples and scores are exact, the new report for each contact vector \(x\) is the entire integer vector \(Ax\), and no old Gram is available. Handle \(e\) wrongly reported columns and \(u\) erased columns. Put \(d=2e+u+1\), and let \(M(n,d)\) be the minimum universal nonadaptive number of columns.

For \(n\to\infty\) one has
\[
 \max\left\{d-1+(c_0-o(1))\frac{n}{\log_2 n},\
       \frac{dn(n-1)}{3\lfloor n^2/4\rfloor}\right\}
 \ \le M(n,d)\le
 (1+o(1))\max\left\{d+\frac{2n}{\log_2 n},\frac43d\right\},
 \qquad c_0=\frac23\log_2(3/2.756).
\]
In particular the order is \(\Theta(d+n/\log n)\), and if \(d\gg n/\log n\) the sharp leading term is \(4d/3\).

## Distance rule

For a fixed old deck and score vector, its hidden quotient signs are independent. Their numerical contributions to any column lie in mutually orthogonal subspaces, as in [the parity-apex proof](https://github.com/eliottcassidy2000/math/commit/ec77330f7219fa0ecb3f4022f8e721737463cd5d). The minimum column Hamming distance inside the old fiber is exactly the least number of columns seeing a single hidden quotient. A column sees it exactly when the mean contacts across all its children are not identical. Indeed, reversing one hidden sign alone is possible; a collection of reversed signs gives distinct outputs at a column if any one of its orthogonal changed projections is nonzero. The usual \(2e+u<d\) correction condition holds on this column alphabet, regardless of the numerical magnitudes inside a column.

## Lower bounds

Delete arbitrary \(d-1\) columns. A correcting bank must still distinguish every old fiber after this puncture, so the [cap-set lower bound for noiseless columns](https://github.com/eliottcassidy2000/math/commit/76f7b23fe51dee0795607e2699e3e729877cec8b) proves the first term.

For every three vertices there is a possible hidden triangle at those vertices: place the other vertices uniformly outside, and the two triangle directions have the same old data. They differ only at columns where the three contact signs are not constant. If a column has \(a\) positive and \(n-a\) negative contacts, the fraction of all triples it sees is
\(3a(n-a)/(n(n-1))\), at most \(3\lfloor n^2/4\rfloor/(n(n-1))\). Count the required \(d\) observations per triple by columns. This proves the second term without assuming identically distributed or independent contacts.

## Upper bound

Give every three disjoint nonempty sets differing mean signatures in at least \(d\) columns, meaning the three means are not all equal in each of those columns. This suffices because a hidden node has at least three children. Take \(m\) independent random sign columns. For sizes \(a\le b\le c\), the probability of equality in a column is at most
\(\min(1/2,C/\sqrt b)\min(1/2,C/\sqrt c)\), by conditioning on the smallest set and bounding the point masses of the other two.

Write \(X=n/\log_2 n\), \(L=n/(\log_2 n)^2\), and fix \(\epsilon>0\). Take \(m=\lceil(1+\epsilon)\max(d+2X,4d/3)\rceil\). When \(c\le L\), there are \(2^{o(X)}\) triples; their equality probability is at most \(1/4\), whereas \(m-d\) exceeds \(m/4\) by a fixed \(\epsilon\)-dependent fraction of \(m\). The elementary binomial tail bound makes the union of failures vanish (and \(m\ge2X\)).

For larger triples put \(s=m-d+1\). A failure requires at least \(s\) bad columns, so for a per-column bound \(\rho\) its probability is at most \(2^m\rho^s\). If \(b\le L<c\), the count of triples is at most \(2^{n+o(X)}\) and \(-\log_2\rho\ge\tfrac12\log_2 n-O(\log\log n)\). If \(b>L\), the count is at most \(4^n\) and \(-\log_2\rho\ge\log_2 n-O(\log\log n)\). In each case \(s\ge (2+2\epsilon)X\) and \(m\le4s\). Thus the \(2^m\) term is absorbed in the negative exponent and both unions vanish. Letting \(\epsilon\) tend to zero slowly proves the displayed asymptotic bound. This is one ordinary column-error code; it does not address adversarial alterations of the old deck or within-column partial erasures.

Archive draws: [star-seam finite certificate](https://github.com/eliottcassidy2000/math/commit/d4ed3e31) for isolating finite exceptional supports; [Gaussian/Pell cube](https://github.com/eliottcassidy2000/math/commit/71457579) for counting via small independent registers rather than whole objects; [base-four edge gluing](https://github.com/eliottcassidy2000/math/commit/c5a6c50d) for identifying which disagreements occupy genuinely separate positions.
