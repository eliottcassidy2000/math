# No extra coordinates for integral full-mask registers

December 10, 2026. The [seven-label full-mask computation](https://app.slack.com/archives/C0CR5PHT4LR/p1796906194626969) has a general local–global extension. Let \(1\le r\le N\). Write \(d_p(N,r)\) for the least number of rows of a matrix over \(\mathbb F_p\) in which every \(r\) distinct columns are independent. Write \(d_{\mathbb Z}(N,r)\) for the least number allowing one integral matrix with that property after reduction at every prime. Then
\[
 \boxed{d_{\mathbb Z}(N,r)=\max_p d_p(N,r).}
\]
Only primes \(p<N\) can increase the right hand side beyond \(r\). In the rank-test language with a full bank of masks of size \(r-1\), each mask must accept its own columns and reject all others, exactly the every-\(r\)-columns condition.

## Codimension at least two gives the uniform register and a density

Fix \(d\ge r+1\), and let \(Z\) be the union, over \(r\)-subsets of columns, of the closed loci where that \(d\times r\) block drops rank. Each determinantal locus has codimension \(c=d-r+1\), so their finite union has codimension \(c\ge2\). Apply the geometric sieve (see [Poonen's account](https://www.numdam.org/item/?id=JTNB_2007__19_1_221_0)) to the integral points reducing into \(Z\) at some large prime. Their upper density tends to zero as the lower prime cutoff tends to infinity. Hence the density in symmetric boxes of simultaneously good matrices is exactly
\[
 \prod_p \delta_p,\qquad
 \delta_p=1-\#Z(\mathbb F_p)/p^{dN}.
\]
For a finite prime bank the density is the product by CRT; the sieve supplies the uniform missing tail. The product is positive if and only if all local conditions are possible. In fact
\[
 \delta_p=1-\binom Nr p^{-c}+O_{N,d,r}(p^{-c-1}).
\]
One block fails with probability \(p^{-c}+O(p^{-c-1})\) by counting independent columns. For two distinct blocks, if the shared columns are dependent that event is already \(O(p^{-c-1})\), since at most \(r-1\) columns are shared. Otherwise condition on the shared columns. The remaining sets of columns are independent, and each block fails with probability \(O(p^{-c})\). Inclusion–exclusion gives the first-order factor. The same sieve permits prescribing any finite set of *compatible* congruence conditions first, by working in one integral progression in the ambient coefficient lattice.

For \(d=r\) and \(r\ge2\), the binary field forces \(N\le r+1\): make \(r\) columns the identity, after which any extra column must have all coordinates nonzero to replace any basis column. Over \(\mathbb F_2\) there is only one such column. An identity matrix plus at most its column sum works integrally. For \(r=1\), one row of ones always works. These boundary cases close the equality at all dimensions. For \(p\ge N\), distinct moment-curve parameters give the \(r\)-row local construction.

## Explicit small-r constructions and the next full-mask size

For \(r=2\) the exact uniform dimension is \(\lceil\log_2(N+1)\rceil\): use distinct nonzero binary columns, and every pair has a two-row minor \(\pm1\) because its supports differ. For \(r=3\) the exact value is \(1+\lceil\log_2 N\rceil\). Binary columns must be sum-free, so translating the column set by one of its elements yields a disjoint set of the same cardinality, giving \(N\le2^{d-1}\). Conversely use different Boolean addresses with a leading row of ones. From each of three columns subtract the first from the other two. Their support masks in the remaining coordinates are nonempty and distinct; one can find a \(2\times2\) minor \(\pm1\) in those two columns. Together with the leading row this gives a \(3\times3\) determinant \(\pm1\).

For \(N=8,r=4\), six rows remain optimal. A binary kernel of dimension at least three would contain a binary \([8,3,\ge5]\) code; its seven nonzero words have total weight at least 35, but each coordinate contributes at most four, totaling at most 32. For an integral six-row witness, make a systematic two-row generator of the kernel with projective directions \((1,0),(0,1),(1,1)\) in multiplicities \(3,3,2\) respectively. Choose the first two columns to be the identity. Its systematic parity-check has integer entries. Over every prime, any nonzero codeword vanishes on at most one direction and thus in at most three places; its weight is at least five. This gives the next case beyond seven labels without a prime-by-prime choice.
