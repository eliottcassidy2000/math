# The exact height budget for integrally disjoint cyclotomic track tags

In the [one-coordinate cyclotomic test model](https://github.com/eliottcassidy2000/math/commit/25bd8b8f317075045be01b3c8b2121af1df57dba), a track can be tagged by multiplying all of its base cyclotomic indices by an integer supported on auxiliary primes. Use only auxiliary primes disjoint from the base support of **every** track. The squarefree parity code separates tracks in every characteristic. With general prime-power tags there is a different sharp tradeoff: **two auxiliary primes already suffice for any number of tracks**, and at a given tag height the exact capacity is a smooth-number count in one fewer prime.

Here height means the **largest tag** (not the largest full tagged index, which also includes the prescribed base factors). The result concerns this type of common multiplicative tag, not all possible small test charts.

## Characteristic safety is a one-prime erasure test

For auxiliary tags \(a,b\), the correct condition is that their valuation vectors differ at at least two prime coordinates. Indeed, over an algebraically closed field of characteristic \(\ell\), the root orders of a cyclotomic polynomial \(\Phi_s\) are exactly the \(\ell\)-free part of \(s\), ignoring multiplicity. This follows by factoring \(X^{\ell^e u}-1=(X^u-1)^{\ell^e}\), with \(u\) prime to \(\ell\), or by the defining divisor product for \(\Phi_s\). Deleting at most one prime coordinate therefore cannot match tags that differ at two. Because the auxiliary prime support is disjoint from the base support, the underlying base indices cannot restore a lost tag distinction. Over characteristic zero the auxiliary labels are unchanged. Thus every cyclotomic factor of one track is comaximal over \(\mathbb Z[X]\) with every factor of the other: a proper sum ideal would lie in a maximal ideal and give a common root in its residue field. The same gives comaximal blocks and integral CRT projectors. Conversely, two tags differing in just one prime coordinate can collide in that characteristic when the base indices match. This makes the condition exact for uniform protection across possible equal base indices.

Equivalently, two distinct permitted tags are incompatible exactly when their quotient in one orientation is a positive power of a single prime.

## An exact packing theorem by height

Fix an auxiliary alphabet \(Q\) with smallest prime \(q_0\), and let \(X\ge1\). It may be finite or all primes outside a fixed forbidden set. Among tags supported on \(Q\) and at most \(X\), the maximum size of a compatible code is
\[
\#\{b\le X:\text{all prime factors of }b\text{ lie in }Q\setminus\{q_0\}\}.
\]
For the upper bound, stripping all powers of \(q_0\) must be injective on a compatible code. For attainment, take **every** \(Q\)-supported integer in \(X/q_0<a\le X\). They are compatible because the ratio of the larger to the smaller is strictly less than \(q_0\), whereas any one-coordinate conflict has ratio at least \(q_0\). Stripping \(q_0\)-powers is a bijection from this top interval to the displayed set: given \(b\), multiply it by the largest power of \(q_0\) that keeps it at most \(X\). This is the optimal code, without entropy estimates or chosen parity words.

Some consequences:

* For \(Q=\{q_0,q_1\}\), the least height for \(M\) tracks is exactly \(q_1^{M-1}\). One auxiliary prime cannot distinguish even two tags.
* For fixed \(h=|Q|\ge2\), write \(r=h-1\). The capacity has leading term
  \[
  \frac{(\log X)^r}{r!\,\prod_{q\in Q\setminus\{q_0\}}\log q}.
  \]
  Indeed its exponent vectors are the integer points of the nonnegative simplex \(\sum e_q\log q\le\log X\); sandwiching by coordinate cubes changes the logarithmic threshold by at most \(\sum\log q\). Thus the minimal log-height is \(\big(Mr!\prod_{q\ne q_0}\log q\big)^{1/r}+O_Q(1)\). If allowed to choose an alphabet of fixed size from the available primes, the \(h\) smallest ones minimize height: replacing any of the \(r\) retained primes by a smaller available prime can only increase the simplex count at every height.
* If \(Q\) consists of all primes outside a fixed finite working set \(P\), the capacity is exactly the number of integers at most \(X\) coprime to \(\prod_{p\in P}p\cdot q_0\). Therefore the least height for \(M\) tracks is \(M/\rho+O_P(1)\), where \(\rho=\prod_{p\in P\cup\{q_0\}}(1-1/p)\), by counting complete residue periods. The linear height uses a growing prime alphabet instead of the exponential height of two primes.

As in the basic tagged construction, powering at working primes does not change auxiliary valuations, so this choice imposes no extra loss on the named track transport wherever the chart maps exist.
