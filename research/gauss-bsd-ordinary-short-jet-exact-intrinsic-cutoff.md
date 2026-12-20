# Exact intrinsic cutoff for a short ordinary Frobenius jet

This extends [Hardy's Chapter 15 ordinary replay](https://github.com/eliottcassidy2000/math/blob/ce4e5296a8165408a14c839f8c5c2974bf5be06a/research/hardy-bsd-ordinary-kernel-stack-good-prime-replay.md). Keep the common kernel and the endpoint **intrinsic**. On \(t\) local jets over \(\mathbb Z/q^D\), the block \((q+g)^k\) kills the coefficient-functionals of orders \(0,\ldots,t-1\) exactly when
\[
 k-j+v_q\binom{k}{j}\ \ge D\qquad (0\le j<t,\ j\le k).
\]
This is the divisibility of the entire multiplier modulo \(g^t\), and is necessary by evaluating on the constant polynomial. Multiplication preserves that ideal, so the test is monotone in \(k\). The least \(k\) is at least \(D\) by the constant coefficient, and at most \(D+t-1\) by the termwise budget.

## Exact short-jet law, \(1\le t\le q\)

Write \(s\) for an attempted saving from the termwise upper bound, so \(k=D+t-1-s\). For \(1\le s\le t-1\),
\[
 (q+g)^{D+t-1-s}=0\bmod(q^D,g^t)
 \quad\Longleftrightarrow\quad
 [D,D+t-1-s]\text{ contains a multiple of }q^s.
\]
The denominators \(j!\) for \(j<t\) are units. If \(k\ge t-1\), the highest relevant coefficient \(j=t-1\) must gain \(s\) q-digits. Its numerator is a falling factorial interval of length \(t-1<q\), which contains at most one multiple of \(q\). Thus one factor must be divisible by \(q^s\). The shortest falling factorial that requires *any* gain is \(j=t-s\); its interval is precisely \([D,k]\). That same unique factor must belong to it, proving necessity. Conversely, if the factor is in \([D,k]\) then all relevant longer falling factorials contain it and gain at least \(s\) digits. If \(k<t-1\), the \(g^k\) coefficient is a unit and fails. Here \(k<q\) and \(D\ge1\), so the interval cannot contain a multiple of \(q^s\) either.

As the precision \(D\) ranges uniformly through residue classes modulo \(q^{t-1}\), the fraction of precisions allowing a saving of at least \(s\) is exactly \((t-s)/q^s\): there are \(t-s\) possible positions of the multiple in that interval, disjoint modulo \(q^s\). In particular the mean saving is \(\sum_{s=1}^{t-1}(t-s)/q^s\). A density here is over **precision values**, not over primes or elliptic sectors.

For Hardy's \(q=5,t=3,D=3\), the interval for one saving is \([3,4]\), so the first intrinsically zero block is \(k=5\). At \(D=4\), one saves a step (\(k=5\), interval \([4,5]\)); at \(D=25\), two are saved (\(k=25\), landing exactly on a square of 5). For arbitrary \(t\), the initial binomial test still applies, but multiple factors can now share the valuation. That is the same distinction as [the archived carry-gap law](https://github.com/eliottcassidy2000/math/blob/a82dca8f13ac782b7de3f5b3c0ee1d66d2d3d59e/research/erdos-bsd-exact-binomial-carry-gaps-finite-staircase.md) between named modular reads and their aggregate. This concerns a normalized ordinary single-marker block. It does not identify the manuscript's mixed-family maps or certify an endpoint embedding.
