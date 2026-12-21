# Exact guard recovery and the largest hidden interaction in dyadic Gilbreath mixtures

Apply [Lagrange's exact dyadic-window mixture theorem](https://github.com/eliottcassidy2000/math/blob/f767ab1bfe41b6dcf2f8cf5599224944a1e1058f/research/lagrange-gilbreath-dyadic-window-limit-mixtures-exact.md) to a fixed bank of \(r\) named low Pascal masks. Each named mask \(i\) is active iff every fair high bit in its guard set \(H_i\) is one. The high bits are independent; guards may share bits. This note characterizes the possible marked activation laws, quantifies exactly what all lower-order reads can miss, and gives a Gilbreath window in which the full loss is physically visible without labels.

**Result.** Suppose \(r\ge2\) and two such laws agree on every proper marginal. The largest possible total variation between them is
\[
 2^{r-1-2^{r-1}}.
\]
To have any nonzero ambiguity, one bank must use at least \(2^{r-1}\) distinct high coordinates. Both bounds are attained simultaneously, and a finite-length raw word read can see the entire discrepancy of the *limiting* unmarked window laws.

## 1. Recovering the high-bit sharing

For \(A\subseteq[r]\), let \(q_A\) be the probability that its named activations are all one. On the finite positive guard bank \(q_A=2^{-u(A)}\), where \(u(A)=|\cup_{i\in A}H_i|\) and \(u(\varnothing)=0\). Permanent masks have \(H_i=\varnothing\); if a more general model includes a mask that never activates, remove its identically zero coordinate first. Define \(m_B\) for each nonempty \(B\subseteq[r]\) to be the number of high-bit coordinates requested by exactly the marks in \(B\). Then
\[
 u(A)=\sum_{B\cap A\ne\varnothing}m_B,\qquad
 v(A):=u([r])-u([r]\setminus A)=\sum_{\varnothing\ne B\subseteq A}m_B .
\]
Thus Boolean inversion gives
\[
 m_B=\sum_{A\subseteq B}(-1)^{|B|-|A|}v(A).
\]
Conversely, if the inverted quantities are nonnegative integers, instantiate that many independent high bits of each incidence type. The union exponents then agree with the specified ones, and inclusion-exclusion gives the entire activation law. This identifies every sharing type up to renaming equivalent high bits and forgetting unused coordinates. Mere integrality of the individual \(u(A)\) is not enough; the inverted counts must be nonnegative.

## 2. Hiding exactly the top interaction

If two banks agree on every proper marginal, their union exponents agree on every proper subset. Reverse the names of the banks if necessary so that \(d=u_+([r])-u_-([r])>0\). Differences of their incidence counts are uniquely forced to be
\[
 m_B^+-m_B^-=d(-1)^{|B|+1}\qquad(B\ne\varnothing).
\]
For example, summing this signed pattern over sets \(B\) that meet any proper \(A\) gives zero by subtracting two alternating sums; summing over all nonempty \(B\) gives \(d\). This checks the formula independently of the inversion. Hence the large bank uses at least \(d\,2^{r-1}\) bits and the small one at least \(d(2^{r-1}-1)\). The lower counts are attained by assigning \(d\) fresh coordinates to each odd nonempty membership type in one bank and each even nonempty type in the other.

The probability \(q_{[r]}\) of all activations changes by absolute amount \(2^{-u_+([r])}(2^d-1)\). Because all proper inclusion probabilities agree, inclusion-exclusion says every exact activation state's probability changes by this same magnitude, with alternating signs. Thus the TV is \(2^{r-1-u_+([r])}(2^d-1)\). At \(d=1\) with the minimal odd/even banks it is \(2^{r-1-2^{r-1}}\). For \(d\ge1\), increasing \(d\) by one multiplies the upper bound by at most \(3/2^{2^{r-1}}<1\), proving the maximum. If there were an identically zero activation, the full law would instead be determined by the proper marginal deleting that mark, so it cannot enlarge the maximum.

For example at \(r=3\), both banks have singleton activation probabilities \(1/4\) and pair probabilities \(1/8\). The triple probability is \(1/16\) in the bank of four odd types and \(1/8\) in the bank of three even types. Their TV is \(1/4\). At \(r=4\) everything up to triples can match, while the largest possible TV is \(1/32\).

## 3. A raw window with no loss from omitting the names

Take low period \(P=4^r\), with shifts unneeded: mask \(i\), for \(0\le i<r\), has Lucas index \(P-4^i\). On one period it marks the final \(4^i\) addresses. For an active subset the XOR of these nested suffixes has number of ones equal to the alternating sum of their lengths in decreasing size order, starting with plus. These weights distinguish all active subsets. Indeed the coefficient digit of \(4^i\) is \(0,\pm1\); in a difference of two such sums the largest nonzero digit dominates the total from smaller digits because \(2\sum_{j<i}4^j<4^i\). A length-\(P\) consecutive read of a cyclic low orbit therefore identifies its active subset simply by counting ones, without knowing the phase. The limiting raw window laws consequently have exactly the activation TV. Move the finite banks to arbitrarily high coordinates as in Lagrange's construction to realize both limiting laws at cap \(r+2\). This does not assert equality of all short raw-word marginals.

The [earlier empirical periodic-mixture result](https://github.com/eliottcassidy2000/math/blob/a3b9a87e7c28350dc38a853918d33e5fd1fc98f2/research/erdos-gilbreath-fixed-cap-empirical-periodic-mixtures.md) supplies the orbit decomposition; the archive's [named wheel inversion](https://github.com/eliottcassidy2000/math/blob/c2d36cf6f155c0d6910fce19dc70e0803f2a6984/research/heraclitus-gilbreath-pooled-wheel-inverse-condition-number.md) inverts probability weights instead of the logarithmic union rank; the [MRB half-guard example](https://github.com/eliottcassidy2000/math/blob/c7b175502d47b965b509773f10b8febe52203f56/research/mrb-frobenius-guard-sharp-homogenization-horizon.md) has a specified shared incidence type and would not by itself describe arbitrary guard banks. This is a classification for the model's entire aligned dyadic windows, not a prime distribution theorem.
