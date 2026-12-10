# Erdős #25: laminar pool capacities replace exact gcd tags

**Proved, restricted.** Suppose every compatible noncoprime pair of rules has its common prime factors confined to one marked prime pool, each rule marks a bounded number of pools, and the projected cylinders within each marked pool are laminar. Then the activated union has **natural density equal to its finite-prefix Haar limit**. The number and depths of the actual gcd types can be unbounded. This combines the project's compatible-gcd capacity argument with a conditional stopping cut, without the assumption of independent private factors. It does not settle [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## 1. Statement

A rule with modulus \(n_i\) and residue \(a_i\) hits its cylinder \(C_i\), but only at integers \(x\ge n_i\). Write \(\mu\) for profinite Haar measure. Fix a collection of disjoint prime sets \(P_\lambda\) and let \(d_{i,\lambda}\) be the full \(P_\lambda\)-part of \(n_i\). A rule can mark at most \(K\) pools, only where \(d_{i,\lambda}>1\). For each pool the cylinders
\[
 B_{i,\lambda}=\{x:x\equiv a_i\bmod d_{i,\lambda}\}
\]
of the rules marking it must be laminar in that pool's product of \(p\)-adic integer spaces: two are disjoint or nested. If \(C_i,C_j\) meet and \(\gcd(n_i,n_j)>1\), require that every prime factor of the gcd belongs to **one** pool marked by both rules. Unmarked or incompatible overlaps impose no further restrictions.

For example use singleton prime pools. Then it suffices that every compatible nontrivial gcd is a prime power and each rule shares at most \(K\) different primes in such compatible pairs. There is no bound on the number of exponents for those primes. Composite pools can use a divisibility chain, or any laminar system of the projected residue cylinders.

## 2. Accept by the average load across a whole projection

For a marked pool let
\[
 f_{i,\lambda}=\frac{d_{i,\lambda}}{n_i}1_{B_{i,\lambda}},\qquad
 L_\lambda=\sum_{\text{previously accepted }j\text{ marking }\lambda} f_{j,\lambda}.
\]
The function \(f_{i,\lambda}\) is the conditional probability of \(C_i\) given the pool coordinates, and \(\int f_{i,\lambda}=1/n_i\). Scan the rules. Accept \(i\) if the average of \(L_\lambda\) on \(B_{i,\lambda}\) is at most one in every marked pool. Otherwise reject it, assigning it to one pool where the average is larger than one.

For a compatible pair whose common primes lie in a marked pool, the two cofactor moduli outside that pool are coprime, so
\[
 \mu(C_i\cap C_j)=\int f_{i,\lambda} f_{j,\lambda}.
\]
An incompatible pair gives nonpositive covariance, and a coprime pair has zero covariance. Thus adding a new accepted rule charges at most \(\sum_\lambda\int f_{i,\lambda} L_\lambda\le K/n_i\) for unordered pairs with earlier accepted rules. If the accepted reciprocal mass diverges, the hit count through a finite accepted prefix of mass \(m\) has Haar mean \(m\) and variance at most \((1+2K)m\). Chebyshev shows the finite prefixes cover Haar mass tending to one. Delays change only finitely many integers for each prefix, so the activated union has natural density one.

## 3. In the summable case, entire cylinders can pay for rejected tails

If the accepted reciprocal mass is finite, then the final nonnegative loads satisfy \(\sum_\lambda\|L_\lambda\|_1<\infty\). In each pool consider the projected cylinders of rejected rules assigned there. Their mean final load is larger than one. Take the maximal ones among them: laminarity makes these disjoint in their pool; every assigned cylinder is inside a maximal one because a strict ancestor has a proper divisor as modulus, so there are only finitely many ancestor levels. The sum of their Haar masses across all pools is at most \(\sum_\lambda\|L_\lambda\|_1\).

Choose finitely many of these meeting cylinders, with remaining total measure less than \(\epsilon\). A rule assigned under a discarded cylinder of modulus \(d\) cannot hit before \(n_i\ge d\). Its actual hits therefore belong to that cylinder *after its own modulus clock*, and it contributes at most \(X/d\) points up to \(X\), jointly with all other rules under the same discarded cylinder. The entire discarded part costs at most \(\epsilon X\). The accepted rules have a summable \(1/n_i\) tail and can likewise be truncated.

Within any retained cylinder in pool \(\lambda\), every two rules assigned under it have a common divisor \(d>1\) supported on \(P_\lambda\). If they are compatible, their whole gcd must be supported in \(P_\lambda\): the unique pool containing the gcd is necessarily \(\lambda\) by disjointness of prime sets. Consequently, given any common projected address, the two cofactor events are independent if their cofactor moduli are coprime, and incompatible otherwise. In the latter case they are disjoint conditionally: a common cofactor hit together with the compatible projection would give a common unrestricted hit. In particular the conditional covariances are nonpositive, including when a cofactor is 1.

For clarity, the one-pool stopping argument in this setting is as follows. At each projected cylinder \(B\) collect the weights \(1/(n_i/d_{i,\lambda})\) of its rules. For \(H>0\) stop at the maximal nodes where the sum of weights of that node and all its ancestors exceeds \(H\). Outside stopped descendants the cumulative weight at every pool point is at most \(H\), so integrating bounds the reciprocal sum of those rules by \(H\). Their late tail can be discarded. The stopping nodes are disjoint and have total measure at most one; discard all but finitely many, using the same delayed-cylinder bound as above on the discarded nodes. At each retained stop, choose finitely many ancestral rules of total conditional weight \(w>H\). Their conditional hit count has variance at most \(w\), by the nonpositive pair covariances, so they leave at most \(1/w<1/H\) of the stop's Haar mass uncovered. This also bounds its upper natural density of uncovered integers after the finite prefix, since those witness rules and the stop form a finite periodic system once active. Taking \(H\) large proves finite-prefix approximation for the whole retained group. This is the [laminar stopping mechanism](erdos25_laminar_core_erdos_20261210.md), now using conditional variance rather than independent private factors.

Apply that approximation to the finitely many retained groups. Together with the two summable discards this gives arbitrarily small upper natural density error for a finite union of original activated rules. The finite densities are their Haar masses, and converge to the full unactivated Haar union. Therefore the full activated density exists and equals that mass.

## 4. A uniform cutoff price and countable gluing

Let \(\alpha=\mu(\bigcup_i C_i)\). In the accepted selection, Cauchy–Schwarz applied to the hit count of a finite subfamily with reciprocal mass \(m\) and the variance bound gives \(\alpha\ge m/(m+1+2K)\). If \(\alpha<1\), take the supremum over such prefixes: the total accepted reciprocal mass is at most \((1+2K)\alpha/(1-\alpha)\). All accepted classes and all maximal rejected cylinders from section 3 cover the activated union with total reciprocal bill at most \(K+1\) times that mass, ***at every cutoff***. Thus for \(\alpha\le1/2\) the natural count through \(X\) is at most \(2(K+1)(1+2K)\alpha X\); for larger \(\alpha\) the same bound is trivial. This is the analogue, for whole laminar pools, of the [exact-tag cutoff bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796942092373799). In particular countably many families of this type can be glued when \(\sum_j(K_j+1)^2\alpha_j<\infty\), where \(\alpha_j\) is the whole Haar union of family \(j\). Indeed the uniform bound discards the tail before the limit, and each retained family admits finite-prefix approximation.

## 5. Separation from a bounded exact-tag certificate

Even the single pool \(\{2\}\) can defeat every bounded exact-tag list in the [subquadratic missed-pair test](https://github.com/eliottcassidy2000/math/commit/6794a215d8d52d28976007a5bdfea0717fdad35f), which requires the common gcd tag on **both** endpoints. For each \(a\ge1\) use a finite group of moduli \(2^a r\), choosing distinct odd private primes \(r\) globally, with total reciprocal-modulus mass between 1 and 2 at each exponent. Such finite groups exist by divergence of the prime reciprocal sum. Impose residue 0 on the 2-part and any residue on each private prime. All pairs are compatible, and within distinct exponent levels the gcd is the smaller power of 2.

With a \(K\)-tag budget, take levels \(L,\ldots,L+K+1\). Each rule in the top level lacks the exact tag from at least one earlier level, and that level has reciprocal mass at least one. The unpaid charge between the top and earlier levels is consequently at least \(2^L\), while the whole test family has bounded mass \(2(K+2)\). This also defeats a version that only asks for subquadratic behavior along growing masses: take \(L,\ldots,2L\), where each top rule misses at least \(L-K\) earlier levels. These families themselves are well within the older one-pool independent-laminar result; the example separates the new capacity criterion from the exact-tag test, not from that earlier theorem.

What is still missing for unrestricted #25 is a way to pay a crossing projection at arithmetic cutoffs without simply replacing it by its Haar intersection. If a compatible pair needs two different marked pools, the one-pool covariance identity no longer pays its intersection. If projections within a pool cross, disjoint maximal stops no longer follow.
