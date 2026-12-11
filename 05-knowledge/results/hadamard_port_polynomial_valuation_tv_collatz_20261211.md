# Quantitative odd-prime valuation coupling under a full Collatz prefix

December 11, 2026. This upgrades the [odd-port Dickman limit under a Collatz prefix](https://app.slack.com/archives/C0CR5PHT4LR/p1796947444556779) to the exact valuation vectors, with one quantitative bound valid for arbitrarily specified events in those vectors. It also applies to the [fixed-tournament parity trades](https://app.slack.com/archives/C0CR5PHT4LR/p1796947480620379).

**Theorem.** Fix a finite collection of nonconstant monic integer polynomials \(f_i\), not necessarily relatively prime; fix \(\epsilon>0\). Let \(k\) be uniform over any integer interval in one dyadic progression, containing \(N\) points in that progression. For \(y\ge e^4\) and sufficiently large \(u=\log N/\log y\), the law of \((v_p(f_i(k)))_{i,\;2<p\le y}\) is within
\[
 O_{f,\epsilon}\big(\exp[-(1/2-\epsilon)u\log u]+N^{-c_{f,\epsilon}}\big)
\]
in total variation of the joint odd-prime Haar model, with \(c_{f,\epsilon}>0\). At each \(p\) the same Haar argument is used for all \(f_i\); independence is only across distinct primes. The bounds do not depend on the progression residue or the interval location.

For a fixed odd-order tournament, one may choose the dyadic progression by **any prescribed finite odd-start Collatz prefix** of its port polynomial: on odd ports the polynomial is a 2-adic bijective isometry. The estimate needs only the actual resulting sample size \(N\). This asserts a model for cover counts, not for Hamilton counts in general.

## Good primes: exact valuation as a pushforward of the linear address

Factor the collection into distinct monic rational irreducibles; their integer coefficients follow from Gauss's lemma. Declare odd primes dividing their discriminants or their pairwise resultants bad. This is a finite set. At each good prime, the distinct factors have disjoint simple root sets mod \(p\). Hensel supplies a unique root in \(\mathbb Z_p\) for each one. The valuation of a factor at any \(k\) equals the sum of the valuations of \(k-\rho\) over its roots \(\rho\in\mathbb Z_p\): outside their residue cells it is zero, and inside each cell all other terms are units and the local factor is a unit times \(k-\rho\). Fixed multiplicities can be restored by weighted sums.

On a dyadic progression \(k=c+2^h j\), the parameter \(j\) runs over consecutive integers and the map to \(k\) is an affine bijection at every odd prime. Assign the finitely many good-prime roots to a bounded number of marked profinite coordinates, arbitrarily padding inactive slots, and apply the [multishift valuation coupling](hadamard_erdos25_marked_shifted_valuation_tv_20261211.md) to \(j\). Omitted primes may be projected out. Pushforward cannot increase total variation, giving the theorem with bad primes omitted.

## Keep every bad-prime digit as well

Fix a small \(\eta>0\) depending on \(\epsilon\). If the finite bad-prime set is nonempty, take depths \(K_p\asymp_f\eta\log N/\log p\) with \(\prod_{p\ \mathrm{bad}}p^{K_p}\le N^\eta\). Truncating each bad-prime valuation at \(K_p\) makes it a function of the residue modulo this product \(B\). The integer frequencies of these \(B\) residue classes differ from uniform in total variation by \(O(B/N)\). Inside each class the sample has size \(N/B+O(1)\), and its new progression is still affine-unit at every good prime. Thus the preceding quantitative estimate applies uniformly on each class. Since the retained sample exponent is at least \(1-\eta\), taking \(\eta\) small and using a slightly smaller error parameter in the good-prime estimate retains the displayed \(1/2-\epsilon\) coefficient measured at the original \(N\).

Finally the truncation misses only a power-small mass on both sides. If a monic polynomial of degree \(d\) has \(p\)-adic valuation at least \(K_p\), in a splitting field some root \(\rho\) has \(v_p(k-\rho)\ge K_p/d\). Any two integer arguments in such a ball are congruent mod \(p^{\lceil K_p/d\rceil}\). Each root ball therefore costs at most \(p^{-\lceil K_p/d\rceil}+O(1/N)\) on the actual progression, and just the first term under Haar. Sum over the finitely many bad-prime roots and polynomials. This proves the claim for the complete vectors, even if a polynomial vanishes exactly at one of the sampled integers.

The conditioning is applied before any digit truncation. It does not claim independence between polynomial marks sharing a root or between different roots at the same prime; those correlations are present in the comparison measure.
