# Erdős #25: an anchor-collision bound and a finite-core density theorem

**Proved, restricted case.** Partition the congruence rules into countably many groups by a chosen integer representative of the residue. A shared prime can create positive correlation between two groups only if it divides the difference of their representatives. This gives an explicit weighted second-moment criterion for [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). In particular, the density exists if all such collision primes belong to a fixed, bounded-depth core. The primes outside the core may be shared by arbitrarily many rules; the individual group footprints need not be summable. The unrestricted problem remains open.

## 1. Setup and the pairwise inequality

A rule of modulus \(q\) and representative \(e_q\equiv a_q\pmod q\) is active at \(n\ge\tau_q\). Use the usual activation \(\tau_q=q\) and nonnegative canonical representatives, or more generally assume all clocks are finite and
\[
1\le n-e_q\le Cn
\tag{1}
\]
at every active hit, for one fixed constant \(C\). Let \(M\ge1\) be fixed. Assume each modulus decomposes as \(q=d_qr_q\), where \(d_q\mid M\) and \((r_q,M)=1\). The case \(M=1\) has no conditioning.

Condition the periodic Haar law on \(n\equiv b\pmod M\). For a group with representative \(e\), discard the rules with \(d_q\nmid b-e\). Let \(A_{e,b}\) be the unactivated union of its remaining \(r_q\)-tests on this fiber, and \(\theta_{e,b}=\mu_b(A_{e,b})\) its conditional Haar footprint. For \(p\nmid M\), let \(D_{e,b}(p)\) be the supremum of \(v_p(r_q)\) in this group, zero if no such prime occurs and possibly infinite. For \(e\ne f\) define the finite factor
\[
\kappa_b(e,f)=
\prod_{p\nmid M}
p^{\min\{v_p(e-f),D_{e,b}(p),D_{f,b}(p)\}} .
\]
Then
\[
\mu_b(A_{e,b}\cap A_{f,b})\le
\kappa_b(e,f)\theta_{e,b}\theta_{f,b}.
\tag{2}
\]

Indeed, at \(p\nmid M\) and nonnegative integer levels \(i,j\), the marginal divisibility probabilities at the two centers are \(p^{-i},p^{-j}\). The joint probability is zero if \(v_p(e-f)<\min(i,j)\), and otherwise is \(p^{-\max(i,j)}\). Thus for levels through the two group depths it is at most the local factor in (2) times the product of the marginals. Expanding any nonnegative increasing function of each valuation as a nonnegative combination of level indicators proves the same bound for the product of the two functions. This step includes their constant terms.

For finite rule sets, a group indicator is increasing as a function of its own valuations. Apply the one-prime inequality with all other primes fixed. Integrating out that prime leaves two nonnegative functions still increasing in their own remaining coordinates. CRT gives independence of distinct prime coordinates on the fiber, so iteration proves (2). Finite approximation then gives the countable version. A shared prime with \(p\nmid e-f\) costs no positive factor: the two centers cannot both demand positive depth there. The factor is sharp for suitable single pairs of compatible divisibility thresholds at that prime, although simultaneous sharpness for whole group unions is not asserted.

## 2. A conditional density criterion

For each residue \(b\bmod M\), assume at least one of the following.

1. \(\sum_e\theta_{e,b}<\infty\).
2. There are finite anchor sets \(F\) along which \(S_F=\sum_{e\in F}\theta_{e,b}\to\infty\) and
\[
\sum_{\substack{e,f\in F\\e\ne f}}
(\kappa_b(e,f)-1)\theta_{e,b}\theta_{f,b}=o(S_F^2).
\tag{3}
\]

Then the activated union has logarithmic density equal to its unactivated finite-prefix Haar limit.

In the summable case, use the [harmonic domination and finite mask estimates](erdos25_growing_anchor_clock_and_harmonic_domination_erdos_20261210.md). Here is why they still apply on a fiber. Fix \(e,b\). For a hit in that group and fiber put \(m=n-e\). Every remaining \(r_q\) is coprime to \(M\), so the ordinary periodic mass of its multiples in \(m\) (or of a Boolean formula in such multiples) equals its conditional mass in the original fiber. By (1) in the setup, \(0<m\le CX\) and \(1/n\le C/m\). For an upper bound drop the extra condition \(m\equiv b-e\bmod M\); this loses at most a fixed constant after normalizing by the fiber's harmonic mass. The bound for a whole group is \(C H_{CX}\theta_{e,b}\). For a group after deleting its finite prefix of rules, once the finitely many selected clocks have fired, the bound is \(C Z_{CX}(\theta_{e,b}-\theta_{e,b,\mathrm{prefix}})\) plus a fixed initial cost. The summable group tail and the converging finite-group gaps now imply finite-prefix logarithmic approximation on that fiber.

In the divergent case, count the number of events \(A_{e,b}\) that occur for \(e\in F\). Its mean is \(S_F\), and (2) above bounds its variance by \(S_F\) plus the left side of (3). Thus its probability of being zero tends to zero. The full unactivated union on the fiber has conditional Haar measure one. Finite active prefixes already have the densities of their periodic versions, so exhaustion from below gives logarithmic density one **relative to the fiber** without a late upper estimate. Summing over the finitely many fibers gives the theorem.

**Finite-core corollary.** Suppose that for any different representatives \(e,f\), any rule moduli \(q,s\) in their respective groups, and any \(p\nmid M\),
\[
p\mid q,\quad p\mid s \quad\Longrightarrow\quad p\nmid e-f .
\tag{4}
\]
Then all factors in (2) are one, so each fiber automatically falls under one of the two cases. All the relevant density conclusions hold, with no summability hypothesis and no private-prime assumption outside \(M\).

## 3. A mixed-fiber example beyond a pairwise coprime subfamily

Take \(M=2\). Form disjoint finite blocks of odd primes \(P_j=P'_j\cup P''_j\), all primes of block \(j\) exceeding \(4j+2\). Choose \(P'_j\) so it contains two disjoint subsets each with reciprocal sum at least \(1/3\), and take \(P''_j\) nonempty. This is possible successively by divergence of the reciprocal prime sum. For every unordered pair \(p,r\) in a block take the rule of modulus \(2pr\). Give it representative \(4j\) when both primes are in \(P'_j\), and \(4j+2\) otherwise. These are nonnegative canonical representatives.

The moduli are distinct, and two labels that share an odd prime are either in the same anchor group or have representatives differing by two. Condition (4) applies. The odd fiber sees no rules. On the even fiber, each group \(4j\) has a uniform positive footprint: it suffices that one prime from each of the two disjoint reciprocal-sum subsets divides \(n-4j\). Consequently the even fiber is filled in logarithmic density, and the union has logarithmic density \(1/2\). On that fiber no subfamily whose odd supports are pairwise disjoint can certify full density: its Haar union is at most
\[
\sum_{\{p,r\}\ \mathrm{selected}}\frac1{pr}
\le \frac12\sum_{\substack{p\ge3\\p\ {\rm prime}}}p^{-2}<1/4 .
\]
Thus shared-prime arithmetic is genuinely used by this criterion, even though the proof resolves it by negative rather than positive correlation.

The limitation is explicit: in the general problem the factors \(\kappa_b(e,f)\) can accumulate, and no bound of the kind (3) has been shown for arbitrary residue labels. Also the finite-core corollary requires bounded depths at its finitely many core primes.
