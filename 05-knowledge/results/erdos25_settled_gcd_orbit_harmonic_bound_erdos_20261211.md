# Erdős #25: a settled prefix changes the charge to a relative gcd-orbit width

**Proved restricted logarithmic-density theorem.** A new coherent stage need not have small Haar width. Once earlier stages have settled, charge only the part of the new stage outside the old union, after completing the old survivor's multiplicative unit orbits. For globally coherent phases, there is no orbit-completion loss. This permits nonsummable stage widths, genuinely noninteger profinite phases, and even upper natural density one at smaller logarithmic density. The unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

This is a deterministic relative variant of the [separated-bundle argument](erdos25_separated_bundle_entropy_barrier_erdos_20261211.md). Unlike the [periodic-envelope startup test](erdos25_logarithmic_periodic_envelope_startup_erdos_20261211.md), it need not sum full stage widths. Unlike the [signed-center block criterion](https://erdosproblems.ai/wiki/research/erdos_25/branch_separated_centers), it does not bound the multiplicity of integer centers on prime branches. Its price is that the unsettled stage have an integer recentering of controlled height and that the old union have settled.

## 1. A finite-window relative multiples estimate

Let \(M(D)\) be the union of multiples of any set \(D\) of positive integers, interpreted in the integers or in \(\widehat{\mathbb Z}\). Let \(R\) be periodic of period \(Q\). Its *unit saturation* \(R^\times\) is the union of the orbits \(\{x:\gcd(x,Q)=d\}\) that meet \(R\) modulo \(Q\). These are exactly the orbits of multiplication by units modulo \(Q\). Put
\[
\Lambda(Q)=\sum_{p\mid Q}\frac{\log p}{p-1}.
\]
For every \(Y\ge2\),
\[
\sum_{\substack{1\le n\le Y\\n\in M(D)\cap R}}\frac1n
\le
e(1+\log Y)\exp\!\left(\frac{\Lambda(Q)}{\log Y}\right)
\,\mu\big(M(D)\cap R^\times\big). \tag{1}
\]
For \(Q=1\) this is just an elementary nonsharp constant-factor multiples estimate. The useful feature is the same constant on an old gcd-invariant survivor, even with an arbitrarily large period as long as its log is small compared to the horizon.

To prove (1), let \(N\) have distribution \(n^{-s}/\zeta(s)\), \(s>1\). By the Euler product its prime valuations are independent with tails \(\Pr(v_p(N)\ge k)=p^{-sk}\). Haar valuations instead have tails \(p^{-k}\). Fix one gcd type \(d\mid Q\). Write \(e=v_p(Q)\) and \(k=v_p(d)\). At a coordinate with \(k<e\), the type imposes the exact valuation \(k\); its probability under parameter \(s\) divided by that under Haar is
\[
p^{-(s-1)k}\frac{1-p^{-s}}{1-p^{-1}}
 \le \exp\left((s-1)\frac{\log p}{p-1}\right).
\]
At a coordinate with \(k=e\), the type imposes a lower bound with marginal probability ratio at most one. Conditional on that bound, the excess valuation has the original geometric tail (memorylessness) and is stochastically dominated by Haar excess. At primes outside \(Q\), unconditioned stochastic domination also holds. The event \(M(D)\) is increasing in all valuations, so, conditional on this type, its \(s\)-probability is at most its Haar probability. Couple the geometric coordinates by common uniforms, or exhaust finite sets of moduli to avoid any infinite-dimensional issue. Multiplying the type probabilities and summing over the disjoint types in \(R^\times\) proves a Dirichlet bound with multiplier \(\exp((s-1)\Lambda(Q))\). Set \(s=1+1/\log Y\); for \(n\le Y\), \(1/n\le e n^{-s}\), and \(\zeta(s)\le 1+1/(s-1)\). This proves (1).

The orbit completion deliberately forgets the angular part of a residue. Since \(M(D)\) is invariant under profinite units, one may upper bound the Haar term in (1) by \(\kappa\,\mu(M(D)\cap R)\), where \(\kappa\) is the largest ratio of the size of a met orbit modulo \(Q\) to the number of residues of \(R\) on that orbit. Every unit orbit has equal Haar mass per residue and equal multiples density within each such residue. This is a real loss: with \(Q\) prime, \(R=\{1\bmod Q\}\), and \(D=\{1\}\), the saturation expands the Haar width from \(1/Q\) to \((Q-1)/Q\).

## 2. Relative density under separated activation

Partition the distinct moduli into finite stages \(D_j\), all of whose moduli are at least \(H_j\), with \(H_j\) strictly increasing to infinity. Let \(Q_{j-1}\) be the lcm of all prior moduli. In stage \(j\) use the residue \(b_j\bmod m\) for every \(m\in D_j\), for one integer \(b_j\), which may vary without bound. Assume
\[
\log Q_{j-1}=o(\log H_j),\qquad
\log^+(|b_j|/H_j)=o(\log H_j).
\]
Here the positive log is defined to be zero at \(b_j=0\). Let \(S_{<j}\) be the full periodic survivor of stages before \(j\), and set
\[
R_j=S_{<j}-b_j,\qquad
w_j=\mu\big(M(D_j)\cap R_j^\times\big),
\]
using period \(Q_{j-1}\) for the saturation. If \(w_j\to0\), the full activated union has logarithmic density equal to its full unactivated Haar mass \(\beta\). Neither \(w_j\) nor the full stage widths are required to be summable.

For \(H_j\le X<H_{j+1}\), the union of the earlier stages has harmonic density \(\beta_{<j}+o(1)\) at this cutoff, uniformly in the phases: all its activation exceptions lie below \(Q_{j-1}\), and period-\(Q_{j-1}\) harmonic discrepancy above that point is \(O(1)\) by partial summation of the counting error \(O(Q_{j-1})\). This costs \(O(1+\log Q_{j-1})\) before normalization. Eventually \(H_j>Q_{j-1}\), so every new hit starts after the old activation exceptions.

Charge the startup \(H_j\le n\le 2|b_j|+1\) by the sum of all reciprocal weights there, \(O(1+\log^+(|b_j|/H_j))=o(\log X)\). This also handles the singular point \(n=b_j\) when it exists. Beyond startup, \(x=n-b_j\) is positive, \(x\le 3X/2\), and \(1/n\le(3/2)/x\). An additional kill is in \(M(D_j)\cap R_j\) in the \(x\)-coordinate, since it is a multiple of an active modulus and not covered earlier. Dropping activation after this transport only enlarges the set. Apply (1) with \(Y=\lceil3X/2\rceil\); \(\Lambda(Q)\le\log Q\) gives uniform normalized cost \(O(w_j)\). Meanwhile \(\beta_{<j}\uparrow\beta\). This proves the claim.

In particular, suppose every \(b_j\) **also matches all earlier residues**. The profile is then a single coherent profinite point with stage representatives \(b_j\). In the \(x\)-coordinate \(S_{<j}\) is the complement of an ordinary multiples union, so it is already a union of gcd types. Thus \(w_j=\beta_{\le j}-\beta_{<j}\to0\) automatically. This conclusion needs no small-width assumption. For an incoherent profile a sufficient replacement is \(\kappa_j(\beta_{\le j}-\beta_{<j})\to0\), but \(w_j\) is the more precise quantity.

## 3. A primitive nonsummable-width example with upper natural density one

Fix \(0<\varepsilon<1/4\). The [fixed-ratio coherent-block estimate](erdos25_sparse_coherent_blocks_uniform_log_baire_spikes_erdos_20261210.md) implies the Haar width of all multiples of \([H,CH)\) tends to zero with \(H\) for each fixed \(C>1\). Take integers \(C_j\to\infty\) and positive \(\varepsilon_j\) with \(\sum_j\varepsilon_j<\varepsilon\). Set \(b_1=0\) and \(b_j=b_{j-1}+Q_{j-1}\) for \(j\ge2\). Choose \(H_j\) so large that \(Q_{j-1}+b_j=o(H_j)\) along the construction, \(H_j\) exceeds all earlier moduli, and the multiples union of \([H_j,C_jH_j)\) has width at most \(\varepsilon_j\).

* In the odd branch of stage \(j\), take the divisibility-minimal odd integers of \([H_j,C_jH_j)\) after removing all multiples of earlier odd-stage moduli. These are pairwise incomparable and are not multiples of earlier rules.
* In the even branch, take \(2p\) for a finite fresh prime pool with \(p>C_jH_j\) and \(\sum_p1/p\ge1\). Such a pool exists by divergence of the reciprocal prime sum. These moduli do not meet or divide the odd branch except at 1, which is absent.

Choose each later \(H_j\) beyond the completed earlier pool. The resulting family is primitive: no later modulus can divide any earlier, none is divisible by an earlier one by the deletion rule or the private-prime construction, and within a stage the odd and even tests above suffice. Each stage has Haar width at least \((1-e^{-1})/2\) from its even branch, and the reciprocal sum of original moduli also diverges. All \(b_j\) are even, and they match earlier residues by construction. The common profinite phase is not an integer: the increasing representatives \(b_j\) satisfy both \(b_j\to\infty\) and \(Q_j-b_j\to\infty\), while \(0\le b_j<Q_j\) by the choice of \(H_j\). No fixed signed integer has those representatives modulo all \(Q_j\).

The total Haar coverage \(\beta\) is between \(1/2\) and \(1/2+\varepsilon\): the even pools exhaust the even sector in Haar measure because their disjoint prime reciprocal sum diverges, and the odd widths have summable upper bounds. The theorem gives logarithmic density \(\beta\).

For every odd \(q\in[H_j,C_jH_j)\), \(q\) is either divisible by an old odd modulus or by a retained divisibility-minimal current modulus. The integer \(b_j+q\) is therefore an activated hit, by common coherence and nonnegativity of \(b_j\). The earlier even pools cover a fraction \(1/2-o(1)\) of all integers up to \(b_j+C_jH_j\), entirely in the even sector: their prefix width tends to \(1/2\), their period is \(Q_{j-1}\), and their activation exceptions are below that period. These even hits are disjoint from the exhibited odd hits. Since \(b_j=o(H_j)\) and \(C_j\to\infty\), the upper natural density is one. Just before \(H_j\), only the earlier stages can have hit and their natural count is their prefix Haar mass plus \(o(1)\), since \(Q_{j-1}=o(H_j)\). Finite-prefix lower bounds give lower natural density \(\beta\). This separates the two density questions on actual primitive moduli with nonsummable widths on the indicated stages; it does not rule out useful alternative regroupings.

**Next obligation.** Replace the harsh unit saturation by a controlled angular loss for incoherent profiles, or show how to find low-height representatives even when one cannot match all old residues. In the coherent case, the remaining obstruction is the height of the moving representative relative to the activation scale, not the total width of the new stage.
