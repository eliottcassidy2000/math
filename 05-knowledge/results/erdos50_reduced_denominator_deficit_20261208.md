# Erdős #50: reduced-denominator marks and the rational small-prime deficit

**PROVED conditional obstruction. OPEN:** positive finite slopes at rational non-anchors and the full local law. Based at main 8240f050dbe2aa3162cbb8c06b050f8e84015ab3. This builds on the [Farey budget](erdos50_farey_prime_budget_20261207/FAREY-BUDGET.md), [prime-star tangents](pollock_erdos50_20261207/PRIME-STAR-TANGENTS.md), [nested prefix](erdos50_nested_small_prime_budget_20261208.md), [Vitali deletion](erdos50_vitali_event_preserving_deletion_20261208.md), and [signed landing kernel](erdos50_lemniscate_node_two_sided_prime_mass_20261208.md). It sharpens the earlier 0.720131 lower bound at exponent 0.7 to 0.739672 and gives a distributional, not only mean, obstruction.

## 1. Which marks survive reduction?

Set \(Y=1/h\), \(u_p=-\log(1-1/p)\); independently select \(p\le Y\) with probability \(1/p\). Let \(D\) be the squarefree product of selections, \(s_D=\sum_{p\mid D}u_p\), and \(q(D)\) the reduced denominator of \(\varphi(D)/D\). The weight of \(D\) is the common normalization times \(1/\varphi(D)\). Fix \(r=A/B\) in lowest terms in \((0,1)\) that is not a finite ratio, and \(t=-\log r\). Fix a bounded interval \(I\) of positive length and let \(\mathcal L_h=\{s_D\in t+hI\}\).

Assume the full log CDF has derivative \(0<\lambda<\infty\) at \(t\). The mass of \(\mathcal L_h\) is \((\lambda |I|+o(1))h\). We use the inherited power-band law on the truncated head; it follows either directly from the marked proof or by its Lipschitz tail comparison, since the marked head measure is dominated by the unmarked one. Boundary strips are harmless by the finite tangent. For \(30/43<\alpha<1\) the selected exponents \(\log p/\log Y\) in \((\alpha,1]\) therefore converge on \(\mathcal L_h\) to the Poisson process of intensity \(dv/v\).

On the selected primes draw an arrow \(p\to \ell\) iff \(\ell\equiv1\bmod p\). It is an acyclic relation, **not** a tournament. The sinks are precisely the primes of the reduced denominator: \(D\) is squarefree and \(p\mid\varphi(D)\) iff \(p\mid(\ell-1)\) for some other selected \(\ell\). Forgetting the arrows loses the cancellation mask. For instance \(\{3,7\}\) gives \(4/7\), whereas the prime 3 survives in \(\{3,5\}\).

**Large cancellation costs \(o(h)\).** Put \(P=Y^\alpha\). For a fixed pair \(P<p<\ell\le Y\) with \(\ell\equiv1\bmod p\), delete the two bits. The shifted window is inside the radius-\(O(P^{-1})\) neighborhood of \(t\), uniformly in the pair. The remaining law has centered mass \(O(P^{-1})\) there: the original truncated law dominates the no-pair-selected law times \((1-1/p)(1-1/\ell)\), and the truncated centered bound is \(O(R+h)\) at radius \(R\), by reinstating the real tail with positive probability of length at most \(h\). The landing mass with the pair selected is therefore \(O(P^{-1}/(p\ell))\). Summing even over integer sites \(\ell=1+jp\) gives
\[
 \Pr(\mathcal L_h,\ \exists p>P\text{ selected but canceled})
 \ll_I P^{-1}\sum_{p>P}p^{-2}(1+\log Y)
 \ll_I P^{-2}\log Y=o(h)
\]
for every \(\alpha>1/2\). The deletion works with an imposed unchanged prefix event below \(P\) as well. This is different from excluding comparable pairs: the offending primes can be arbitrarily far apart in size. Hence the Poisson process in the known band is also the process of **surviving denominator primes**. It says nothing by itself about the law below \(P\).

## 2. The precise deficit law inherited by the small primes

Write \(S_h=\sum_{p\le Y^\alpha,\ p\mid q(D)}\log p/\log Y\), and let \(Z_h\) be the complementary sum. Distinct rationals give \(|\varphi(D)/D-r|\ge1/(Bq(D))\), while \(\mathcal L_h\) gives an upper bound \(O_{r,I}(h)\). Thus on every landing
\[
 S_h\ \ge\ (1-Z_h)_+-O_{r,I}(1/\log Y).
\]
The center \(r=3/4\) qualifies: if an odd prime occurs, the largest selected prime survives in the denominator, and the kernels using no odd prime only give \(1\) or \(1/2\).

Let \(Z_\alpha\) be the sum of the exponent marks in the limiting Poisson process. Since \(\alpha>30/43>1/2\), at most one mark can contribute to \((1-Z_\alpha)_+>0\). The lower comparison variable \(W_\alpha=(1-Z_\alpha)_+\) has mass \(\alpha\) at 1, density \(\alpha/(1-w)\) on \(0<w<1-\alpha\), and its remaining mass at 0. Indeed the no-mark probability is \(\alpha\) and the one-mark measure is \(\alpha\,dv/v\) on \((\alpha,1)\). The inequality therefore gives lower stochastic domination at continuity thresholds, and for each bounded continuous increasing test its expectation in the limit inferior is at least that of \(W_\alpha\). In particular the bounded test \(\min(S_h,1)\) gives the exact certificate
\[
 \liminf_{h\to0}\mathbb E[\min(S_h,1)\mid\mathcal L_h]
 \ \ge\ \alpha+\alpha\int_\alpha^1(1-v)\frac{dv}{v}
 =\alpha[\alpha+\log(1/\alpha)]>\alpha .
\]
At \(\alpha=0.7\) the right side is \(0.739672460757...\). Relative to the unconditional *raw* small-prime budget \(\sum_{p\le Y^\alpha}(\log p)/(p\log Y)=\alpha+o(1)\), this is a gap of \(0.039672460757...\); cancellation can only decrease the unconditional budget. The cutoff, distance, and weights all matter. Comparing these conditional and unconditional means is not a contradiction.

A sufficient next target is a **landing-conditioned upper bound** at even one non-anchor, e.g. \(\limsup_n \mathbb E[\min(S_{h_n},1)\mid\mathcal L_{h_n}]\le0.7\) along the inherited dyadic scales. Equivalently, write it before division as a signed finite-head sum with observable \(\min(S_h,1)-0.7\); a putative slope forces its limit inferior after division by \(h\) to be positive. For a numerical probe, use the rational ratio coordinate and attach the denominator mask to each head atom; it is not enough to group by \(\omega(D)\), by \(D\), or by approximate positions. The [finite-grid bracket](erdos50_persistent_finite_grid_failure_20261208.md) can test the base landing mass, but a larger cutoff changes denominator marks and must be explicitly controlled, not silently identified with the \(p\le Y\) labels.

**Hostile controls.** At a finite anchor the Farey difference can vanish, and this proof's budget no longer applies. Long lists of adjacent shells with an unconditional Euler-product mean do not establish the signed conditional bound. The repository's sparse-window comparison measures already show why a flat tangent, singularity, and support size alone cannot force the signed prime average.

## 3. Fixed-multiplier deletion below the square-root cutoff

**PROVED under centered linear growth.** Assume only that the full log law puts \(O_t(R)\) in its radius-\(R\) neighborhood of \(t\) as \(R\downarrow0\). Keep the \(p\le Y=h^{-1}\) head and a fixed bounded landing interval \(t+hI\). For \(2\le P\le Y\) and any fixed integer \(m\ge1\),
\[
 \Pr\big(\mathcal L_h,\ \exists\, P<p<q\le Y\text{ both selected with }p^m\mid q-1\big)
 \ll_{I,t,m} (1+\log Y)(P^{-m-2}+hP^{-m}).
\]
For \(m=1\) this improves the large cancellation bound in §1: it is \(o(h)\) for \(P=Y^\alpha\), \(\alpha>1/3\), or \(P/(Y\log Y)^{1/3}\to\infty\). More generally the same conclusion for depth \(m\) follows for powers \(\alpha>1/(m+2)\). No prime-pair asymptotic is needed.

**Proof.** Use [event-preserving two-bit deletion](erdos50_vitali_event_preserving_deletion_20261208.md) and the shift inversion from the [signed landing kernel](erdos50_lemniscate_node_two_sided_prime_mass_20261208.md), but freeze the congruence multiplier \(k\) in \(q=kp^m+1\), not the larger prime. On \(M<p\le2M\) exact deletion integrates against the *same* head measure with both bits absent, with odds \(1/((p-1)(q-1))\). Dropping their absence only increases the integral. A prefix restriction measurable below \(P\) can be left in place.

At any fixed residual position, the allowed \(p\)'s put
\[
 u(p)+u(kp^m+1)\in\text{an interval of length }O_I(h).
\]
Both terms decrease. The first alone gives derivative magnitude \(\gg M^{-2}\), so the preimage contains \(O_I(1+hM^2)\) integer candidates. Their individual odds are \(O(1/(kM^{m+1}))\). For the entire shell every contributing residual position is within \(O_I(1/M)\) of \(t\), since \(q>p\) and \(M\le Y\). The head centered bound \(O(R+h)\) follows by restoring the independent real tail, whose chance of displacement at most \(h\) is bounded below. Thus the shell and multiplier cost \(O_{I,t}((M^{-m-2}+hM^{-m})/k)\). Summing over \(1\le k\le Y/M^m\), then geometrically over the nonempty dyadic shells, proves the bound.

**Use and boundary.** Under a *positive* finite tangent the selected and reduced-denominator prime processes above \(Y^{1/3+\epsilon}\) agree with conditional probability \(1-o(1)\) under their literal coupling in the landing window. This does not prove a prime-mark law in the newly accessible range: the known Poisson result still needs \(\alpha>30/43\). In particular it does not settle the signed prime discrepancy, the conditional upper bound at \(3/4\), or #50. At \(m=1,\alpha=1/3\) the integer-count remainder in this proof does not give \(o(h)\).
