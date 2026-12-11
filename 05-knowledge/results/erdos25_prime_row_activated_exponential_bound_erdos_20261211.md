# Erdős #25: Exponential integer bounds for prime-row packets

**PROVED, restricted natural-density theorem.** The sparse prime-matching boards defeat both [absolute](erdos25_divisor_face_defect_stars_erdos_20261211.md) and [guarded](erdos25_periodic_guard_relative_defect_price_erdos_20261211.md) defect-star cover prices. Nevertheless, a direct activated count controls those boards, including many translated versions. This is not a general solution to [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## Statement

A bank is a block of residue rules \(C_m=[a_m]_m\), activated at arbitrary finite \(T_m\ge m\). Specify \(n\) pairwise disjoint groups of primes \(\mathcal P_i\), and for each prime \(p\) in these groups specify an allowed set \(R_p\subseteq\mathbb Z/p\mathbb Z\). Say integer \(x\) hits a group if \(x\bmod p\in R_p\) for some \(p\) in it. Assume:

1. For every rule and every group \(i\), at least one \(p\in\mathcal P_i\) divides \(m\) and \(a_m\bmod p\in R_p\). The prime can depend on the rule and group. The rules can impose additional primes, powers, or marks.
2. Under uniform independent prime coordinates every group has miss probability at least \(\delta>0\):
\[
 \prod_{p\in\mathcal P_i}\left(1-\frac{|R_p|}{p}\right)\ge\delta .
\]

Then for all real \(X\ge1\), there are constants \(C_\delta,c_\delta>0\), uniform over the prime sets, labels, moduli, and activations, such that the total number of activated hits from this bank through \(X\) is at most
\[
 C_\delta X e^{-c_\delta n}.
\]
Groups need not have the same size and may be infinite; the proof counts only primes below a cutoff set by \(X\).

Consequently, for a union of finite banks with respective group counts \(n_j\), a common \(\delta\), and \(\sum_j e^{-c_\delta n_j}<\infty\), the activated union has natural and logarithmic density equal to its unactivated Haar width. No disjointness across *different* banks is needed. The same conclusion holds if individual banks are infinite but already finitely approximable in upper natural density.

## 1. Activation forces small-prime coverage in most groups

Assume \(0<\delta<1\) (the endpoint \(\delta=1\) precludes any nonempty bank with \(n>0\)). Fix \(\epsilon=\delta/16\) and put \(Y=X^{1/(\epsilon n)}\). If \(x\le X\) is a hit of one activated rule, choose one witnessing prime from each group in that rule. These \(n\) primes are distinct and their product divides \(m\le X\). Fewer than \(\epsilon n\) of them can exceed \(Y\), since the product of \(\epsilon n\) primes strictly above \(Y\) would exceed \(X\). Thus \(x\) hits at least \((1-\epsilon)n\) groups using primes \(\le Y\). A bank cannot hit at all before \(X\ge(n+1)!\), since the product of \(n\) distinct primes is at least that large. This uses the checked **rule modulus**, not the factorization of \(x\), so moving residue marks do not invalidate it.

For any \(k\le n/2\), a uniformly random \(k\)-subset of groups is entirely among the small-prime hits of such an \(x\) with probability at least \((1-2\epsilon)^k\). Indeed at each draw from the remaining groups at most \(\epsilon n\) are bad and at least \(n-k+1\) eligible for sampling.

## 2. Count a sampled group set by a nonnegative truncated sieve

Write \(a_p=|R_p|/p\). Each group has \(\sum_p a_p\le-\log\delta=:L_0\), since \(-\log(1-a_p)\ge a_p\). Choose a fixed odd \(D\) depending only on \(\delta\) so that \(L_0^{D+1}/(D+1)!\le\delta/2\). With \(z_p(x)=\mathbf1_{x\bmod p\in R_p}\), let \(P_i(x)\) be the sum of the first \(D\) (nonconstant) inclusion–exclusion layers for the OR of \(z_p(x)\), \(p\in\mathcal P_i,\ p\le Y\).

By Bonferroni \(P_i\) is pointwise at least that OR and nonnegative. Its Haar expectation is at most \(1-\delta+\delta/2=1-\delta/2\), because the next layer has expectation at most \(L_0^{D+1}/(D+1)!\). Disjoint groups use independent prime coordinates. Thus for any \(k\)-subset the product of the \(P_i\)'s dominates the small-prime events and has Haar mean at most \((1-\delta/2)^k\).

There are at most \((D+1)^kY^{Dk}\) monomials in that product counted with multiplicity, each containing at most \(Dk\) distinct primes. A monomial specifies a union of at most \(Y^{Dk}\) residues modulo the product of those primes, so its empirical mean through \(X\) differs from its Haar mean by at most \(Y^{Dk}/\lfloor X\rfloor\), when normalizing by \(\lfloor X\rfloor\). Equivalently one can take integer \(X\) throughout and divide by \(X\). Use absolute errors for the signed expansion. The empirical probability that these \(k\) groups all hit via small primes is therefore at most
\[
 (1-\delta/2)^k+(D+1)^kY^{2Dk}/X .
\]

Now take \(k=\lfloor\epsilon n/(8D)\rfloor\), so \(Y^{2Dk}\le X^{1/4}\). If any bank hit occurs, averaging over the sampled subsets and using the implication in section 1 bounds the hit fraction by
\[
 \left(\frac{1-\delta/2}{1-2\epsilon}\right)^k
 +\left(\frac{D+1}{1-2\epsilon}\right)^k X^{-3/4}.
\]
The first ratio is strictly below one; the second term is exponentially small in \(n\) by \(X\ge(n+1)!\) and \(k\le n\). Absorb small \(n\), including \(k=0\), into \(C_\delta\). This proves the uniform bound. Real cutoffs follow from integer cutoffs by flooring. For the density conclusion, sum the uniform tail estimates over banks, use finite actual-rule approximation in the finitely many remaining banks, and exhaust; finite periodic rules have limiting density equal to their Haar width regardless of finite delays.

## 3. Application: the matching-board counterexamples to cover prices

In each \(n\times n\) prime board, a group is all primes in one horizontal row of cells. A perfect matching picks exactly one cell in every row, so each matching rule has exactly the witnesses required above. The sum of prime reciprocals in each row is at most 4. For a centered board, assign the singleton \(\{0\}\) at every prime. More generally allow each prime at most \(h\) marks across all the rules in its bank, for any fixed \(h\). For boards with primes \(>2h\), each \(a_p\le1/2\) and \(\sum a_p\le4h\), so the row miss probability is at least \(e^{-8h}\) by \(\log(1-u)\ge-2u\) on \([0,1/2]\). The theorem supplies a uniform exponential estimate for actual integers, not just an independent-prime Haar estimate. Any strictly increasing sequence of positive integer board sizes makes these losses summable, since its \(j\)-th size is at least \(j\). This gives full natural-density agreement for those explicit unguarded families and their bounded-mark analogues. For preassigned sizes without summability of the bound, no global conclusion is asserted.

The exact maximal-price proof for the centered boards persists at these sizes, including after arbitrary finite guards. Thus the direct count succeeds even where the face-cover criterion provably cannot. The mechanism is an activated product budget plus a sampled product of positive truncated sieves, not a new small-cost divisor cover. General congruence banks need not have many disjoint groups with a common miss-probability floor.

## Exact checks of the discrete inequalities

The odd Bonferroni majorant was checked on all success counts 0–128 at odd depths 1–15 (1,032 integer checks). The random-subset lower bound was checked by integer cross multiplication of binomial coefficients for all 2≤n≤120, 1≤i≤⌊n/4⌋ missing groups, and 1≤k≤⌊n/2⌋ (71,110 cases). The theorem uses the uniform symbolic arguments above, not these finite ranges.

## 4. Bounded sharing: the prime groups may overlap

The same conclusion holds with constants depending only on \(\delta,s\) if each prime may belong to at most a fixed \(s\) groups. One may even use different allowed residue sets for a prime in different groups, subject to the same miss-probability floor in each group. This makes the disjoint row geometry unnecessary; only bounded reuse matters.

For the product budget, an activated rule picks at least \(\lceil n/s\rceil\) distinct prime witnesses, so it cannot hit before \(X\ge(\lceil n/s\rceil+1)!\). Take \(\epsilon=\delta/(16s)\) and \(Y=X^{s/(\epsilon n)}\). The witness product can include fewer than \(\epsilon n/s\) distinct primes above \(Y\), each serving at most \(s\) groups. Therefore at most \(\epsilon n\) groups may fail to have a small-prime hit, and the same sample factor \((1-2\epsilon)^k\) holds.

To account for dependent groups use the product-coordinate Hölder inequality \(\mathbb E\prod_i P_i\le\prod_i(\mathbb E P_i^s)^{1/s}\). Its short proof here is to integrate one prime coordinate at a time: at most \(s\) functions depend on that prime. Apply Hölder with exponent \(s\) to each dependent function (add factors one if needed), replacing it by its conditional \(s\)-norm, then induct over the remaining coordinates. The occurrences per other prime do not increase.

The truncation depth can be chosen so that \(\mathbb E P_i^s\le1-\delta/2\) for every group. If \(t\) primes are hit, the odd Bonferroni polynomial equals \(1+\binom{t-1}{D}\) for \(t>0\), and zero for \(t=0\). Consequently
\[
 0\le P_i^s-\mathbf1_{\{t>0\}}\le 2^{s(t+1)}\mathbf1_{\{t>D\}}.
\]
The excess expectation is at most \(2^{s-D}\mathbb E 2^{(s+1)t}\le 2^{s-D}\exp(L_0(2^{s+1}-1))\) by the independent prime-coordinate moment generating function within this group. Pick fixed odd \(D\) so this is at most \(\delta/2\). In the product polynomial an overlapping prime's marks simply intersect; each monomial still uses at most \(Dk\) distinct primes and specifies at most \(Y^{Dk}\) CRT residues. Take \(k=\lfloor\epsilon n/(8Ds)\rfloor\) to retain the \(X^{-3/4}\) discrepancy term. The Haar term is \((1-\delta/2)^{k/s}\), and division by \((1-2\epsilon)^k\) still leaves exponential decay: \((1-\delta/2)^{1/s}\le1-\delta/(2s)<1-2\epsilon\). The factorial lower bound on \(X\) handles the discrepancy term as before.
