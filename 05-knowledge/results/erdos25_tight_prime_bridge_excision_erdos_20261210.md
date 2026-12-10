# Erdős #25: excising tight bridge coordinates

**Restricted theorem.** Compatible pairs may share primes in a common residual pool **and** on a separate bridge set, with no bound on the bridge depths, number of bridges in a rule, or bridge gcd. If the bridge projections are tight in the sense below, the activated union has natural density equal to its finite-prefix Haar limit. The hypothesis is weaker than forcing all bridge-linked pools to merge and satisfy the averaged-width bound. The unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

## A divisor-carrier criterion

Write \(C_i=\{x:x\equiv a_i\bmod n_i\}\), activated on the positive integers at \(x\ge n_i\). Choose a set \(S\) of bridge primes and write \(n_i=g_iq_i\), where \(g_i\) is the full \(S\)-part and no prime of \(S\) divides \(q_i\). On primes outside \(S\), use the marks and disjoint pools of the [averaged local width theorem](erdos25_integrable_crossing_width_erdos_20261210.md). Assume its uniform sum of marked average widths, but require its pair hypothesis only for the **residual gcd**: if the original pair is compatible and \(\gcd(q_i,q_j)>1\), all factors of that gcd are in one residual pool marked by both.

Given \(\epsilon>0\), suppose there exists a finite \(S\)-smooth modulus \(Q\) and a countable list of carrier cylinders \(D_j=c_j\bmod d_j\) with \(\sum_j1/d_j<\epsilon\), such that every rule with \(g_i\nmid Q\) has a witness \(j\) with \(d_j\mid n_i\) and \(C_i\subset D_j\). The carrier moduli need not be supported on \(S\).

Then the required density exists. In fact the upper excess over Haar is bounded by the infimum of the carrier costs \(\sum_j1/d_j\) over admissible finite \(Q\) and lists, so only a finite carrier cost is needed for the corresponding error inequality.

### Proof

A deleted rule hits \(D_j\) only at \(x\ge n_i\ge d_j\). Each such positive hit in \(D_j\) uses one of the slots \(c_j+td_j\) with \(0\le c_j<d_j\) and \(t\ge1\). At every cutoff \(X\) there are at most \(X/d_j\) such slots. In particular deleting the rules with \(g_i\nmid Q\) costs at most \(\sum_j1/d_j\), both in normalized counting at every cutoff and in Haar mass. Merely knowing that their full Haar footprint is small would not give this counting estimate without a divisor witness.

For the kept rules, work in each of the finitely many charts \(x=b+Qt\), with \(0\le b<Q\). Ignore \(t=0\), a finite change. A rule either has no hits in the chart, or \(b\equiv a_i\bmod g_i\) and the chart rule has modulus \(q_i\) and residue \(Q^{-1}(a_i-b)\bmod q_i\). The inverse exists since \(q_i\) is prime to \(Q\). If two chart rules are compatible, their original bridge conditions are compatible (they both contain \(b\)), and their residual conditions are compatible by the invertible affine change. The same affine change on each residual pool takes Haar to Haar and preserves inclusion and pointwise width; taking a subfamily can only reduce the tested widths.

A chart rule activates as soon as \(b+Qt\ge g_iq_i\). For \(t\ge1\) this implies \(q_i\le (Q+b)t<2Qt\). This lower bound on the clock is sufficient for the **density** part of the averaged-width theorem. Here is the clock check: at any cutoff \(T\), a projected cylinder with modulus \(d\mid q_i\) has no active contribution unless \(d\le 2QT\), and then its count is at most \(T/d+1\le(1+2Q)T/d\). This is used whenever the proof discards a family by its summable reciprocal moduli or discards any summable list of stopping cylinders by their masses, including the maximal rejected cylinders. Thus one just shrinks those tails by the fixed factor \(1+2Q\). The load, variance and conditional coverage arguments are Haar statements and do not use activation. A finite witness family is periodic after its last activation, regardless of this factor. This proves the needed extension of the density argument; it does not assert a uniform-in-\(Q\) cutoff bound in the charts. Repeated \(q_i\) cause no problem: their multiplicity is at most the number of divisors of \(Q\) by distinctness of the original moduli, and no step of the density argument requires distinct reduced moduli. A chart containing a rule of modulus one is eventually filled.

The kept union therefore has density equal to its Haar mass \(\beta_Q\): average the finitely many chart densities, which also disintegrate Haar over the residues mod \(Q\). Every finite prefix of the original family has its periodic density, giving lower density at least the full Haar union mass \(\beta\). The upper density is at most \(\beta_Q+\sum_j1/d_j\le \beta+\sum_j1/d_j\). This proves the claim.

## Testing the bridge hypothesis one prime at a time

For \(p\in S\), let
\[
u_p(e)=\mu_p\left(\bigcup_{i:\,v_p(n_i)>e}
  \{x_p:x_p\equiv a_i\bmod p^{v_p(n_i)}\}\right).
\]
If \(u_p(e)\to0\) for each \(p\in S\) and \(\sum_{p\in S}u_p(0)<\infty\) after omitting finitely many primes, the carrier hypothesis holds. First choose a finite set \(F\subseteq S\) so that the cost \(\sum_{p\notin F}u_p(0)\) is small, then choose finite depths \(e_p\) on \(F\) so that \(\sum_{p\in F}u_p(e_p)\) is small. Use \(Q=\prod_{p\in F}p^{e_p}\). At each prime the maximal cylinders in the relevant defining union are disjoint and cover it: a given cylinder has only finitely many bigger \(p\)-adic ancestors. Their mass sum is exactly \(u_p(e_p)\), with \(e_p=0\) off \(F\). Any violated prime depth supplies a carrier whose modulus divides the original rule modulus. This condition has no restriction on how often different bridge primes occur together.

## Why merging the bridge and all its neighbors does not suffice

Take \(S=\{2\}\). In block \(j\ge1\), for each odd prime \(r\le Y_j\), use the following two distinct, crossing rules:
\[
\begin{array}{c|cc}
\text{modulus}&2\text{-part residue}&r\text{-part residue}\\ \hline
2^{j+1}r^2&2^j&0\\
2^{j+2}r&2^j&0 .
\end{array}
\]
All original moduli are distinct. Different blocks have disjoint bridge roots \(v_2(x)=j\), and \(u_2(e)\to0\) geometrically. The residual singleton-mark pools \(\{r\}\) have width one. The reciprocal sum can diverge: choose \(Y_j\) to make \(\sum_{3\le r\le Y_j}1/r\ge 2^{j+2}\).

In the earlier theorem, the compatible pair at each \(j,r\) would force \(2\) and \(r\) into the same pool. Thus every participating prime belongs to a single pool. In block \(j\), the projections of the second rules for different \(r\) are incomparable; conditional on any one such marked cylinder \(B_r\), the average local width is at least \(1+\sum_{r'\ne r,\,3\le r'\le Y_j}1/r'\), since the common \(2\)-part is fixed and the odd-prime tests are independent. This tends to infinity, so the original single-pool hypothesis cannot be rescued by merging. The block has many simultaneous pool contacts, not just a large exact gcd. For this example the Haar density can also be read off directly as \(\sum_{j\ge1}2^{-j-2}\left[2-\prod_{3\le r\le Y_j}(1-1/r)-\prod_{3\le r\le Y_j}(1-1/r^2)\right]\); the two equal-measure halves of the bridge root use the \(r\) and \(r^2\) rules respectively.

## A thick bridge paid for on another coordinate

The prime-by-prime test is not necessary. Choose distinct odd primes \(s_j\) with \(\sum_j1/s_j<\infty\). For every \(j\ge1\) and every residue \(a\bmod 2^j\), use rules of modulus \(2^j s_j t\) with residues \(a\) on \(2^j\), \(0\) on \(s_j\), and \(0\) on \(t\); each \(t\) is an odd private prime not among the \(s_j\). The only possible residual overlaps between distinct rules come from the same \(s_j\), so the marked residual pools \(\{s_j\}\) have width one. For \(Q=2^E\), the discarded rules have carriers \(x\equiv0\bmod s_j\), \(j>E\), of vanishing total cost. Yet \(u_2(e)=1\) for every \(e\) because every residue at depth \(j>e\) occurs. The batch of private primes can be finite at every \((j,a)\) while making the total reciprocal-rule sum divergent: choose the batches successively using divergence of the prime reciprocal sum, avoiding the selected markers and the finitely many earlier private primes.

**Next gap.** A thick bridge with no small divisor carrier on any coordinate cannot be discarded this way. A next test is to retain thick bridge cylinders but reduce **conditional** residual-pool correlations on their fibers, so that witnesses need not freeze the entire bridge to a finite modulus.
