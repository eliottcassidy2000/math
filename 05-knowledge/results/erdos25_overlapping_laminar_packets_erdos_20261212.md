# Erdős #25: bounded laminar packet cost, not bounded gcd depth

**Proved, restricted.** The activated union has natural density equal to its profinite Haar union whenever the compatible overlaps are captured by laminar packets of bounded total price per row. Each packet can have infinitely many different gcd levels. Different packets can use the same primes, and an overlap may be captured by a proper divisor of its gcd at bounded relative loss. No private-factor independence is assumed. This extends the [disjoint-prime-pool theorem](erdos25_laminar_pool_capacity_erdos_20261210.md) and the [bounded-list low-fiber test](erdos25_conditional_fiber_fractional_energy_erdos_20261212.md); unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

## 1. Packet data and the bound

Rule \(i\) is the cylinder \(A_i=[a_i]_{m_i}\) and activates at a finite \(T_i\ge m_i\). Repeated moduli are allowed. For a packet \(\ell\), designate a subset of rows and give each member \(i\) one carrier
\[
   G_{i\ell}=[a_i]_{e_{i\ell}},\qquad e_{i\ell}\mid m_i.
\]
The packet's carriers are laminar as residue sets: disjoint or nested, with equality permitted. Give packet \(\ell\) a real price \(k_\ell\ge1\). Each row belongs to packets of total price at most \(B<\infty\). If two distinct rows are compatible and \(g=\gcd(m_i,m_j)>1\), require some common packet \(\ell\) with
\[
       g \le k_\ell\min(e_{i\ell},e_{j\ell}).
\]
Inside that packet the carriers intersect and are nested, so the smaller carrier modulus divides both row moduli. Exact capture is \(k_\ell=1\). The test is on actual compatible overlaps, not all pairs of moduli.

Write \(\delta=\mu(\bigcup_i A_i)\). Under these hypotheses the activated hit count up to any \(X\) is at most
\[
 X\min\left\{1,\frac{(1+2B)\delta}{1-\delta}\right\}
\]
for \(\delta<1\), with the trivial bound at \(\delta=1\). The density assertion uses the same bound on conditional fibers, with an asymptotic \(1/Q\) for a fiber modulo \(Q\), not a finite-cutoff \(1/Q\) discount.

## 2. The depth-free matrix estimate

For each row allow its own cylinder and every ancestor (including itself) of its selected carrier in each marked packet. These are genuine divisor gates for that row. Each list is finite: an ancestor modulus divides the carrier modulus, and its residue is determined by the row. The lists need not have a uniform length. Minimize the total price of a fractional gate cover, charging \(1/d\) per unit weight on a gate of modulus \(d\). For a finite subbank the dual maximizes \(Z=\sum_i z_i\), subject to \(z_i\ge0\) and total eligible mass at each gate of modulus \(d\) at most \(1/d\). In particular \(z_i\le1/m_i\).

Fix a feasible dual vector. For a packet put \(H_\ell=\sum_{i\in\ell}e_{i\ell}z_i1_{G_{i\ell}}\). A pair of its carriers contributes zero to the second moment if disjoint, and \(\min(e_{i\ell},e_{j\ell})z_i z_j\) when nested. Orient the charge toward the containing carrier (double-counting equal carriers is harmless). Every row \(j\) with \(G_{j\ell}\subseteq G_{i\ell}\) is eligible for \(G_{i\ell}\), even if its selected carrier is much deeper. Therefore
\[
 \mathbb E H_\ell^2
   \le 2\sum_{i\in\ell} e_{i\ell} z_i
                \sum_{j:G_{j\ell}\subseteq G_{i\ell}} z_j
   \le 2 \sum_{i\in\ell}z_i.
\]
This is the saving: the inner sum is a single ancestor capacity, not a sum over all realized depth tags.

Now \(W=\sum_i m_i z_i1_{A_i}\) has mean \(Z\). Its diagonal variance is at most \(\sum_i m_i z_i^2\le Z\). Distinct incompatible pairs have nonpositive covariance, coprime pairs have zero covariance, and the positive entry for a compatible pair is \(g-1\le g\). A marked packet thus charges that pair at most \(k_\ell\) times its projected second-moment term. Summing, with harmless extra positive terms,
\[
 \operatorname{Var}W\le Z+\sum_\ell k_\ell \mathbb EH_\ell^2
                      \le(1+2B)Z.
\]
Since \(W\) vanishes outside a set of measure \(\delta\), \((1-\delta)Z^2\le\delta\operatorname{Var}W\). This proves the stated upper bound on fractional cover price. For a countable bank take covers for successively larger prefixes, with all original eligible ancestor lists, clip weights at one and take a coordinatewise subsequence. Finite row lists preserve each covering inequality; Fatou preserves cost. Every actual row hit occurs at \(n\ge m_i\ge d\) for each eligible gate. Such delayed members of one residue modulo \(d\) number at most \(X/d\), so a fractional cover of price \(c\) bounds the hit count by \(cX\).

## 3. Conditioning and the density transfer

In a fixed fiber \(F=[r]_Q\), keep its compatible rows and write \(n=r+Qt\). Its quotient modulus is \(m_i/\gcd(m_i,Q)\); a carrier of modulus \(e\) becomes a carrier of modulus \(\phi_Q(e)=e/\gcd(e,Q)\). Laminarity survives restriction to \(F\). A compatible quotient pair was already compatible originally, and quotient gcd is \(\phi_Q(g)\). If \(h=\min(e_{i\ell},e_{j\ell})\), then \(h\mid g\) and
\[
    \frac{\phi_Q(g)}{\phi_Q(h)}
    =\frac gh\,\frac{\gcd(h,Q)}{\gcd(g,Q)}\le\frac gh.
\]
So neither packet load nor relative loss gets worse under conditioning.

For a quotient gate of modulus \(d\) use the original clock \(n\ge d\), not \(n\ge Qd\). It is one residue class modulo \(Qd\); its normalized count tends to \(1/(Qd)\) and is uniformly at most \(2/d\) once the threshold can apply. Summability of the fractional bill gives upper density in \(F\) at most \(Q^{-1}\min(1,c_F)\). For \(\delta_F=\mu(\bigcup_i A_i\mid F)\le1/2\), this is at most \(2(1+2B)\delta_F/Q\). On high fibers charge all of \(1/Q\). Along a nested cofinal sequence of \(Q\), the conditional Haar width converges in \(L^1\) to the indicator of the union (approximate by a finite union of cylinder rules). The average of the low widths tends to zero and the fraction of high fibers tends to the Haar union mass. This gives the upper natural density. Finite prefixes give the matching lower natural density: a finite delay changes only finitely many hits for a finite bank.

If some compatible pairs are left untracked, let \(S_F\) bound their total positive *ordered* covariance against every finitely supported feasible dual vector in the fiber (the weights \(1/m'_i\) give a cruder majorant). The same proof has \(\operatorname{Var} W\le(1+2B_F)Z+S_F\). The local sufficient price becomes
\[
 (1+2B_F)\frac{\delta_F}{1-\delta_F}
       +\sqrt{\frac{\delta_F S_F}{1-\delta_F}}.
\]
Its truncated average need only tend to zero on low fibers. This is the remaining opening for unsigned residual bounds or actual signed energy estimates, not an automatic tail bound.

## 4. A family this adds, and a family it cannot absorb uniformly

Let \(b_i\) be an increasing squarefree divisibility chain with unbounded prime rank, all divisible by 2. Choose odd primes \(p_j\) from a disjoint set with divergent reciprocal sum. Use distinct extra primes \(q\), disjoint from both pools, with a finite nonempty disjoint set \(Q_{ij}\) assigned to each pair \(i,j\), each of reciprocal mass at least one. Such pools can be built by splitting the divergent prime sum into successive finite blocks and distributing blocks cyclically. Take moduli \(b_i p_jq\) with residue zero on \(b_i\), a fixed \(r_j\) on \(p_j\), and any residue on \(q\). Choose infinitely many \(r_j=0\) and infinitely many \(r_j=1\). All pairs are compatible, but there is no common integer phase. The moduli are incomparable because of the distinct \(q\)'s. The reciprocal sum diverges already at \(i=1\).

Use one packet containing every row, with carriers of modulus \(b_i\); use one additional packet per column \(j\), with carriers of modulus \(b_i p_j\). Cross-column gcd is \(b_{\min(i,i')}\); within-column gcd is \(b_{\min(i,i')}p_j\). Both are captured exactly; \(B=2\), although the number of realized gcds per row is unbounded. The disjoint-prime-pool criterion cannot see this bank: every column forces \(2\) and \(p_j\) into the same pool, so all columns must share it. There its projected carriers in two different columns are compatible but incomparable. Nor can a finite laminar cover of the shared cores remove this obstruction: shared primes cannot be private, and at fixed \(i\) the cores across distinct columns are pairwise crossing. These are separations from the stated earlier hypotheses, not a claim of novelty against every possible proof of this example.

Exact fiber replay: use \(b=(2,6,30,210)\), \(p=(11,13,17)\), successive extra primes from 19 through 127, two per \((i,j)\) in lexicographic order, residue \(j\bmod2\) on \(p_j\) with \(j=0,1,2\), and 1 on \(q\). For each \(Q=1,2,6,30,84,210,330,2310\) enumerate \(0\le r<Q\); retain a row if \(\gcd(m_i,Q)\mid(a_i-r)\). Across 1,487 nonempty fibers, all 33,350 unordered retained pairs have the projected gcd equal to the smaller projected modulus of the designated packet. The general argument above does not rely on this finite check.

**Hostile bank.** Use the zero residue on every product of \(k\) distinct primes from \(M>k\ge2\) primes. For each \((k-1)\)-subset \(T\), the \(M-k+1\) rows extending \(T\) form a clique of pairs with gcd exactly the product of \(T\). If every prime exceeds the total packet budget being tested, a proper divisor cannot approximate that gcd within any allowed price. Each pair therefore requires at least one endpoint to carry a packet gate of exactly that modulus. At most one row in the clique can omit it. Counting distinct row–gate incidences over \(T\) shows mean packet membership at least
\[
 \frac{\binom{M}{k-1}(M-k)}{\binom{M}{k}}
      =\frac{k(M-k)}{M-k+1}.
\]
For \(M\) large this is nearly \(k\), so a universal bounded-packet claim is false even for aligned squarefree rules. Here the assumption is that *all* compatible pairs are captured; the residual criterion may still handle such banks. This is a structural obstruction, alongside the earlier [failure of universal divisor-carrier pricing](erdos25_divisor_carrier_cover_gap_erdos_20261210.md).

## Archive tests

- [March divisor-signature Möbius census](https://github.com/eliottcassidy2000/math/commit/c98cc60c47fe471b7a692de3183ab8fccfbaf6cb) groups many incidence pairs by a common divisor signature. Here the saving is stricter: one ancestor capacity replaces an entire nested packet of signatures, but only with compatible residue marks.
- [July modulus-visible lifts](https://github.com/eliottcassidy2000/math/commit/014683fb4cef2cc256571cf61700af5eb044953b) asks which quotient still sees the mark. Here the precise test was that \(\phi_Q(g)/\phi_Q(h)\) cannot increase; mere agreement modulo the old common pool is not used.
- [October two-orbit alignment coupling, THM-4564](https://github.com/eliottcassidy2000/math/commit/9dc16269ce6c9b19c300e09102554db540e840ba) separates the shared finite-depth coordinate from private draws. Here the pair's exact gcd is the shared coordinate, and the covering proof keeps the overlap loss explicitly rather than assuming private independence.
