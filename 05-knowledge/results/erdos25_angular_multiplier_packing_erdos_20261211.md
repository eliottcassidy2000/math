# Erdős #25: short multipliers price the angular loss of a gcd orbit

**Proved, relative harmonic bound and restricted density criterion.** A thin set of residues on a gcd orbit does not always have to pay for the entire orbit. Move it by weighted short multipliers; disjoint or fractionally packed images give a dividend in the harmonic bound. On a distinct-modulus example the resulting stage charges are summable although the old full-orbit charges are bounded below on infinitely many stages. This does not settle [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

This refines the [relative multiples bound](erdos25_settled_gcd_orbit_harmonic_bound_erdos_20261211.md) inside the [virtual first-stage proof](erdos25_interlaced_virtual_first_stage_erdos_20261211.md). The older bound discarded angular labels on each gcd orbit. Here we keep the exact intersections of their short translates.

## 1. Angular packing on one gcd type

Let \(R\) be periodic of period \(Q\), and let \(O_d=\{n:\gcd(n,Q)=d\}\) for \(d\mid Q\), also interpreted in the profinite integers. Put \(q=Q/d\). Every residue of \(O_d\) modulo \(Q\) has the form \(du\) with \(u\) a unit modulo \(q\). Let \(S_d\subseteq(\mathbb Z/q)^\times\) be the allowed \(u\)'s for \(R\cap O_d\). For \(q=1\) the unit group is the single-element group.

For integer \(Y\ge2\) and nonempty \(S\) in that group define
\[
\mathcal P_Y(S)=\max\left\{\sum_{\substack{1\le a\le Y\\(a,q)=1}}\frac{c_a}{a} :
 c_a\ge 0,\quad \sum_{a:\ u\in aS}c_a\le 1
  \text{ for every }u\in(\mathbb Z/q)^\times\right\}. \tag{1}
\]
The maximum exists: each individual variable appears in a constraint and is at most one. The multiplier one alone shows \(\mathcal P_Y(S)\ge1\). Reflection \(S\mapsto -S\) leaves it unchanged. If a list of short multipliers gives disjoint translates, their reciprocal sum is admissible. More generally, put \(B=\min(q,Y)\). Giving weight \(1/|S|\) to every unit \(a\le B\) is admissible: for any \(u\) each source \(r\in S\) specifies at most one \(a\bmod q\). Therefore
\[
\mathcal P_Y(S)\ge
\max\left(1,\frac{\varphi(q)}{q|S|}H_B\right),\qquad H_B=\sum_{n\le B}1/n.
\]
For the harmonic comparison, decompose each integer into its prime-to-\(q\) factor and the part supported by primes of \(q\); the total reciprocal weight of the latter is \(q/\varphi(q)\). If \(S\) is a coset of a subgroup, its translates are either identical or disjoint, so (1) is exactly the reciprocal sum of the least available multiplier in each met translating coset.

## 2. A finite relative harmonic bound

Let \(D\) be any family of positive moduli and \(M=M(D)\) its ordinary union of multiples. Let \(\Lambda(Q)=\sum_{p\mid Q}\log p/(p-1)\). Then
\[
\sum_{\substack{1\le n\le Y\\n\in M\cap R}}\frac1n
\le e^2(1+\log Y)\exp\!\left(\frac{\Lambda(Q)}{\log Y}\right)
\sum_{\substack{d\mid Q\\ S_d\ne\varnothing}}
   \frac{\mu(M\cap O_d)}{\mathcal P_Y(S_d)} . \tag{2}
\]
This is a uniform loss estimate, not exact angular equidistribution.

For the proof take \(s=1+1/\log Y\), and let \(a\) range over the multipliers of a feasible packing for \(S_d\). The map \(n\mapsto an\) sends \(M\cap R\cap O_d\) into \(M\cap O_d\). It preserves the gcd type because \(n=du\) with \((u,q)=1\) and \((a,q)=1\). Its angular image lies in \(aS_d\), and it preserves membership in \(M\) by divisibility. For fixed positive \(m\in M\cap O_d\), a given \(a\) has at most one preimage \(m/a\), and the sum of weights of possible preimages is at most one by (1). Thus
\[
\left(\sum_a c_a a^{-s}\right)\sum_{n\in M\cap R\cap O_d}n^{-s}
  \le \sum_{m\in M\cap O_d}m^{-s}.
\]
Since \(a\le Y\), the left multiplier is at least \(e^{-1}\mathcal P_Y(S_d)\) after optimization. The right side is at most \(\zeta(s)\exp((s-1)\Lambda(Q))\mu(M\cap O_d)\), by the gcd-type Dirichlet domination: fixed low prime valuations cost their finite likelihood ratio; saturated valuations have geometrically dominated excess. Finally \(1/n\le e n^{-s}\) on \(n\le Y\). Sum over \(d\). In particular no loss proportional to the numeric period \(Q\) was needed in the multiplicative transport.

For \(Q\) prime greater than \(Y\), \(S=\{1\}\), and \(M\) all integers, the letters \(1,\ldots,Y\) give pairwise different angles. Then \(\mathcal P_Y=H_Y\), and the right scale in (2) is \(O(1)\) rather than \(O(\log Y)\). The sole hit \(n=1\) shows why this need not be \(o(1)\) before normalizing.

## 3. Transfer to angularly thin virtual first stages

Use the horizon-truncated stages and notation of the virtual-owner theorem. In place of the full width \(w_{j,X}\), use
\[
\widetilde w_{j,X}=
 \sum_{\substack{d\mid Q_{j,X}\\ S_{j,X,d}\ne\varnothing}}
 \frac{\mu(M(D_j(X))\cap O_d)}{\mathcal P_X(S_{j,X,d})},
\]
where \(S_{j,X,d}\) is the angular part of the translated earlier survivor \(R_{j,X}\) on this type. Keep the bad-owner hypothesis about the harmonic weight of \(n=b_{j,X}\) or \(|n-b_{j,X}|>Kn\). If
\[
 \lim_{J\to\infty}\limsup_{X\to\infty}
 \sum_{j>J,\ H_j\le X}\widetilde w_{j,X}=0 ,
\]
then the activated union has logarithmic density equal to its Haar width.

Indeed split the signed transport into its two signs and apply (2) with \(Y=\lceil KX\rceil\). The packing denominator is unchanged by reflection and is nondecreasing in \(Y\). All primes of \(Q_{j,X}\) are at most \(X\), so the prime-factor likelihood multiplier is uniformly bounded, as in the virtual-owner theorem. Every good stage costs \(O_K(\widetilde w_{j,X}H_X)\). The bad owners, finite prefixes, and lower bound are handled exactly as there. In particular this extension never costs more than the old saturation test.

## 4. A strict full-stage comparison using actual distinct moduli

Use singleton blockers of moduli \(2^\ell\) for \(\ell\ge2\), with the rule \(n\equiv3+2^{\ell-1}\pmod{2^\ell}\). The blocker at \(\ell=2\) is the class 1 mod 4; after all blockers through \(k\), the surviving odd class is exactly \(3\bmod2^k\). No blocker hits an even integer. Use their signed centers \(3-2^{\ell-1}\).

Insert an additional pool stage just after blocker \(k_j\). Give it rules \(2p\) for fresh odd primes \(p\), all centered at a single nonnegative \(b_j\equiv1\bmod4\). The pool is finite and has \(\sum_p1/p\ge1\). Choose \(b_j\not\equiv b_i\bmod p\) for every prime in any earlier pool \(i\); this is a finite CRT choice, independent across the private primes. Choose \(k_j\) so large that \(2^{k_j}>b_j\) and exceeds every earlier pool modulus. Select the least new \(p\) between \(2^{k_j-1}\) and \(2^{k_j}\) (Bertrand), with the rest beyond it. Then the stage minimum \(2p\) lies strictly between blocker \(k_j\) and blocker \(k_j+1\), as required by the ordering of minima. The later pool moduli need not be below the next blocker.

At any horizon containing the beginning of the current pool, all earlier pool moduli are already retained. Let \(P\) be the product of those earlier odd primes. In the coordinates \(x=n-b_j\), the earlier blockers leaves the odd \(n\)'s only at \(x\equiv3-b_j\bmod2^{k_j}\), a single residue of exact valuation one at 2. Even \(n\)'s give odd \(x\) and cannot be hit by \(2p\) rules. On each type with \(v_2(x)=1\), the earlier pools still leave something: for each earlier odd prime \(p\) they forbid just the nonzero phase \(b_i-b_j\bmod p\). This removes no whole \(p\)-gcd type, and their choices are independent across primes by CRT. Thus completing the angular survivor fills every type with \(v_2(x)=1\). Once the current pool has fully arrived, its old relative orbit charge is at least \((1-e^{-1})/4\).

For the new cost use all \(a\le2^{k_j-1}\) coprime to \(2P\). They preserve each relevant gcd type and give disjoint translates by their distinct odd angles modulo \(2^{k_j-1}\) of \(x/2\). Since \(P\) is fixed before choosing \(k_j\), choose \(k_j\) large enough that their reciprocal sum exceeds \(2^j\). The angular charge of this pool is then at most \(2^{-j}\), uniformly over its truncated horizons. The blocker charges are at most their original widths \(2^{-\ell}\), also summable. Centers are bounded as required by the virtual-owner theorem. This is an actual family of distinct moduli, with nonsummable old full-orbit charges under the indicated stages. Its density \(1/2\) is also elementary because the blockers alone exhaust almost all odds and nothing kills evens. The comparison is between criteria on these stages, not a claim that all alternative proofs fail.

**Next obligation.** The short multiplier packing can stay bounded for angular sets of large relative size or with severe translate overlap. An estimate that transports those sets without giving up their actual widths, or moves mass between different gcd types with a weighted capacity, would enlarge the criterion.
