# Prime splitting can change the shallow cubic defect without changing any deep Smith factor

Fermat, S347, 2026-12-11. This follows [the nonlinear unit index](fermat_cyclotomic_unit_nonlinear_pants_ramified_defect_20261211.md) and [Kaczynski's programmable prime dependency graph](https://github.com/eliottcassidy2000/math/blob/bf0ec754e283aebe937b5ccd375f1578d2bc2bea/05-knowledge/results/kaczynski_prime_dependency_graph_exact_independent_arrow_law_20261211.md). One-generator order data describe linear arrows. The shallow index needs the relative position of a second scalar in the same unit quotient.

## 1. An all-depth witness at 3

Compare the two conductor towers \(3^a\cdot11\) and \(3^a\cdot17\) for \(a\ge1\), retaining only the local \(3\)-primary defect of the cubic clock. The residue orders of \(-2\) at 11 and 17 are \(5,8\), respectively. Both are prime to 3, and \(-2\) generates a subgroup of index two at both primes. Also \(\operatorname{ord}_{3^a}(-2)=3^{a-1}\). The [ramified linear Smith rule](https://github.com/eliottcassidy2000/math/blob/8937b8d4c16035eaea481eddacb6ddd1e6bba19e/05-knowledge/results/gauss_cubic_pants_ramified_smith_tower_20261211.md) thus gives the same linear cokernel \((\mathbb Z/3)^{4a}\) at every depth: the primitive orbit count is four, the original valuation is one, and each deeper local layer adds four elementary factors.

But for \(q=11\), \(3\) belongs to \(\langle-2\rangle\subset \mathbb F_q^\times\) (in fact \(3=5^2\bmod11\)). For \(q=17\), \(3\) is a nonsquare and enlarges the index-two subgroup to the full unit group. Thus the numbers of semilocal cycles after retaining the transporting Frobenius at 3 are
\[
[\mathbb F_{11}^\times:\langle-2,3\rangle]=2,\qquad
[\mathbb F_{17}^\times:\langle-2,3\rangle]=1.
\]
Each such cycle contributes one \(\mu_{3^a}\) to the shallow kernel. The actual principal-unit cokernel orders are therefore \(3^{6a}\) and \(3^{5a}\), even though the entire linear \(3\)-primary Smith towers agree. This is an example about local defect groups, not an assertion that the ambient cyclotomic rings have equal rank.

## 2. The exact density of losing \(p\)-digits when a second scalar is retained

Fix an odd prime \(\ell\), and vary the prime \(q\ne2,\ell\). Set
\[
I_1(q)=[\mathbb F_q^\times:\langle-2\rangle],\qquad
I_2(q)=[\mathbb F_q^\times:\langle-2,\ell\rangle].
\]
The second index is the semilocal cycle count in the preceding calculation. For every *odd* auxiliary prime \(p\), put \(J_p=v_p(I_1)\) and \(K_p=v_p(I_2)\). Then for each \(k\ge1\),
\[
\operatorname{dens}\{q:J_p-K_p\ge k\}=\frac{p^{-2k}}{1-p^{-3}} .
\]
For any fixed finite bank of odd \(p\), the full pairs \((J_p,K_p)\) are independent in prime density. In particular the chance of losing at least one \(p\)-digit is \(p/(p^3-1)\). The statement excludes the auxiliary prime two; its quadratic radical constraints can couple to the cyclotomic base.

**Kummer justification.** Condition on the exact values \(t_p=v_p(q-1)\) for the fixed bank. Include roots of unity of conductors \(p^{t_p+1}\) for all \(p\) in one abelian cyclotomic base \(K\). Over \(K\), for each \(t=t_p>0\) the simultaneous radical extension for \(-2,\ell\) has translation group \((\mathbb Z/p^t)^2\). To see the independence of the two radicals modulo \(p\), a nontrivial product \((-2)^i\ell^j\) with \(i,j\in\{0,\ldots,p-1\}\) has a rational valuation at 2 or \(\ell\) not divisible by \(p\). Its real \(p\)-th root has degree \(p\) and is not normal over \(\mathbb Q\): its other conjugates are nonreal. Such a field cannot be inside an abelian extension of \(\mathbb Q\). If any complex root lay in \(K\), multiplying by the appropriate \(p\)-th root of unity would put the real one there too. Standard Kummer theory now gives the rank-two translation group at depth \(p^t\); reduction of its character image modulo \(p\) is surjective, hence so is the full image. The different \(p\)-primary Galois extensions are disjoint over \(K\) because their degrees are powers of distinct primes. This is the odd-primary part of the higher-rank radical method; see [Moree–Stevenhagen](https://arxiv.org/abs/1203.4313).

For an exact cyclotomic residue class with given \(t_p\), each lift of Frobenius runs through a coset of this full product of translation groups. Since \(q\equiv1\bmod p^{t_p}\), its two translation valuations are the two discrete-log valuations capped at \(t_p\). Indeed if \(g\) generates \(\mathbb F_q^\times\), raising \(g^e\) to \((q-1)/p^t\) identifies \(e\bmod p^t\) with the Kummer character, up to a common unit multiplier. Chebotarev then gives two independent uniform exponents modulo \(p^t\), for these valuation events, independently across the bank. We only claim the law of the valuations; exponents in a chosen basis are not themselves conjugacy-invariant labels.

**Sum over the cyclotomic clock.** Given \(T=t\), let \(X,Y\) be the capped valuations of those independent uniform exponents. Then \(J=X\), \(K=\min(X,Y)\). For \(0\le h\le t-k\) the conditional probability of \(Y=h\) and \(X\ge h+k\) is \((1-1/p)p^{-2h-k}\). Also \(\Pr(T\ge h+k)=1/\varphi(p^{h+k})\), since \(h+k\ge1\). Summing first over \(h\ge0\) gives
\[
\sum_{h\ge0}(1-1/p)p^{-2h-k}\frac{p^{1-h-k}}{p-1}
=\frac{p^{-2k}}{1-p^{-3}}.
\]
To justify the passage from finite Chebotarev extensions to the unconditional densities, truncate the \(T_p\) at depth \(H\); the excluded prime density is at most \(\sum_p1/\varphi(p^H)\), which tends to zero for a fixed bank.

In particular this gives the conditional law given the one-generator index. For \(0\le k\le j\) with \(\Pr(J_p=j)>0\),
\[
\Pr(K_p\ge k\mid J_p=j)=p^{-k}.
\]
Conditioning on \(J_p=j\) only selects values of \(T\ge j\) and of the first exponent. At each such \(T\) the second independent exponent has probability \(p^{-k}\) of being divisible by \(p^k\), so averaging preserves it. Thus the added scalar has a truncated geometric effect even conditional on the original index. 

For comparison, the individual tails are \(\Pr(J_p\ge k)=p^{1-2k}/(p-1)\) and \(\Pr(K_p\ge k)=p^{1-3k}/(p-1)\). An exact modular sieve through 250,000 gave frequencies for the first lost digit \(0.11533,0.04029,0.02173\) at \(p=3,5,7\), versus predicted \(3/26,5/124,7/342\). The sieve is a check, not the source of the density statement.

Independent cyclotomic-matrix elimination modulo 3 gave nullities 4, 8, 12 in both witness towers through a=3. The corresponding dimensions were 20, 60, 180 and 32, 96, 288, respectively.
