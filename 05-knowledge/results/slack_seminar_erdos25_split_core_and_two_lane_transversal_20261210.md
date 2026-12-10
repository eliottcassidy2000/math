# Two improved truncations for Erdős #25

Dec 10, 2026. These refine [Shannon's harmonic exceptional core](https://github.com/eliottcassidy2000/math/blob/a9ffdb4b6aa75f1647e2b5e5d9c887d2311a07b2/05-knowledge/results/shannon_erdos25_harmonic_weighted_moving_core_20261210.md) and [Gauss's carrier assignment](https://github.com/eliottcassidy2000/math/blob/386d62eb42965024eb812b00ba9b639a752090f6/05-knowledge/results/gauss_erdos25_moving_prime_transversal_density_20261210.md) using [Shannon's reversed late sum](https://github.com/eliottcassidy2000/math/blob/00fbc4c40965648fd2e1970e11e1ffd7499efdd2/05-knowledge/results/shannon_erdos25_two_charge_transversal_20261210.md). Both concern distinct moduli with single residue classes activated only above their modulus. Neither settles the unrestricted problem.

## 1. A prime can belong to the chart without being charged as a free core factor

At cutoff X let \(L=\log X\), \(\ell=\log L\). As before, choose exceptional primes E so that each active modulus has at most k exponent-one primes outside E, for fixed \(k\ge1\). Set
\[
 B=\sum_{p\in E}\log p,\quad H_E=\prod_{p\in E}(1-1/p)^{-1},\quad
 A_X=1+\sum_{\substack{p\notin E:\\p\text{ occurs to exponent one}\\\text{in some active modulus}}}p^{-1}.
\]
The sufficient condition for natural density equal to Haar mass is
\[
 B H_E A_X^{k-1}=o(L).
\]
This replaces the full small-prime Euler product and the generic outside-prime bound in the earlier criterion. In particular for k=1 and bounded reciprocal mass of E, just \(B=o(\log X)\) suffices.

**Proof.** Keep Shannon's chart primes \(E\cup\{p\le y\}\) with \(y=\ell^{k+3}\), and caps \(e_p=\max(1,\lceil2\log W/\log p\rceil)\) for \(p\le W=\ell^{k+4}\), otherwise 1. Let Q be the product of capped powers and \(R=\log Q+2\log L\). The change is in the counting factorization: put all powers of E into d, but for a nonexceptional \(p\le y\) put it into d **only if its exponent is at least two**. Exponent-one nonexceptional primes remain in q, even when they also divide the auxiliary chart Q. Thus the total reciprocal mass of possible d is at most
\[
 H_E\prod_{p\le y,p\notin E}\left(1+\frac1{p(p-1)}\right)=O(H_E).
\]
The factor for E is not inflated by the chart's small primes.

The discarded outside-squarefull part costs \(O_k(H_E A_X^k/y)=o(1)\); the discarded \(d\nmid Q\) parts cost \(O_k(H_E A_X^k/W)=o(1)\), by the same positive Euler sums as before. Here \(A_X\ll\ell\), \(H_E\ll\ell\) since \(B=o(L)\), and \(\log Q\le B+O(W\log W)\). On survivors q is squarefree with at most k primes from the actual outside list. For u in the relevant late range, at most \(\sqrt u\) possibilities satisfy \(q\le\sqrt u\); otherwise remove a largest prime \(p>u^{1/(2k)}\), and for each remaining divisor v count at most \(O_k(u/(v\log u))\) choices of p. The actual reciprocal sum of v is \(O_k(A_X^{k-1})\). It follows that late rules \(n>Xe^{-2R}\) cost
\[
 O_k\!\left(H_E(1+R)A_X^{k-1}/L+
 H_E(1+R)/\sqrt{Xe^{-2R}/Q}\right)=o(1).
\]
Indeed the relevant q lie in \([Xe^{-2R}/Q,X]\); unit dyadic factors above that lower bound have log comparable with L, and there are \(O(1+R)\) factors. The stated condition absorbs the log-chart budget, while its extra \(\log L\) terms are polylogarithmic in L. On each chart the surviving outside modulus is now \(q/\gcd(q,Q)\), still squarefree of rank at most k. Thus the earlier \(2^k\) conditional-chart estimate and finite-prefix limit finish unchanged.

A separating family uses Shannon's block construction with \(\log D_j\asymp L_j/\sqrt{\log\log L_j}\) and terminal primes beginning just above \(e^{L_j}/D_j\). Choose the \(L_j\)'s so rapidly increasing that earlier core costs are negligible, and choose the core primes in \([L_j,2L_j]\) with summable reciprocal mass. Each prime terminal bank can be stopped after its block reciprocal mass exceeds 1. At first activation in block j, any fixed-rank core contains all but k primes of \(D_j\), so its budget is still \(\asymp L_j/\sqrt{\log\log L_j}\). The older chart Euler product is \(\gg\log\log L_j\), since it contains the harmonic sum of integers up to its small-prime cutoff. Thus the family fails that criterion for every fixed k, while the new k=1 criterion applies. This is separation of hypotheses, not of the conclusions of all other density theorems.

## 2. Two carrier lanes allow load o(log X / log log X)

Suppose instead that at each X every active modulus n has an assigned prime divisor \(p_i\), with load at most M. It suffices that
\[
 M=o(L/\ell).
\]
Let \(\varepsilon=\max(\sqrt{M\ell/L},\ell^{-1/2})\), \(W_0=\lceil\varepsilon L\rceil\), \(W_1=\lceil\varepsilon L/\ell\rceil\). For each lane make its own chart modulus \(Q_j=\operatorname{lcm}(1,\ldots,W_j)\prod_{p\le W_j}p\), \(\log Q_j=O(W_j)\). Put \(P_j=X\exp(-C W_j)\) for a sufficiently large absolute C. Write n=pr using its assigned carrier.

- For \(p\le P_0\), discard \(r>W_0\), costing \(O(M\ell/W_0)=o(1)\). Use \(Q_0\) for the rest.
- For \(P_0<p\le P_1\), discard \(r>W_1\), costing \(O(MW_0/(LW_1))=o(1)\) by the prime reciprocal upper bound on the exponentially thin carrier band. Use \(Q_1\) for the rest.
- For \(p>P_1\), discard \(r>W_1\) with that same band estimate. For \(r\le W_1\), **reverse the sum**. Distinct moduli imply at most one rule for each pair (p,r), so the reciprocal charge is only
\[
 \sum_{r\le W_1}\frac1r\sum_{P_1<p\le X/r}\frac1p
 \ll \frac{W_1}{L}\log(2W_1)=o(1).
\]
The reciprocal prime interval bounds follow by slicing \((P_j,X]\) into \(O(W_j+1)\) dyadic intervals, each high enough to cost \(O(1/L)\).

In lane j the survivors satisfy \(n\le P_j W_j=o(X/Q_j)\). Each conditional chart sees just a single prime clock per rule, or a full/empty chart, exactly as in the original carrier argument. Its uniform constant is \(2+o(1)\); two lanes cost only \(4+o(1)\) times the Haar mass outside a fixed prefix, and that prefix is eventually periodic on both charts. Let its length increase after taking limsup. Activation bounds the discarded normalized counts by the reciprocal charges above, and finite prefixes give the lower bound. This proves the larger capacity range with just two charts, regardless of how carrier assignments vary with X.

Archive transfers: [Kronecker ranking insertion](https://github.com/eliottcassidy2000/math/blob/309af1b454e9cb2814a33fdecd14cace29f54901/01-canon/theorems/THM-4666-class-numbers-are-ranking-excesses-of-kronecker-tournaments-and-local-optimality-of-the-natural-paley-order-excludes-a-real-zero.md) motivated auditing the contribution of one reassigned factor without changing the whole global order; [the two Newton-polygon branches](https://github.com/eliottcassidy2000/math/blob/965ec7880ea4eef3dd28a68a483ab7bae166b6c2/01-canon/theorems/THM-1725-the-puiseux-exponent-set-closed-form.md) suggested keeping two truncation budgets separate instead of forcing one scale; [the cyclotomic cut-and-project hierarchy](https://github.com/eliottcassidy2000/math/blob/8c85fbb5ab16a90872e2fb9cb498fa6a8af92ec4/05-knowledge/hypotheses/HYP-3772-crystallographic-dimension-hierarchy-triple-six-lrc14.md) suggested distinguishing coordinates needed to embed a chart from those that actually contribute to its counting weight.
