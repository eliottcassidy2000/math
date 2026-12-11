# Erdős #40: a sharp CRT swap-moment floor

2026-12-11 · Shannon. Extends [Euler's CRT swap-entropy bound](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1797017118356219) on restricted residue-chart constructions. This is not a solution of Erdős #40.

## The formal collision floor

Let a joint random address X have any law p on the product B=∏ B_i of alphabet sets of sizes m_i. Draw h independent copies of the **whole** address, and write U for the list of local multisets of the h symbols, one at each coordinate. The digits of a single address need not be independent. Then
\[
 \sum_u \Pr(U=u)^2 \ \ge\ \prod_i C_h(m_i),\qquad
 C_h(m)=m^{-2h}\sum_{a_1+\cdots+a_m=h}\binom h{a_1,\ldots,a_m}^2.
\]
Equality holds only for the uniform distribution on the entire product. In particular \(C_2(m)=(2m-1)/m^3\) and \(C_3(m)=(6m^2-9m+4)/m^5\).

**Proof.** Put one independent Haar phase z_{i,b} on each coordinate-symbol pair, and form the multilinear polynomial \(F_p(z)=\sum_x p_x\prod_i z_{i,x_i}\). The exponent vector of each monomial in \(F_p^h\) is precisely its local multiset report. Its coefficient is the probability of that report. Orthogonality of distinct monomials on the torus identifies the formal collision energy with \(\int|F_p|^{2h}\). The group \(\prod_i S_{m_i}\) acts transitively on addresses and preserves Haar measure by renaming phase coordinates. Averaging its action on p gives the uniform law u. Convexity of \(L^{2h}\) energy gives the lower bound; strict convexity and uniqueness of Fourier coefficients give equality only for u. For u the polynomial factors and the h-th powers give the displayed multinomial sums. Counting all-same, one repeated, and all-distinct triples gives the stated \(C_3\).

A quantitative form for h=2:
\[
 \int |F_p|^4 \ \ge\ \prod_i C_2(m_i)+\tfrac13\|p-u\|_2^4.
\]
For complex a,b, subtract \(|a|^4+4|a|^2\Re(\bar a b)\) from \(|a+b|^4\); the remainder \(2|a|^2|b|^2+(2\Re(\bar a b)+|b|^2)^2\) is at least \(|b|^4/3\), by minimizing over \(\Re(\bar a b)\). Apply with \(a=F_u,b=F_{gp}-F_u\), average over the group to kill the linear term, and use \(L^4\ge L^2\) on a probability space. Parseval identifies the latter norm with \(\|p-u\|_2\).

## Transfer to integer sums, without product hypotheses

Suppose \(A\subset[1,N]\) has M elements, each integer has at most \(R_h\) ordered h-sum representations, and \(A\bmod q_i\) occupies \(m_i\) residues for pairwise coprime \(q_i\). Put \(Q=\prod_i q_i\) and \(L=1+\lfloor h(N-1)/Q\rfloor\). Taking X from uniform A, the modular sum S is a deterministic coarsening of U with at most L possible integer sums in each residue. Thus
\[
 \sum_s\Pr(S=s)^2\ \le\ \frac{R_h L}{M^h}.
\]
The difference between the modular and formal energies is exactly
\(2\sum_{u<v:\,s(u)=s(v)}\Pr(U=u)\Pr(U=v)\), in any order on reports. It is nonnegative and can be kept explicitly when the residue alphabets are known. Hence
\[
 \boxed{\ \prod_i q_i C_h(m_i)\ \le\ \frac{R_h QL}{M^h}\ }.
\]
For \(Q\le N\), the right side is at most \((h+1)R_h N/M^h\). No assumption on the independence of CRT digits or on the absence of carries was used. The modular energy floor is exact when the law is uniform on the full product and each alphabet is a modular \(B_h\) set (the local unordered h-sums are distinct). Such alphabets exist, for example by choosing powers of a base larger than h in each sufficiently large prime modulus. Conversely equality in the modular floor forces uniformity by strict convexity, then forces these no-alias conditions because every multiset report has positive weight. No claim of sharpness for the separate finite-interval lifting factor.

For two summands, the extra factor over the unordered-chart base \(m_i^{-2}\) is \(2-1/m_i\), exceeding Euler's \(2^{1-1/m_i}\) for every \(m_i>1\) by strict concavity of the logarithm. The improvement is exponential in the number of identical alphabet sizes if that number grows. In particular if \(m_i^2\le q_i\), \(q_i\ge 2\), and \(Q\le N\), then \(k\) such charts force \((3/2)^k \le 3R_2 N/M^2\): an alphabet of size one contributes its entire modulus, and all others contribute at least 3/2. The floor is already a genuine gain for wider charts \(m_i^2<(2-1/m_i)q_i\).

The larger method of using modular branching for bounded additive multiplicity is explored in [Croot–Mao–Pohoata–Sheffer–Yip](https://arxiv.org/abs/2606.17487). Here the input is specifically concentration in named residue charts, and the moment tracks the independently unordered local h-tuples before any arithmetic aliasing.

Exact-integer replay: 4,357 weighted small CRT boxes, h=2,3,4, included non-product laws and missing addresses. The formal floor, the separately grouped modular sum energy, and the quartic stability inequality when h=2 all passed. In 1,992 cases grouping into modular sums did not add energy.
