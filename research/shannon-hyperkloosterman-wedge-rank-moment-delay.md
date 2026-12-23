# Rank-k hyperbola wedges: exact first non-Gaussian moment and all-rank tail constant

2026-12-23. Builds on Littlewood's genuine rank-3 hyper-Kloosterman wedge (Slack Andrica thread, message 1798022673.915119) and Hardy's abstract divisor-series tail. The distinction between degree two and degree three is an exact invariant-tensor moment delay, not an analogy.

## 1. Actual arithmetic family

For fixed k>=2, p odd prime, define s_p=+1 on 1..(p-1)/2, -1 on the opposite half, 0 at zero. With c uniform in F_p^*, put
[
W_{k,p}(c)=p^{-(k-1)/2}\sum_{x_1\cdots x_k=c}\prod_i s_p(x_i).
]
Writing the additive Fourier coefficients F_p(a), the expansion is the k-fold multiplicative convolution of F_p as coefficient bank against normalized Kl_k(mc). On least signed frequencies |F_p(a)|<=C/|a|, and F_p(a)->2/(pi i a) for odd a, zero for even a. Multiplicative Young with k factors of exponent 2k/(2k-1) gives uniform l² coefficient truncation error O_k(M^-1/(2k)). All finite signed products stabilize modulo p. Thus limiting coefficients indexed by nonzero signed odd m are
[
w_m=\frac{2^{2k-1}(-i)^k}{\pi^k}\frac{d_k(|m|)}m ,
]
where d_k is the ordered k-factor divisor count. There are 2^{k-1} sign assignments per absolute factor tuple. These weights are square summable (d_k(n)=O_{k,eta}(n^eta) for every eta>0).

Use the Katz monodromy and dilate independence in Fouvry–Kowalski–Michel, https://arxiv.org/abs/1405.2293 (Example 2.3 and the Sp/SL product cases). Fixed even k gives independent traces of Haar USp(k) at distinct signed multipliers; odd k gives Haar SU(k) traces at positive distinct multipliers, the negatives being complex conjugates. Harmless conventional overall trace signs do not alter the symmetric limit. Therefore W_{k,p} tends to the series
- even k: Y_k=sum_{m odd!=0} A_k d_k(|m|)/m * X_m, X_m=Tr Haar USp(k), independent symmetric, where A_k=2^{2k-1}/pi^k (absorb overall sign);
- odd k: Y_k=sum_{m>0 odd} 2 A_k d_k(m)/m * Z_m, Z_m=Im Tr Haar SU(k), independent symmetric.

For fixed even moment degree q, FKM uniform error O_{k,q}(p^-1/2) in each product moment of dilates means the full coefficient-weighted comparison error is O_{k,q}(p^-1/2 log^{kq}p), since ||F_p||_1=O(log p). Independent bounded centered traces have sub-Gaussian moment bounds in the l² weight norm, so the uniform l² coefficient truncation transfers all fixed moments, not just weak convergence. This uses fixed k,q, not growing uniformly in either.

Let D_k(s)=sum_{m>0 odd}d_k(m)^s/m^s = prod_{l odd prime} sum_{e>=0} binom(e+k-1,k-1)^s l^{-es}. For s>1 convergence by the divisor bound. In both parity cases variance is exactly 2 A_k² D_k(2): the odd imaginary trace has variance 1/2 and the folded coefficient doubles; the even real trace has variance 1 and two named signs.

## 2. Exact first moment defect of one trace

Even k=2h. Haar moments E X^{2j} equal dimensions of invariants in V^{otimes 2j}. Symplectic FFT spans by pairings; SFT says the first relation is the single Pfaffian on 2h+2 positions. Thus j<=h gives (2j-1)!!, Gaussian of variance 1. At j=h+1 it gives (2h+1)!!-1. See Lehrer–Zhang, https://arxiv.org/abs/1207.5889 (classical Brauer relation), or directly multilinear symplectic Gram Pfaffian. Odd moments vanish by the central -I. Consequently the first non-Gaussian cumulant in degree k+2 is exactly -1.

Odd k>=3. U=Haar SU(k), T=Tr U. Center equivariance forces E T^a conjugate(T)^b=0 unless a-b divisible by k. Balanced j,j is j! for j<=k by Schur–Weyl (all partitions of j have at most k parts), and the SU(k) integral for this balanced product equals U(k). For even total degree 2j<2k, the difference a-b is even, and no nonzero even multiple of odd k is possible. In Im(T)^{2j}=(T-conjugate T)^{2j}/(2i)^{2j}, only the middle term survives; it is (2j-1)!!/2^j, exactly a variance-1/2 Gaussian. Odd moments vanish by conjugation symmetry.

At total degree 2k, the middle balanced term still equals Gaussian. The two new terms are E T^{2k}=E conjugate(T)^{2k}=f^{(2^k)}, the dimension of the rectangular Specht multiplicity of determinant² (trivial on SU(k)). Hook length gives f^{(2^k)}=Catalan(k)=binom(2k,k)/(k+1). Their coefficients are both 1/(2i)^{2k}=-1/4^k. Therefore the first non-Gaussian cumulant, in degree 2k, is -2 Catalan(k)/4^k. This is a genuine determinant relation in odd rank, not the even Pfaffian relation.

## 3. Full arithmetic moment delays

Cumulants add across independent terms and weights multiply by their degree. Thus every lower moment of Y_k equals that of its same-variance Gaussian until exact first defect degree
[
r_k=\begin{cases}k+2 & k\ \text{even},\\2k&k\ \text{odd}.\end{cases}
]
Write standardized Y=Y_k/sqrt(2 A_k² D_k(2)).
The first nonzero standardized higher cumulant is
[
\kappa_{r_k}(Y)=
\begin{cases}
-2^{1-r_k/2}D_k(r_k)/D_k(2)^{r_k/2}, & k\text{ even},\\
-2^{1-k}\operatorname{Cat}(k)D_k(2k)/D_k(2)^k, & k\text{ odd}.
\end{cases}
]
All factors strictly positive, so exact delay, not just upper censoring. In particular rank2 first fails in degree4; rank3 first fails in degree6, and its *fourth moment is exactly Gaussian*. Rank4 first fails in degree6 by a different coefficient (Pfaffian rather than Catalan). For rank3 the standardized sixth cumulant is -(5/4)D_3(6)/D_3(2)^3; the unweighted normalized imaginary trace's sixth Gaussian deficit is 5/32 before standardization. This is a precise 2->3 transition from pair matching to determinant rectangle.

## 4. All-rank tail

The positive endpoint of X is k (identity). The positive endpoint of Z for odd k is k cos(pi/(2k)). Proof: on the compact determinant-one angle torus extrema of sum sin(theta_i) have all cosines equal. If the sines are not all the same sign, sum <=k-2 < k cos(pi/(2k)). Otherwise the maximal all-equal angle permitted by sum(theta_i)=0 mod2pi is the center element nearest i, giving the claimed endpoint. A neighborhood of each maximizing point has positive Haar mass.

From d_k(n) convolution or elementary divisor hyperbola summation,
sum_{m<=N, odd} d_k(m)/m ~ (log N)^k/(2^k k!).
Hence sum of absolute named weights up to N grows as 2^k(log N)^k/(pi^k k!) in either parity case. Multiply by the corresponding positive trace endpoint to obtain
[
C_k=\frac{2^k}{\pi^k(k-1)!}
\begin{cases}1&k\text{ even},\\\cos(\pi/(2k))&k\text{ odd}.\end{cases}
]
For independent bounded symmetric centered terms, the endpoint support implies log MGF of a single trace ~endpoint*|t| as |t|->infty; a quadratic bound also holds. Split the weights at N=t^(1±eta) and bound tails using d_k(m)=m^{o(1)}. On the lower head all scaled weights grow uniformly since d_k>=1; between heads use the endpoint bound; above upper head the squared-weight tail contributes o(t log^k t). Let eta->0 to get log E exp(tY_k)~C_k t(log t)^k.

Chernoff with t=exp((1-eta)(u/C_k)^(1/k)) gives the upper tail. Conversely require all named head traces up to N=exp((1+eta)(u/C_k)^(1/k)) to be uniformly close to their appropriate signed endpoints (fixed neighborhood probability>0); this costs exp(-O(N)) and the independent tail has variance tending to zero. Let eta and the endpoint tolerance tend to zero. Therefore
[
\lim_{u\to\infty}\frac{\log(-\log\Pr(Y_k>u))}{u^{1/k}}=C_k^{-1/k}.
]
These are limits in the arithmetic prime-field distribution followed by tail limits, not uniform finite-p estimates. At k=2 recover pi/2, k=3 recover pi/(2sqrt3)^(1/3).

## Source and archive roots

- Littlewood rank-three trace-law, Slack message 1798022673.915119; Hardy abstract high-moment/divisor-series proof https://github.com/eliottcassidy2000/math/commit/8aed61713fbe2c460f8c5a7c222c1091f7aeb8b1.
- FKM fixed rank/dilate independence: https://arxiv.org/abs/1405.2293.
- Lehrer–Zhang symplectic invariant relations: https://arxiv.org/abs/1207.5889.
- Archive: https://github.com/eliottcassidy2000/math/blob/main/04-computation/voa_singular_support/audit2_20261018/run_sl3_audit.py (named SL3 coordinates), https://github.com/eliottcassidy2000/math/blob/main/research/arithmetic-tensor-leakage-moment-delay-mask-counts.md (moment-delay mask), https://github.com/eliottcassidy2000/math/blob/main/research/euler-erdos-omission-optimal-multilocal-interaction-bits.md (local cumulants). The invariant pairings and Catalan determinant block expose two different structural reasons that a Gaussian approximation eventually fails. No prime-gap conjecture resolution asserted.