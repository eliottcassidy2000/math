# Erdős #25: activated transversal banks with bounded interleaving

**PROVED: uniform integer bound by a constant times the actual Haar mass.** For disjoint blocks in this class, the natural density exists, without an extra summability assumption on a surrogate exponential bound. This settles an ordered and bounded-interleaving version of the prime-bank obstruction to fractional face covers, not unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## Model and statement

In one finite block, bank \(i\) has a finite nonempty set \(D_i\) of prime powers \(q=p^e\), each with one arbitrary residue \(a_q\bmod q\). No prime occurs twice anywhere in the block. Write \(Z_i=\min D_i\), \(Y_i=\max D_i\), and \(\lambda_i=\sum_{q\in D_i}1/q\). Assume \(\lambda_i\ge a>0\) for every bank. There is no upper bound on \(\lambda_i\). Suppose at most \(W\) closed intervals \([Z_i,Y_i]\) contain any one point. Examples with \(W=1\) are banks ordered by increasing prime power.

A block consists of every transversal, with one tag from each bank; a rule with chosen moduli \(q_1,\ldots,q_r\) activates at their product. Its unactivated Haar mass is
\[
 \beta=\prod_{i=1}^r \alpha_i,\qquad
 \alpha_i=1-\prod_{q\in D_i}(1-1/q).
\]
For every \(X\ge1\), the number of activated hits up to \(X\) is at most \(C(a,W) X\beta\). The proof only needs each transversal to activate at or after its largest constituent prime power. For an infinite collection of finite blocks satisfying the same \(a,W\) and having pairwise disjoint prime supports across blocks, the union of activated hits has natural density equal to its Haar mass.

[Ramanujan's independent theorem](erdos25_transversal_banks_uniform_activated_tail_20261210.md) has no ordering condition and gives an exponential upper bound when all reciprocal masses lie in \([1,1.01]\). The result here pays for bounded interleaving and in exchange obtains the true Haar scale, handles arbitrary upper masses and prime powers, and requires no separately summable exponential majorant. The estimates address different regimes.

## 1. A geometric budget for the early banks

Order the banks by increasing \(Y_i\); the maxima are distinct. Let \(A=\max_i Z_i\). If there is a hit by \(X\), then \(X\ge A\). For \(i\) of backward distance \(g=r-i>W\), we have \(Y_i<A\): at most \(W\) banks have \(Y_j\ge A\), because all their intervals contain \(A\).

Of the \(g\) later banks, at most \(W\) start at or below \(Y_i\) (their intervals contain \(Y_i\)), and at most \(W\) end above \(A\). Hence at least \(g-2W\) banks lie completely in \((Y_i,A]\). Their combined reciprocal mass is at least \(a(g-2W)\). On the other hand,
\[
 \sum_{Y_i<q\le A,\; q\text{ prime power}}\frac1q
 \le \log\log A-\log\log Y_i+C_0
\]
for an absolute \(C_0\), by [the second Mertens theorem](https://terrytao.wordpress.com/2014/11/23/254a-notes-1-elementary-multiplicative-number-theory/comment-page-2/) and convergence of \(\sum_p\sum_{e\ge2}p^{-e}\). In particular
\[
 \log Y_i \le e^{C_0+2aW}e^{-ag}\log X \qquad (g>W).
\tag{1}
\]
Taking \(i=1\) also gives \(\log X\ge c(a,W)\exp(a(r-1))\) when \(r-1>W\). These are bounds on logarithms, without any assumption about artificial gaps between neighboring banks.

## 2. Fit the alternating sieve to that budget

Write \(\delta=1-e^{-a}>0\), so \(\alpha_i\ge\delta\). Choose an integer \(s>W\) large enough that
\[
 e^{C_0+2aW}\sum_{g\ge s}(8g+1)e^{-ag}\le\tfrac12.
\]
Omit the \(s\) latest banks (or all if there are fewer). Also omit any earlier bank with \(\lambda_i>g=r-i\); its exact nonempty probability is at least \(1-e^{-g}\). These omissions cost at most a constant in the Haar product:
\[
 \prod_{\text{omitted }i}\alpha_i^{-1}\le
 \delta^{-s}\prod_{g\ge s}(1-e^{-g})^{-1}<\infty.
\]

In retained bank \(i\), use odd degree \(L_i=8g+1\). If \(N_i(n)\) counts its matching tags, the odd Bonferroni polynomial
\[
 U_i(n)=\sum_{\ell=1}^{L_i}(-1)^{\ell+1}\binom{N_i(n)}{\ell}
\]
is nonnegative and at least \(\mathbf1_{N_i(n)>0}\). The next even truncation is a lower bound, so under Haar
\[
 0\le \mathbb E U_i-\alpha_i
 \le \mathbb E\binom{N_i}{L_i+1}
 \le \frac{\lambda_i^{L_i+1}}{(L_i+1)!}
 \le (e/8)^{8g+2}.
\]
The last bound uses \(\lambda_i\le g\) and \(k!\ge(k/e)^k\). Disjoint prime supports give independence across banks. The omitted-factor bound and convergence of \(\sum_{g\ge s}(e/8)^{8g+2}/\delta\) give
\[
 \mathbb E\prod_{\text{retained }i} U_i \le C_1(a,W)\beta.
\]

For the integer average, expanding the polynomial product chooses at most \(L_i\) distinct tags from each retained bank. Distinct selections give distinct moduli by unique factorization, since each prime is used only once. Each term has coefficient \(+1\) or \(-1\) and is one CRT residue cylinder. All selected products are at most \(\prod_iY_i^{L_i}\le X^{1/2}\), by (1) and the choice of \(s\). There are therefore at most \(X^{1/2}\) different terms; each cylinder count differs from its Haar mass times \(X\) by at most 1. The empty product is allowed and obeys the same bound. The fraction of activated hits is thus at most \(C_1\beta+X^{-1/2}\) whenever there are hits. For bounded \(r\), \(X^{-1/2}\le1\le\delta^{-r}\beta\) is enough. For unbounded \(r\), the doubly exponential cutoff from (1) gives \(X^{-1/2}\ll_{a,W}\delta^r\le C_2(a,W)\beta\). This proves the uniform bound. Simply truncating all banks at the same degree would not give a uniformly bounded ratio to the true Haar mass; the high precision afforded by earlier scales matters.

## 3. Infinite union and a strict example

Write \(\beta_j\) for block Haar masses. If they are summable, the uniform bound controls the integer tail, and the union bound controls the Haar tail. Every finite union has the corresponding natural density by periodicity and eventual activation. If \(\sum_j\beta_j\) diverges, disjoint block prime supports imply \(\prod_j(1-\beta_j)=0\); finite unions then force integer lower density one. Both cases give the stated density.

Arrange all banks successively in prime order, taking each with \(\lambda_i\in[1,1+r^{-2}]\) in a block of rank \(r\), and all primes \(>r^2\). This is possible by the divergence of the prime reciprocal sum. Blocks with unbounded ranks then have \(\beta\) exponentially small in their rank, while every fractional divisor-face cover of each block has cost at least 1: sample a formal transversal by probabilities \(1/(\lambda_i q)\) in each bank and take expectations in the cover inequalities. Each subface occurs with probability at most its reciprocal-product bill. Labels are arbitrary, including nonzero residues varying between primes. Thus the bound treats an example where the [fractional-cover approach](erdos25_sprinkled_tag_threshold_erdos_20261210.md) cannot give small block costs, rather than rephrasing a successful cover.

**Open direction.** For unboundedly interleaved banks, the geometric budget (1) can fail. The useful missing input is a replacement that compares the finite-integer probability of all activated bank hits with their exact Haar probability, not merely with an exponential bound whose base can differ.
