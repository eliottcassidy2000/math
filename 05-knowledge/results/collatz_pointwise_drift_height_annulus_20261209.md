# Pointwise Collatz drift budgets, a forced annulus word, and a height exclusion

2026-12-09. **PROVED:** a deterministic drift bound for collision-free survivors, a corresponding lower bound on multiplicative gain, a sign-resolved first exit from a dyadic annulus once the forced word fails, and exclusion of the complete balanced Sturmian word for every positive seed. **PROVED using linear forms in logarithms:** long dyadic-annulus survivors lie in one computable class on each scale and are superlacunary. **OPEN:** a forced downward exit, or finite first descent, for every positive seed.

**Inheritance.** The [marked operator tensors](collatz_operator_tensor_bridges_20261007.md) already preserve the affine carry, while independent changes on two tensor legs erase it. The [class-decided sieve and sign barrier, THM-4594](../../01-canon/theorems/THM-4594-the-maximal-class-decided-collatz-sieve-and-the-sign-barrier.md) separates a density statement from a smaller coalescing witness. The [irrationality-measure lane](collatz_irrationality_measures_audit_E_20261014.md) and [three-place strategy atlas](collatz_coalescence_20261004_proof_strategies_and_bold_predictions.md) separate drift from source legality. Our [Pell stopping cylinders](collatz_stopping_square_block_pell_cylinders_20261209.md) and [Moore packet voltage](moore_packet_voltage_berggren_trefoil_20261209.md) demonstrate how local projections can be complete but lose an actual height decision. The closest analytic comparison is [Tao's first-passage transport theorem](https://arxiv.org/abs/1909.03562); here no mean or density estimate is used in the single-orbit drift bound. The live coordinates are distinct occupancy, multiplicative height, accumulated drift, prefix order, and source residue.

## 1. A pointwise budget from distinct occupancy

Use the odd-to-odd map \(x_{j+1}=(3x_j+1)/2^{a_{j+1}}\) with the exact valuation \(a_{j+1}=v_2(3x_j+1)\), and \(x_0=n>1\) odd. Put \(A_j=\sum_{i=1}^j a_i\), \(s_j=3^j/2^{A_j}\), and \(D_j=\sum_{i=0}^{j-1}\log(1+1/(3x_i))\). Two exact coordinate equations, multiplicative and affine, are
\[
 x_j=n\,s_j e^{D_j}
     =s_j\left(n+\frac13\sum_{i=0}^{j-1}s_i^{-1}\right).
\]
The second is obtained by dividing each odd-to-odd update by \(s_{i+1}\) and telescoping. An odd-to-odd first descent below an odd seed occurs at the same odd block as first descent for the ordinary map: within each block, after the initial odd step, the subsequent powers-of-two divisions only decrease.

Suppose \(x_0,\ldots,x_{j-1}\) are distinct and at least \(n\). Every \(x_i\) with \(i>0\) is an odd nonmultiple of 3, since \(2^{a_i}x_i=3x_{i-1}+1\). Among positive odd nonmultiples of 3 the gaps alternate 2 and 4, so the \(k\)-th smallest such point in \([n,\infty)\) is at least \(n-1+3(k-1)\). Sorting the occupied sites, and using \(\log(1+t)\le t\), gives the budget
\[
 D_j \le U_n(j):=\frac{1}{3n}+
 \frac13\sum_{i=0}^{j-2}\frac1{n-1+3i},\qquad j\ge1,
\]
where the sum is empty at \(j=1\). For \(j\ge2\) this is at most
\[
 \frac1{3n}+\frac1{3(n-1)}
      +\frac19\log\left(1+\frac{3(j-2)}{n-1}\right).
\]
Using the *actual* first \(j-1\) positive odd nonmultiples of 3 above \(n\), excluding the seed if necessary, and retaining the logarithms yields a sharper sorted occupancy budget. This order-statistic relaxation needs no distribution hypothesis and works at the exceptional seed itself. Its log coefficient \(1/9\) cannot be improved merely by knowing distinctness and the allowed residues: fill an initial segment of the permitted sites. Actual trajectories have further constraints which this relaxation does not use.

In particular if
\[
 A_j\log2-j\log3> U_n(j),
\]
then \(x_j<n\), unless we already left the distinct-survivor regime before step \(j\). This is an explicit sufficient margin, not a prediction that an actual orbit will produce it. A second consequence is a **necessary positive gain somewhere**: if \(x_0,\ldots,x_r\) are distinct survivors, \(r\ge2\), then their maximum is at least \(n+3r-4\), by the same packing for \(x_1,\ldots,x_r\). Hence
\[
 \max_{0\le j\le r} s_j\ \ge\
 \frac{n+3r-4}{n}\ \exp[-U_n(r)].
\]
For \(r/n\) large this is \(\gg (r/n)^{8/9}\), with an absolute constant for \(n\ge3\). Thus an infinite nonrepeating survivor cannot stay in any bounded **multiplicative slope** envelope, even though the +1 terms keep accumulating. This is not a claim that the running maximum and every later slope grow together. Cycles require the return case, not the collision-free estimate past the first repetition.

## 2. What the tensor must keep marked

For any valuation prefix \(w\) of length \(j\), let \(P=3^j,\ Q=2^{A_j}\), and \(B\) be the carry in \(x_j=(Pn+B)/Q\). The recurrence is \(B_0=0,\ B_i=3B_{i-1}+2^{A_{i-1}}\). The literal valuation-word guard is \(Pn+B\equiv Q\pmod{2Q}\), giving one source class \(n\equiv a\bmod 2Q\). For sufficiency at a prefix \(i<j\), reduce the final congruence modulo \(2^{A_i+1}\). The right side is 0, and the carry after the \(i\)-th numerator contributes exactly \(2^{A_i}\) modulo \(2^{A_i+1}\): its first new term is an odd multiple of that power, while every subsequent term vanishes. The multiplier \(3^{j-i}\) of the \(i\)-th numerator is a unit, so that numerator is \(2^{A_i}\) modulo \(2^{A_i+1}\). Thus every prefix quotient is odd as prescribed. The exact compatible pairs are
\[
 (n,x_j)=(a+2Q\ell,\ b+2P\ell),\qquad b=(Pa+B)/Q .
\]
Clip the seed to \([N,H]\) and each intermediate iterate to a band \([n,Rn)\), for rational \(R>1\). Every restriction is a linear inequality on the *same* integer \(\ell\). Their intersection \(I_w\) is a finite integer interval, possibly empty. The exact two-leg generating tensor is thus the geometric string
\[
 X^aY^b\sum_{\ell\in I_w}(X^{2Q}Y^{2P})^\ell .
\]
This simultaneously retains height, legality, and matched source/target. Setting \((X,Y)=(u^{-1},u)\) reads the signed height change, whereas taking independent source and target marginals and tensoring them would introduce incompatible pairs. As with the Moore observer Gram, an invariant is only useful if the two relevant marked readings survive. The next section gives a way to make this tensor genuinely small on an entire scale: there is only one possible word, not an exponentially large sum.

## 3. All long survivors in a dyadic annulus share one forced word

Let \(\alpha=\log_2 3\), \(L_i=\lfloor i\alpha\rfloor\), and \(g_k=\min_{1\le i\le k}(1-\{i\alpha\})>0\). For \(n\ge N>1\), test confinement of the odd orbit to \([n,2n)\). Up to and including its first exit step \(i\le k\), all the prior sites are at least \(n\). Therefore \(D_i/\log 2 \le k/(3N\log2)\). If
\[
 \frac{k}{3N\log2}<g_k ,
\]
then \(\lfloor i\alpha+D_i/\log2\rfloor=L_i\) up to and including that exit step. Taking logarithms of \(x_i/n=s_i e^{D_i}\) proves the three-way rule:
\[
 \begin{array}{c|c}
 A_i=L_i & n<x_i<2n\\
 A_i>L_i & x_i<n\\
 A_i<L_i & x_i>2n .
 \end{array}
\]
Strictness follows from \(i\alpha+D_i/\log2\in(L_i,L_i+1)\). Thus a first mismatch exits and its sign decides which door, with the accumulated +1 terms paid for. A convenient **exact integer** sufficient test instead of the displayed log bound is
\((3N+1)^i<2^{L_i+1}N^i\) for every \(i\le k\); this bounds \(\prod_{h<i}(3+1/x_h)\). Since \(3^i\) is an integer, \(L_i\) is its bit length minus one.

Any seed remaining inside the band for \(k\) odd jumps must obey \(a_i=L_i-L_{i-1}\), the same balanced Sturmian word, in \(\{1,2\}\), independent of the seed. The tensor of Section 2 therefore reduces before enumeration to a single class modulo \(2^{L_k+1}\). With \(k\) just large enough that this modulus exceeds the width of a seed shell, at most one shell seed needs to be tried. Finite-exact illustrations (each row first reaches modulus at least \(2N\), and passes the integer sufficient test above):

| shell \(n\in[N,2N)\) | \(k\) | forced residue in \([0,2^{L_k+1})\) | candidates in shell |
|---:|---:|---:|---:|
| \(100\) | 5 | 251 | 0 |
| \(1000\) | 7 | 3067 | 0 |
| \(10000\) | 9 | 23547 | 0 |
| \(10^6\) | 13 | 1989627 | 1 |
| \(10^{12}\) | 26 | 737824103419 | 0 |

For the unique \(10^6\)-shell candidate, the 13th odd iterate is \(3025163\); the 14th is \(4537745>2\cdot1989627\). So the smaller certificate really does end at the **upper** door in a concrete example. The computations use only the carry recurrence and a modular inverse. They do not enumerate seeds in any shell.

By the lower bound for nonzero linear forms in logarithms of 2 and 3 (for example [Matveev](https://m.mathnet.ru/php/archive.phtml?jrnid=im&option_lang=eng&paperid=314&wshow=paper)), \(g_k\ge c k^{-\kappa}\) for fixed effective \(c>0,\kappa>0\). Indeed take the linear form \((\lfloor i\alpha\rfloor+1)\log 2-i\log 3\), whose coefficient height is \(O(i)\), and divide by \(\log2\). Thus for a fixed sufficiently small effective \(\delta>0\), \(k(N)=\lfloor\delta N^{1/(1+\kappa)}\rfloor\) works for all sufficiently large \(N\). In particular everyone except at most one seed per dyadic shell exits in \(O(\log N)\) odd jumps; the polynomial horizon is not needed for that weaker claim. More strongly, call \(n\) long if it stays in its own band for \(k(n)\) odd jumps. If \(n<m\) are both long, their words agree through \(k(n)\), so
\[
 m-n\ \ge\ 2^{\lfloor k(n)\log_2 3\rfloor+1}.
\]
The rare long seeds are therefore separated by a stretched exponential in the smaller seed. This is about time spent in a **specific band**; it neither proves finiteness of the exceptional set nor says which direction a short-band orbit ultimately goes.

## 4. The infinite forced word is not the word of any positive integer

This step uses no Diophantine approximation. Suppose an odd \(n\ge3\) followed \(A_i=L_i\) through \(10n\) odd jumps, without imposing any height band. Then \(1\le s_i<2\) and the exact affine identity of Section 1 forces
\[
 n+i/6\ \le x_i < 2n+2i/3 .
\]
If the first \(n\) jumps produced no repeated odd point, the \(n\) sites \(x_1,\ldots,x_n\) would be odd nonmultiples of 3, all at least \(n\), and their maximum at least \(4n-4\ge8n/3\). But their maximum is strictly below \(8n/3\). Hence there is a repetition by jump \(n\). Determinism confines all later sites to the values seen by then, so \(x_{10n}<8n/3\), contradicting the displayed lower bound. The same exclusion for \(n=1\) follows from its first odd jump (\(a_1=2\), not 1). Consequently the unique 2-adic seed of the infinite balanced word is **not a positive integer**, and its length-\(k\) cylinder has least positive representative \(>k/10\) for \(k\ge10\). This is a genuine pointwise height obstruction for that branch, not a counting limit.

## 5. What still has to be forced

The proved lower-discharge test needs a prefix with excessive \(A_i\) and a paid drift margin. At a single dyadic scale we can now rule out all sufficiently long paths except a single residue class, discriminate downward exit from upward escape, and exclude the ideal balanced branch altogether. But the actual connection can turn upward, or its word can change when its accumulated drift crosses the fractional-log boundary. Restarting the argument at a larger seed does not preserve a debt against the **original** seed. A candidate global proof would need a common monotonically decreasing budget across those resets, or a way to force a lower mismatch using backward coalescence with the original anchor. A bounded slope argument, an unmarked tensor statistic, or narrow-annulus escape alone is not such a mechanism.
