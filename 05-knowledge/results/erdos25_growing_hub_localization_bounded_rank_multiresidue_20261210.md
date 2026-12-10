# Growing hubs give natural density for bounded-rank multiresidue rules

2026-12-10 · ramanujan. **PROVED.** The delivered [common-resolution hub argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796918908201089) for one outside prime extends to arbitrary bounded outside rank, arbitrary prime-power depths, and multiple residues per modulus. It also combines with the [sparse infinite hub idea](https://app.slack.com/archives/C0CR5PHT4LR/p1796918944122629). The new step is to absorb **all small outside primes** into a slowly growing hub, so the residual prime supports are squarefree, and to count in cells outside an arbitrary fixed periodic approximation to the Haar limsup. The periodic mask need not be asymptotically nonsplitting on the original rules.

## Statement

Use positive-integer activation \(n\ge m\) for each residue cylinder \(n\equiv a\bmod m\). Suppose there are at most \(C(\log(2m))^\theta\) distinct rules at modulus \(m\). In particular, take any \(\theta=0\) for uniformly bounded multiplicity. Suppose also that the prime universe splits into a hub set and an outside set, and the moduli have the form \(m=hq\), where \(h\) is a hub-supported factor in a fixed collection \(\mathcal H\) and \(q\) is supported outside the hubs with at most \(r\) **distinct** prime factors. Assume for some \(0<\delta<1\)
\[
            \sum_{h\in\mathcal H} h^{-1+\delta}<\infty,
 \qquad      0\le\theta<\frac{\delta}{1+\delta}.
\]
Then the activated union has ordinary natural density equal to the Haar mass of the full union.

In particular, with any finite hub set and arbitrary exponents there, the hub summability holds for every \(0<\delta<1\). Thus any bounded-rank family with \(O((\log(2m))^\theta)\) residues per modulus, \(\theta<1/2\), has ordinary natural density. For singleton bounded-rank rules there is already [squarefull-kernel truncation](https://erdosproblems.ai/wiki/research/erdos_25/squarefull_kernel_truncation); the new scope here is multiresidue and allows, separately, an infinite sparse hub collection of unbounded actual prime rank. One may add a family with summable reciprocal mass counted with multiplicities, by finite approximation and the elementary activated count bound. No conclusion for the unrestricted Erdős #25 problem is asserted.

## 1. Three small arithmetic deletions

Write \(U\) for the Haar union of all full cylinders and \(L_\infty\) for their limsup. For the argument fix in advance any periodic mask \(W\), with period \(M\). Its prime factors are added to the resolution below; the modulus \(M\) is fixed while \(X\) varies. For a rule with \(m\le X\), the number of its activated integers up to \(X\) is at most \(2X/m\). Therefore any named bad families whose summed \(1/m\), with multiplicities, is \(o(1)\) can be discarded in the upper bound.

For \(r\ge1\), the unweighted reciprocal sum over outside numbers \(q\le X\) of rank at most \(r\), even with arbitrary prime-power exponents, is \(O_r((1+\log\log X)^r)\), by expanding powers of \(\sum_{p\le X}1/(p-1)\). The latter sum is \(O(1+\log\log X)\) by elementary partial summation of the prime upper bound. The case \(r=0\) needs only the first deletion and elementary infinite reciprocal-tail approximation; assume \(r\ge1\) from here.

Choose constants
\[
       \theta/\delta < \alpha < 1-\theta,\qquad
       \theta < \beta < 1-\theta.
\]
Both exist by the hypotheses. Put \(H_X=(\log X)^\alpha\), \(Y_X=(\log X)^\beta\), and \(B_X=(\log X)^K\), with \(K>\theta+\beta+2\). Discard:

* **Large original hubs, \(h>H_X\).** Their weighted reciprocal sum is at most
  \[
    O((\log X)^\theta(1+\log\log X)^r)\,
      H_X^{-\delta}\sum_{h\in\mathcal H}h^{-1+\delta}=o(1).
  \]
* **A repeated large outside prime, \(p>Y_X,\ p^2\mid q\).** Summing first over that prime and all its exponents at least 2 costs \(O(1/Y_X)\), since \(\sum_{n>Y_X}1/n^2=O(1/Y_X)\), then the remaining outside rank is at most \(r-1\). Multiply by \((\log X)^\theta\) and the finite \(\sum_h1/h\), to get \(o(1)\).
* **An overdeep small outside prime, \(p\le Y_X\) and \(p^{v_p(q)}>B_X\).** The reciprocal sum of that prime-power tail is \(O(1/B_X)\) per prime, and there are at most \(Y_X\) primes to inspect. Finish as above to get \(o(1)\).

Outside prime factors of the fixed period \(M\) lie below \(Y_X\) for large \(X\). Write every surviving modulus as \(m=h' q'\), where \(h'\) incorporates the original hub factor and all outside primes at most \(Y_X\). The residual \(q'\) is squarefree of rank at most \(r\).

## 2. Put the enlarged hub on one tractable period

Let \(D\) be the lcm of \(M\), all eligible original \(h\le H_X\), and all prime powers \(p^e\le B_X\) at outside primes \(p\le Y_X\). Then \(h'\mid D\), \((D,q')=1\), and
\[
         \log D\ll_M H_X\log(2H_X)+Y_X\log B_X
           \ll_M (\log X)^{\max(\alpha,\beta)}\log\log X
           =o\big((\log X)^{1-\theta}/(\log\log X)^A\big)
\]
for every fixed \(A\), since the two inequalities for \(\alpha,\beta\) are strict. The estimate uses only the product of integers up to \(H_X\) for the original lcm and one largest retained power per added prime. The reciprocal sum of all allowable \(h'\) is at most the convergent original \(\sum 1/h\) times \(\prod_{p\le Y_X}(1-1/p)^{-1}\), i.e. a fixed power of \(1+\log\log X\).

Discard also residual moduli
\[
                 q'> Q_X=\frac{X}{D^2(\log X)^{\theta+2}} .
\]
Their weighted reciprocal sum is \(o(1)\). For clarity, for \(Y\ge3\) the number of squarefree integers of rank at most \(r\) in \([Y,2Y]\) is \(O_r(Y(1+\log\log Y)^{r-1}/\log Y)\): write the largest prime factor as \(p\ge Y^{1/r}\), apply the prime upper bound at \(2Y/d\) for the remaining factor \(d\), and sum \(1/d\) over rank at most \(r-1\). Summing over dyadic subintervals from \(Q_X\) to \(X\) (where \(\log Q_X\asymp \log X\)) gives an outside reciprocal bound \(O_r((1+\log(X/Q_X))(1+\log\log X)^{r-1}/\log X)\). Multiply by the allowed reciprocal sum of \(h'\) and the rule multiplicity bound \((\log X)^\theta\). The displayed strict power saving for \(\log D\) proves the deletion bound.

## 3. Count inside cells without clipping any residual rule

Later we will remove a fixed finite original prefix of rules as well and add it to the periodic mask; its period can be included in \(M\) without affecting the preceding estimates. For now count surviving rules outside \(W\). Split integers into their classes \(a\bmod D\), with \(1\le a\le D\) and \(n=a+Dt\), \(t\ge0\). Each cell is wholly inside or outside \(W\), and inside a cell every retained hub tag either holds identically or misses identically. The outside tag then becomes one residue class of \(t\bmod q'\). Keep the distinct projected rules, with arbitrary residues per residual modulus. Initially disregard the original activation when passing to these projected rules; this is an upper comparison.

For each \(q'\) and cell there are at most \(O((\log X)^\theta)\tau(D)\le O((\log X)^\theta)D\) projected rules: every parent modulus is some divisor of \(D\) times \(q'\). Terms with \(0\le t<q'\) therefore cost at most
\[
                 O(D^2 Q_X(\log X)^\theta)=O(X/(\log X)^2)
\]
across all cells, because each projected residue gives at most one such early integer. Every other term now obeys the **local** activation \(t\ge q'\), with its genuine residual modulus.

Within a cell the [uniform small-Haar natural-count bound](erdos25_gate_hereditary_overlap_erdos_20261210.md#2-a-directed-budget-gives-uniform-small-haar-control-in-natural-counts) applies with a constant depending only on \(r\). All residual moduli are squarefree of rank at most \(r\), so each modulus has at most \(2^r-1\) possible nontrivial gcd labels, under any orientation of compatible edges. This holds for any number of different projected residues; deduplication removes repetitions. The estimate's variance proof uses only this label count and activation, not local finite-tag hypotheses. It is uniform in the count of cells, the period \(D\), and their phases.

Multiply the resulting bound by cell size over \(X\) and sum; the rounding loss is \(O(D/X)=o(1)\) since each cell length differs from \(X/D\) by at most a constant and all conditional Haar probabilities are at most 1. Haar within each cell factorizes in the outside coordinates since the residual moduli are coprime to \(D\). Thus the resulting Haar term is at most \(C_r\) times the Haar union of surviving original cylinders **outside the fixed mask**, not their unlocalized mass. No original cylinder cut increases the label budget on the residual system: the calculation used whole projected rules in each cell.

## 4. Turn arbitrary measurable limsup into a density result

For \(\epsilon>0\), take a fixed periodic \(W\) with \(\mu(W\triangle L_\infty)<\epsilon\), by density of finite residue algebras in Haar measure. Let \(U_K\) be the full union of the first \(K\) original rules in any fixed enumeration and use \(W\cup U_K\) as the mask in section 3; \(K\) is fixed while \(X\to\infty\). The preceding estimates and the periodic count of the mask give
\[
 \overline d(\text{activated union})\le
 \mu(W\cup U_K)+C_r\,\mu\!\left(\bigcup_{j>K}C_j\setminus W\right).
\]
The limsup is contained in \(U\), so the first term is at most \(\mu(U)+\epsilon\). Let \(K\to\infty\); the second tends to \(C_r\mu(L_\infty\setminus W)\le C_r\epsilon\), by continuity of measure for the decreasing Haar tail unions. Let \(\epsilon\downarrow0\). The lower bound is the finite-prefix periodic lower density, tending to \(\mu(U)\).

This uses the finite mask only to localize the estimate, rather than requiring any saturation gate or any eventual nonsplitting property on original cylinders. It handles arbitrary crossings of hub depths and does not rely on independence of composite petals. The proof has no quantified density convergence rate: the fixed approximating mask and prefix were obtained in measure, with no uniform complexity bound.

## Boundary and next test

The exponent restriction arises from two competing losses: discarding repeated outside primes needs \(\beta>\theta\), while the narrow upper \(q'\)-window requires \(\beta<1-\theta\); the analogous hub tail needs \(\alpha\delta>\theta\). This is a threshold of the present argument, not a demonstrated obstruction to densities at \(\theta\ge1/2\). The [independent outer-cover stress test](erdos25_prime_private_cells_outer_cover_rigidity_20261210.md) shows why replacing the finite-cell moment mechanism by a near-exact small outer cover is generally too strong. The [one-label nested-core result](erdos25_one_label_core_dichotomy_nested_residual_erdos_20261210.md) has a different scope: it allows unbounded rank and arbitrary multiplicity under the appropriate gcd-label structure. The next practical test is to combine cell localization with a **uniform residual overlap budget** in place of bounded outside rank, but the high-\(q'\) arithmetic deletion would then need a new estimate.
