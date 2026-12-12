# Joint lifetimes of fixed prime witnesses have a product Pareto tail

2026-12-12 · **PROVED**, in the independent \(b\)-ban recipe model associated with the prime-only obstruction for Erdős #25. This is a statement about finitely many fixed witnesses, not the simultaneous mass of all integers.

Use the [random prime-witness bank](https://github.com/eliottcassidy2000/math/commit/0f4eb2eecd40e67bbabe44c48e38195df1eed83f): ignore primes \(\le2b+1\), and let each accepted prime \(p\) ban a uniform independently prescribed \(b\)-set of its nonzero residues. Fix distinct eligible primes \(q_1,\ldots,q_k\). Let \(\tau_i\) be the first cutoff that bans \(q_i\), allowing a ban before \(q_i\) arrives. Suppose joint survival through a fixed cutoff \(R>\max q_i\) is possible. Choose \(R>b+k+2\) as well. For fixed \(x_i>0\) set \(\log\log X_i=x_i U\), where \(U\to\infty\). There is a constant \(C_{\bf q}>0\), independent of all the \(x_i\), such that
\[
 \Pr(\tau_i>X_i,\ 1\le i\le k)
       \sim \frac{C_{\bf q}}{(bU)^k\,\prod_i x_i}.
\]
If joint survival through \(R\) is impossible this probability is identically zero. In particular, given that **all** \(k\) witnesses have survived to log-log time \(U\), their eventual log-log death times divided by \(U\) converge jointly to independent Pareto variables with survival \(1/x\) for \(x\ge1\). The witnesses do not have independent histories; independence holds for this scaled conditional tail.

## First control sufficiently high moments of the reciprocal clock

Write \(\alpha_p=1-b/(p-1)\), \(W(X)=\prod_{p\le X,\mathrm{accepted}}\alpha_p^{-1}\), \(w_p=b/(p-1-b)\), and \(Y_p=\mathbf1_{p\text{ accepted}}W(p-)\). As in the one-target likelihood identity, \(\mathbb E Y_p=1\) and \(W(X)=1+\sum_{p\le X}w_pY_p\). Thus \(\mathbb E W=b\log\log X+O_b(1)\).

For clarity, a short-intersection argument yields the stronger bound needed to use this clock on rare events: for every fixed \(p_0<\infty\),
\[
 \sup_{X\ge3}\|W(X)-b\log\log X\|_{L^{p_0}}<\infty.
\]
Here is the uniform estimate behind it. Set \(U=\log\log X\), \(Z=\exp(\exp(U/2))\), expose recipes through \(H=U^B\), and write \(\Delta=1/W(H)\). The retained conditional mean of \(W(X)-W(Z)\) is \(\sum_{Z<p\le X}w_p+O_{b,B,A}(U^{-A})\) for any fixed \(A\). To see this, expand the allowed-prime constraints from the head by Bonferroni to consecutive depths \(J,J+1\), with \(J=\lceil\log U\rceil\). Their relative density errors are bounded by \((\sum_{p\le H} b/(p-1))^{J+1}/(J+1)!\) (the sum includes only eligible primes), smaller than any fixed inverse power of \(U\). Every intersection has modulus at most \(H^{J+1}=\exp(O_B((\log U)^2))\), and the total number of intersection residue classes is at most \((1+bH)^{J+1}\). Both are negligible on the Siegel–Walfisz scale because \(\log Z=\exp(U/2)\). Thus the harmonic prime sum in the allowed classes equals \(\Delta\sum w_p\) to arbitrary inverse-power accuracy, even after dividing by \(\Delta\), since \(1/\Delta=W(H)\ll_b\log\log H\) by the deterministic bound.

The two-prime likelihood inequality in the [quantitative prime-clock note](https://github.com/eliottcassidy2000/math/commit/0f4eb2eecd40e67bbabe44c48e38195df1eed83f) gives the conditional late-block variance bound
\[
 O_b\!\left(\Delta^{-1}U^2/H\right)+O_{b,B,A}(U^{-A}).
\]
Indeed, for the excess divisors \(d>1\) of the prime difference, drop head admissibility on the second prime and use Brun–Titchmarsh just modulo \(d\) for \(d\le R'^{1/4}\) on its dyadic block \(R'\). The factor sum is \(O_b(1/H)\) from \(\sum_{\ell>H}1/(\ell(\ell-1))\) over primes. The first-prime count retains the factor \(\Delta\), and the likelihood normalization costs \(\Delta^{-2}\). Large \(d\) and diagonal terms are exponentially small in \(U\) as in that note. All progression steps use reduced residue classes, with [the classical Siegel–Walfisz and Brun–Titchmarsh estimates](https://repository.hku.hk/bitstream/10722/139347/1/content.pdf).

By increasing \(B\), the centered late increment therefore has \(L^2\) norm \(O(U^{-A})\) for any desired \(A\). Its deterministic norm is \(O_b(U)\) by the [pathwise ceiling](https://github.com/eliottcassidy2000/math/commit/78d425868f2e615d08cdd652e3ef850ca3d8f4ec), so interpolation gives the same arbitrary inverse-power decay in any fixed \(L^{p_0}\) (increase \(B\) once more). Telescoping the centered increments over \(U,U/2,U/4,\ldots\) proves the uniform moment bound. We need this high-moment estimate: a mere \(L^2\) bound on the centered clock need not permit replacing \(W\) inside a \(U^{-k}\)-probability event.

## Force all deadlines, then remove the likelihood weights

Condition on any whole history through \(R\) on which every target is alive. At an accepted \(p>R\), force its recipe to spare precisely those targets whose deadlines \(X_i\) have not passed. Because \(p>\max q_i\), their residues are distinct and nonzero. With \(j\) active targets the probability of the forced choice in an unrestricted recipe is
\[
 A_{p,j}=\binom{p-1-j}{b}\big/\binom{p-1}{b}.
\]
Thus in the exact change of law, multiplying the original event by \(\prod_iW(X_i)\) leaves the head contribution \(W(R)^k\) and the product of \(A_{p,j}/\alpha_p^j\) over activated post-head primes. For fixed \(b,k\) each ratio is positive and \(1+O_{b,k}(p^{-2})\), uniformly for \(j\le k\); this follows by writing the binomial ratio as a product over its \(b\) draws. Every tail beyond a large finite prime is uniformly \(1+O_{b,k}(1/\text{tail cutoff})\). On every fixed initial segment, forcing until the \(k\) varying deadlines eventually agrees with forcing the same \(k\) targets forever. It follows that
\[
 \mathbb E\!\left[\mathbf1_{\{\tau_i>X_i\ \forall i\}}\prod_iW(X_i)\right]
         \longrightarrow C_{\bf q}.
\]
Explicitly, \(C_{\bf q}\) is the expectation over joint-live heads of \(W(R)^k\) times the tilted expectation of the infinite ratio product when all \(k\) are forced forever (zero for nonlive heads). Positivity and independence from the deadlines follow at once.

Finally the high-moment bound lets us compare \(W(X_i)\) with \(b x_i U\) simultaneously. Outside an event of probability \(o(U^{-k})\), the differences are all \(O(U^{1/2})\), by Markov with \(p_0>2k+2\). The product on the exceptional event is \(O(U^k)\) by the pathwise ceiling, so contributes \(o(1)\) to the likelihood expectation. On its complement it is \((bU)^k\prod_i x_i(1+o(1))\) uniformly. This proves the joint tail formula; taking its ratio to the same statement with all \(x_i=1\) proves the conditional independence assertion.

## Independent archive bridges

* [Marked Frobenius lifetimes](https://github.com/eliottcassidy2000/math/commit/cf6dbae0a2893c8338fe8d0fe88155919ffd193a): separate which marked object survives from the number still present. Here each target has its own deadline, and the leading fixed-head constant cancels only after conditioning on the whole cohort.
* [Ferrers reservoirs](https://github.com/eliottcassidy2000/math/commit/d99eff80d88c6a15d8eecd3ee644013418cbf779): an error must be controlled relative to the mass of the surviving reservoir. Here high moments keep a rare \(U^{-k}\) event from being dominated by atypical clock values.
* [Bridge telescoping in directed quotient paths](https://github.com/eliottcassidy2000/math/commit/82889f3828703a6153b32a86bae457c1f5358195): move normalization factors with the actual local transitions. Here after each deadline only its own factor leaves the product, and the remaining likelihood discrepancy is summable. No composite-sieve or global arithmetic-gluing assertion is implied.
