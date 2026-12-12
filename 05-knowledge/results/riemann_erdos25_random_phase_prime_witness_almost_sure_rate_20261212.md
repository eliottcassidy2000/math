# A quantitative all-cutoff law for the random prime-witness bank

2026-12-12 · **PROVED** for the random prime-only obstruction model of Erdős #25, not the composite cofactor problem.

Fix \(b\ge1\). Ignore primes at most \(2b+1\). At each other prime, independently pick a uniform \(b\)-set of nonzero residues. Process primes in increasing order, accepting a prime iff it avoids the bans of all earlier accepted primes, and activating only accepted recipes. Write \(S(X)\) for the accepted reciprocal mass and
\[
 W(X)=\prod_{p\le X,\ {\rm accepted}}\Bigl(1-\frac{b}{p-1}\Bigr)^{-1},
 \qquad U=\log\log X .
\]
Then
\[
 \mathbb E\!\left[\left(\frac{W(X)}{bU}-1\right)^2\right]
       \ll_b U^{-2/3}.
\]
In particular, for every \(0<\epsilon<2/9\), almost surely at all sufficiently large real cutoffs,
\[
 S(X)=\frac{\log\log\log X}{b}
       +\frac{\log (b/\kappa_\infty)}{b}
       +O_{b,\epsilon,\omega}\big((\log\log X)^{-\epsilon}\big),
 \qquad
 \kappa_\infty=\prod_{p\ {\rm accepted}}
       \frac{\exp(-b/p)}{1-b/(p-1)}.
\]
This optimizes the head size in the moving-head second-moment argument and supplies an almost-sure rate, beyond [subsequence sharpness from the forced-survival law](https://github.com/eliottcassidy2000/math/commit/eb003c2987d12568478ff3cb701b6acfa7ab6fc2).

## Forced survival at one or two primes

Condition on all recipes through \(H\). Let \(M=\prod_{p\le H}p\), let \(A_H\) be the allowed reduced classes modulo \(M\), and let \(\Delta=|A_H|/\varphi(M)=W(H)^{-1}\). For a prime \(q>H\), put \(Y_q=\mathbf1_{q\ {\rm accepted}}W(q-)\). If \(q\bmod M\) is not allowed then \(Y_q=0\); otherwise \(\mathbb E(Y_q\mid H)=1/\Delta\). Indeed, in [the forced-survival law](https://github.com/eliottcassidy2000/math/commit/eb003c2987d12568478ff3cb701b6acfa7ab6fc2) each actually activated recipe after \(H\) is drawn uniformly conditional on sparing \(q\); the likelihood factors exactly cancel the post-head part of \(W(q-)\).

For allowed primes \(q<r\), force both until \(q\), then force just \(r\) (including at \(q\)'s recipe). For any activated \(p<q\) whose two residues are distinct, the likelihood ratio after multiplying by the two normalizations is at most one: missing two prescribed distinct residues without replacement is no more likely than the product of the separate probabilities. When the residues coincide, the ratio is \((1-b/(p-1))^{-1}\le1+C_b/p\). The single-forcing part cancels exactly. Therefore
\[
 \mathbb E(Y_qY_r\mid H)\le
   \Delta^{-2}\prod_{\substack{p>H\\p\mid r-q}}(1+C_b/p).
\]
The product can harmlessly include all prime factors above \(H\), not merely activated primes below \(q\). This is the useful two-prime likelihood bound.

## Uniform growing head and the pair average

Set \(H=\lfloor U^{2/3}\rfloor\) and \(\log\log Z=K H\) for a sufficiently large absolute \(K\); \(Z<X\) eventually. Chebyshev's bound gives \(\log M\ll H\), so choose \(K\) to ensure \(M\le(\log Z)^{1/2}\). The [uniform progression estimates](https://repository.hku.hk/bitstream/10722/139347/1/content.pdf) used below are Siegel–Walfisz for the main term and Brun–Titchmarsh for the pair error. Put \(w_q=b/(q-1-b)\) and \(V=\sum_{Z<q\le X} w_qY_q\). This is exactly \(W(X)-W(Z)\). The [pathwise triple-log ceiling](https://github.com/eliottcassidy2000/math/commit/78d425868f2e615d08cdd652e3ef850ca3d8f4ec) says \(W(t)\ll_b\log\log t\), so the discarded part \(W(Z)\) is \(O_b(H)\) deterministically.

For every possible head, sum Siegel–Walfisz over its \(\Delta\varphi(M)\) allowed reduced classes and partially sum. The harmonic count with weights \(w_q\) is \(b\Delta(U-\log\log Z)+O_b(\Delta)\), uniformly. To see uniformity explicitly, the progression error can be taken \(O(t/(\log t)^4)\) per class for \(t\ge Z\); after summing classes and partial summation this is \(O(\Delta\varphi(M)/(\log Z)^3)\), and \(w_q=b/q+O_b(q^{-2})\) contributes no significant error. Therefore
\[
 \mathbb E(V\mid H)=bU+O_b(H).
\]

For the conditional second moment, the constant term 1 in the pair product yields at most the square of that conditional mean. The diagonal contributes \(O_b(U^2/Z)\) because \(Y_q\le W(X)\ll_b U\). Expand the rest of the pair product over squarefree \(d>1\) dividing \(r-q\), with primes \(>H\) and weights \(C_b^{\omega(d)}/d\).

Fix an allowed \(q\) and a dyadic \(r\)-block \([R,2R]\) meeting the retained range, \(R\ge Z/2\). For \(d\le R^{1/4}\), the joint condition on \(r\) has \(\Delta\varphi(M)\) reduced classes modulo \(Md\), since \((M,d)=1\). If \(q\mid d\) there are no eligible \(r>q\); other residues are reduced. Brun–Titchmarsh applies since \(Md\le R^{1/2}\) for large \(X\), and yields a weighted \(r\)-sum \(O_b(\Delta/(\varphi(d)\log R))\). Sum \(1/\log R\) over dyadic blocks to get \(O(U)\). Also
\[
 \sum_{\substack{d>1\\p\mid d\Rightarrow p>H}}
     \frac{\mu^2(d)C_b^{\omega(d)}}{d\varphi(d)}
 \ll_b \sum_{p>H}\frac1{p(p-1)}=O_b(1/H).
\]
The large-\(d\) tail on that block is \(O_b(R^{-1/16})\) pointwise: extract \(R^{-1/8}\) from \(d^{-1/2}\), leaving the product \(\prod_{p\mid r-q}(1+C_b/\sqrt p)=R^{o(1)}\). For example split primes at a fixed threshold and use \(\omega(r-q)\le\log(2R)/\log2\) to bound the large-prime factors by any desired fixed power of \(R\). Apply the uniform allowed-prime harmonic bound to this negligible part. Summing the small-\(d\) contribution over allowed \(q\) costs another \(O_b(\Delta U)\), exactly canceling the external \(\Delta^{-2}\). Thus \(\operatorname{Var}(V\mid H)\ll_b U^2/H\).

The early part and the conditional-mean shift cost \(O_b((H/U)^2)\) in normalized mean square. Together with \(O_b(1/H)\), the choice \(H\asymp U^{2/3}\) yields the stated \(U^{-2/3}\).

## From the quantitative bound to all cutoffs

For a fixed \(\epsilon<2/9\), choose \(a\) with \((2/3-2\epsilon)^{-1}<a<1/\epsilon\) and take cutoffs with \(U_j=j^a\). Chebyshev gives a summable bound for an error larger than \(U_j^{-\epsilon}\). Monotonicity of \(W\) fills the intervening cutoffs since \(U_{j+1}/U_j-1=O(U_j^{-1/a})\). Finally the logarithm of each factor of \(\kappa_\infty\) is \(O_b(p^{-2})\), with tail \(O_b(1/X)\). This transfers the rate from \(W/(bU)\) to \(S(X)\).

## Independent archive bridges

* [Common-scale translated motifs in cap-two sets](https://github.com/eliottcassidy2000/math/commit/2f0661e4bee79481b25080c37377941a3cfca688): freeze the actual past at one scale, then sum the future arithmetic constraints without changing that past. Here the frozen past can grow with the cutoff thanks to progression uniformity.
* [Shrinking-cutoff rough-cofactor transfer in the aligned model](https://github.com/eliottcassidy2000/math/commit/5d86a6b77777874f07883d23a1ca3ab018705581): separate the part of the count where a uniform relative estimate is valid from the shorter range where only an absolute bound is available. The present range starts at \(Z\), and the head-size optimization balances the two errors.
* [Kummer lift depth](https://github.com/eliottcassidy2000/math/commit/ecfe355c8a89c932b786b6e10d9acfc1240a1bf1): a repeated residue is a different event from two independent conditions at two marked ports. Here the two-prime likelihood distinguishes them exactly; no Kummer or global gluing assertion is transferred.
