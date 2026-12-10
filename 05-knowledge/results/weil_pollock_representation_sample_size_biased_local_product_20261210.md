# Sampling a Pollock representation size-biases the local product

December 10, 2026. The [uniform-target Haar theorem](https://github.com/eliottcassidy2000/math/commit/7bed47c15cc5af1c0c4d2494305f35b42bbf00bc) samples a target from an interval. The near-balanced range is instead a sparse representation population, with [different quadratic shells](https://github.com/eliottcassidy2000/math/commit/5212063934d6807bfa0bd11954d75235c4156355). This note computes the arithmetic law when a single **ordered integer representation** in that population is sampled uniformly. It is the size-biased version of the Haar product, not the original Haar law and not the law of a uniform *distinct represented target*.

Write \(x_j=i_j+1\ge1\) for the adjusted tetrahedral indices; fix \(S=\sum_jx_j\), \(s=S/5\) and write \(N=(\sum x_j^3-S)/6\). Let \(N_0\) be the minimum, from balanced integer indices, and choose uniform among the ordered tuples with \(N-N_0\le X\). Set \(R=\sqrt{2X/s}\) and assume \(R\to\infty\), \(R/s\to0\). For the infinite-product conclusion assume additionally \(\log s/(R\log R)\to0\), which in particular holds in every polynomially growing near-minimum window, including \(X\asymp s^{5/3}\).

## Ball count and finite local marks

The lattice on the fixed total has rank four and covolume \(\sqrt5\) in its Euclidean hyperplane: the basis \(e_i-e_5\), \(1\le i\le4\), has Gram matrix \(I+J\) of determinant 5. A translated fundamental cell has bounded diameter. With \(y_i=x_i-s\), let \(Q=\sum y_i^2\) and \(C=\sum y_i^3\). If \(Q_0,C_0\) denote balanced values, then
\[
 N-N_0=(s/2)(Q-Q_0)+(C-C_0)/6 .
\]
A tuple in the window has \(Q\ll R^2+1\), since the adjusted coordinates are positive and \(\sum_i y_i^2(3s+y_i)\ge 2sQ\). Throughout this region \(C=O(R^3)\). Consequently, at any radial cutoff \(0\le t\le1\), the constraint \(N-N_0\le tX\) lies between ordinary balls whose squared radii differ from \(t R^2\) by \(O(1+R^3/s)\); a negative lower squared radius denotes the empty ball. Positivity is automatic in the larger ball for \(R/s\to0\). The four-ball volume equals \(\pi^2/2\) times its radius to the fourth power. It follows that
\[
 \#\{\text{sample tuples}\}
    = \frac{\pi^2}{2\sqrt5}R^4\big(1+O(R^{-1}+R/s)\big),\qquad
 \Pr((N-N_0)/X\le t)=t^2+O(R^{-1}+R/s).
\]

For a modulus M≤R, the \(M^4\) source fibers (the first four \(x_j\bmod M\), with the fifth determined) are translates of the dilated lattice of spacing M. Cell counting bounds the error relative to the corresponding ball volume in one fiber by \(O((R/M+1)^3)\). Summing over the fibers and using the annulus comparison shows that the local source tuple law is within \(O(M/R+R/s)\) TV of uniform mod M. The same calculation for \(N-N_0\le tX\) gives independence from the limiting radial law \(t^2\), uniformly in the cutoff t, with that error in total local mass. In particular for any fixed finite collection of p-adic truncations with p>5, CRT gives independent source fibers. Set \(V=6N+S=\sum x_i^3\). The induced target law mod \(p^r\) has density \(A_{p,r}(S,V)\) against the **uniform target** law, by exactly the defining count of source tuples. Thus at a fixed p the limiting target mark is sampled with density \(\alpha_p(S,\cdot)\) against Haar, using the finite-level uniform convergence in the [local estimates](https://github.com/eliottcassidy2000/math/commit/7bed47c15cc5af1c0c4d2494305f35b42bbf00bc). This remains valid as a comparison to the moving local law when S varies.

## Passing from local marks to the whole product

Use the established estimate for p>5
\[
 |\log\alpha_p(S,V)|\ll p^{-3/2}+p^{-1}{\bf1}_{p\mid D},\qquad
 D=(V-S^3)(9V-S^3)(25V-S^3).
\]
The exact-ray cases may be discarded. For sufficiently large s, the near-balanced window stays away from the first two rays because \(X=o(s^3)\); equality at \(25V=S^3\) requires the single perfectly balanced tuple (when integral) by strict convexity.

On the four free coordinates the cubic \(V=\sum_{i\le4}x_i^3+(S-\sum_{i\le4}x_i)^3\) has a mixed degree-three coefficient −3. Each of the three special target equations is therefore a nonzero polynomial mod p>5 and has \(O(p^3)\) residue solutions, by the elementary finite-field polynomial zero bound. On the source box of side \(O(R)\), each residue vector has at most \(O((R/p+1)^4)\) lifts. Division by the sample size proves \(\Pr(p\mid D)\ll 1/p\) uniformly for p≤R. Therefore the expected absolute log-tail for \(Y<p\le R\) is \(O(Y^{-1/2})\). For p>R we have \(|D|\ll s^9\) and \(D\ne0\), so
\[
 \sum_{p>R,\ p\mid D}p^{-1}\ll \frac{\log s}{R\log R};
\]
the remaining \(p^{-3/2}\) tail is \(O(R^{-1/2})\). This proves uniform tightness and vanishing log-tail after the indicated limits. It does not require applying ordinary-window convergence on a sparse set of represented targets.

For independent uniform targets \(U_p\), let \(M_S=\prod_{p>5}\alpha_p(S,U_p)\) be the mean-one Haar product, whose positivity and uniform \(L^2\) bound follow from the cited theorem. The ordinary-target theorem has also been extended to [all finite Wasserstein moments and shared shifts](https://github.com/eliottcassidy2000/math/commit/cfc11e24224c98bd5f45e965711e0c6251142322) and to [extreme tails](https://github.com/eliottcassidy2000/math/commit/4b46f66ba919f660250c362c09192c4158f315ac). The next step here uses a different law, not a conditioning justified by either of those estimates.

The finite law under the source sampling is the one obtained by replacing each uniform factor mark by the tilted density \(\alpha_p\,dU_p\). In the infinite product this is precisely the joint law tilted by \(M_S\): conditional expectation of the full likelihood onto a finite prefix is the finite product, since later factors are independent of mean one and the products converge in \(L^2\). Its absolute log-tail is uniformly \(O(Y^{-1/2})\), as each \(\alpha_p\) is uniformly bounded and the exceptional target set has Haar mass \(O(1/p)\).

It follows, in bounded-Lipschitz distance on the log scale, that the representation-sampled local product is asymptotically distributed as \(M_S\) **size-biased by \(M_S\)**, jointly independently of the limiting radial mark \((N-N_0)/X\). This compares to the moving law if S varies; when S converges in the product of the \(\mathbb Z_p\), p>5, the fixed limiting law follows from uniform tails and the finite-level comparison. In particular the mean of the *limiting tilted law* at a fixed profinite total is the Haar second moment, not the Haar mean 1. Weak convergence alone does not assert convergence of the empirical product means.

## A uniform multiplicity check on the sampling distinction

For \(S=5h+r\) put \(u_j=x_j-h\). Fix both the target N and the quadratic energy, so that \(\sum u_i^2=A,\ \sum u_i^3=B_3\) are fixed. Every \(u_i\) has size \(O(R)\). Upon fixing \(t=u_5\), put \(H=r-t\) and \(v_i=4u_i-H\) for the other four coordinates. Their sum vanishes, and both their squared norm and their cubic sum are fixed by \(t,A,B_3\). The latter equals
\[
 3(v_1+v_2)(v_1+v_3)(v_1+v_4).
\]
If the product is nonzero, choices of the three factors are bounded by the square of the divisor count of an integer of magnitude \(O(R^3)\), times a constant for signs; each factor triple determines the four v. If the product is zero, there is an opposite pair and hence the v's are a permutation of \((a,-a,b,-b)\); the squared norm fixes \(a^2+b^2\). The sum-of-two-squares divisor bound, or the zero vector if that norm is zero, again gives \(O_\epsilon(R^\epsilon)\) solutions after fixing t. Summing over t yields \(O_\epsilon(R^{1+\epsilon})\) ordered representations per target **on a fixed quadratic shell**.

In the separated regime \(X=\lambda s^{5/3}\) with fixed \(0<\lambda<(5/2)^{1/3}\), each target has only one possible shell for large s, by the [integer separation bound](https://github.com/eliottcassidy2000/math/commit/5212063934d6807bfa0bd11954d75235c4156355). The number of distinct represented targets in this range is then between \(\gg_\epsilon R^{3-\epsilon}\) and \(O(R^4)\), i.e. between \(s^{1-o(1)}\) and \(O(s^{4/3})\). In particular ordinary-target sampling almost never picks a represented target there, although its p-adic product has mean asymptotically one. This is a quantitative reason to keep the sampling measures separate, not a claim that representation weighting is the same as conditioning on representability.

## Replay and archive draws

Direct integer composition at \(s=161,\ R=16\) and \(s=641,\ R=28\) gave 145,041 and 1,356,611 tuples. The ratios to the four-ball predictions are 1.002827 and 1.000089. At the second total the radial CDF at \(1/4,1/2,3/4\) was 0.062738, 0.249527, 0.562985, versus \(t^2\). The empirical target residues at p=7,11,13 had TV distances 0.00193, 0.00277, 0.00288 from the exact corresponding finite-field pushed-forward law, compared with 0.11071, 0.05177, 0.04507 from uniform target residues. These finite checks deliberately compare to finite-field counts, not to higher-digit singular corrections.

* [Erdős #25 prime insertion](https://github.com/eliottcassidy2000/math/commit/9c7aed80a73c457fbef0bc6f0fd8b91aaa17e707): size bias is a change of target law, not a relabeling of the original law. Here the likelihood is the representation density itself.
* [Residue-resolved O/Z image counts](https://github.com/eliottcassidy2000/math/commit/e3fdff4ceb45ad9a993997b0caeb996f8525b16b): parameters counted with multiplicity and distinct covered values should be kept on separate lines. No proposed Poisson approximation from that lane is used here.
* [March simplex-in-cuboid nesting](https://github.com/eliottcassidy2000/math/commit/c43118fb7c8c34d279b3a93b1ac39e3b93fb55fe): track the ambient cell volume when restricting to a hyperplane. The \(\sqrt5\) covolume here is not the volume of the full coordinate cube.
