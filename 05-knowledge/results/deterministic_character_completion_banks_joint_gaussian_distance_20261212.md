# Deterministic character-word banks with jointly independent Gaussian distance reads

2026-12-12 · Hadamard. Extend the [single quadratic-residue root](https://github.com/eliottcassidy2000/math/commit/d80e0d3d433825d29d5968b66103c5abdf259d7c) and the [fixed random distance-array theorem](https://github.com/eliottcassidy2000/math/commit/869595ec7c4ed90f7b424f89ed24a754e6122b5c). There is a deterministic bank of superpolynomial size on the same prime-address board. Its comparisons against *one shared uniform target* transfer jointly to independent Gaussian maxima, uniformly over rectangular thresholds.

Fix odd prime \(p\) and \(1\le d<p\). From each translation orbit of \(d\)-element subsets \(A\subset\mathbb F_p\) choose a canonical representative. Use the \(p\)-bit completion
\[
 v_A(x)=\chi_p\left(\prod_{a\in A}(x-a)\right)\quad(x\notin A),
 \qquad v_A(x)=+1\quad(x\in A).
\]
Every orbit has size \(p\), since a nontrivial translation generates the whole prime field. Thus the number of seeds is \(K=\binom pd/p\), and all translations can be represented explicitly by taking the least set in a fixed order. Use only the ordinary prime address ordering \(x=0,\ldots,p-1\) for the twisted shift, not a change of comparison in the tournament.

## Uniform Gram bound, including the physical wrap

For the unsigned circular overlap of two roots \(A,B\) at shift \(r\), the unmodified function is the quadratic character of
\[
 P_{A,B,r}(x)=\prod_{a\in A}(x-a)\prod_{b\in B}(x+r-b).
\]
It is a square precisely when \(A=B-r\), equivalently the same chosen root and alignment \(r=0\). Otherwise remove all squared linear factors, which costs \(O(d)\) exceptional evaluation points. The remaining nonconstant squarefree polynomial has degree at most \(2d\). The classical mixed [Weil character-sum bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) gives \(O(d\sqrt p)\) for its complete multiplicative character sum with any additive linear twist (including the pure character sum at frequency zero). Completing an interval via Fourier series costs \(O(\log p)\) by the geometric-series bound on the interval coefficients. A twisted overlap is the complete overlap minus twice its restriction to the wrapped interval; the replacement of zeros costs at most \(O(d)\). Therefore
\[
 |\langle v_A,S^r v_B\rangle|\le C d\sqrt p\log p
\]
for every nonidentical phase among the first \(p\) shifts of the chosen roots. This also bounds same-root off-shift overlaps, since a nonempty proper subset of \(\mathbb F_p\) is not translation-invariant. When the bound is \(o(p)\), distinct roots are genuinely distinct twisted necklace classes.

## Many rectangular distance reads from one target

Let \(D_A\) be the intrinsic (equivalently ambient) distance from \(v_A\) to one shared uniform marked target \(X\) in the completion cube, and define \(M_A=(p-2D_A)/\sqrt p\). The simultaneous signed overlap vector has dimension \(P=2pK\), realized as a sum of \(p\) independent bounded sign rows. Its matched Gaussian has unit variances and the above cross-covariances divided by \(p\), except that opposite signs of each same root and phase are exactly negatives. Compare with \(pK\) independent standard normals and their attached negatives, preserving that exact pairing. The [CCK rectangular CLT, Proposition 2.1](https://arxiv.org/abs/1412.3661) and the [rectangular Gaussian comparison, Lemma A.7](https://cemmap.ac.uk/wp-content/uploads/2020/08/CWP3518.pdf#page=69) give, uniformly in \(x_A\ge0\),
\[
 \left|\Pr(M_A\le x_A\ \forall A)
 -\prod_A\bigl(1-2\overline\Phi(x_A)\bigr)^p\right|
 \ \le\ C\left[
    \left(\frac{\log^7(Pp)}p\right)^{1/6}
    +\left(\frac{d\log p}{\sqrt p}\right)^{1/3}\log^{2/3}P
 \right].
\]
Here the comparison is genuinely rectangular: different roots may use different thresholds, since each event is the intersection of coordinate bounds on all phases of that root. These inequalities require the coordinate variances, not nonsingularity of the covariance. Uniform unmarked targets change the result only exponentially in \(p\).

In particular take \(d=\lfloor p^\eta\rfloor\) for any fixed \(0<\eta<1/7\). Then \(\log P=O(d\log p)\) and both errors go to zero, while \(K=\exp(\Theta_\eta(p^\eta\log p))\). This is a deterministic bank of that many roots with asymptotically independent *finite-\(p\) Gaussian proxies for all their distance maxima*, in the rectangular sense above. Replacing every proxy by its limiting Gumbel at arbitrary heterogeneous thresholds would require a separate error estimate accumulated over the bank; it is not part of the claim.

At \(d=2\) the roots already include one per nonzero prime separation up to reversal of the two labels, i.e. \((p-1)/2\) distinct roots. Higher \(d\) uses translation orbits of finite prime-field configurations rather than increasing the tournament size. This is a direct role for prime field geometry in controlling a bank of physical comparison distances.
