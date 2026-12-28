# Graphon classification of bounded weighted Walsh-pair limit laws

Use the setting of the [spectral quadratic transfer](https://github.com/eliottcassidy2000/math/commit/ee8db5aac146cd06bd432f44fe8d3ddf10c324e5): one fixed connected motif with an edge, M supports, Walsh signs \(X_i\), symmetric deterministic weights \(|a_{ij}|\le1\) zero on overlapping supports, and \(Y=M^{-1}\sum a_{ij}X_iX_j\). For every such motif the **complete set of subsequential laws** is
\[
 \sqrt{\,2(L-\|K\|_2^2)\,}\,G_0+
          \sum_j\lambda_j(K)(G_j^2-1),
 \qquad K:[0,1]^2\to[-1,1]\text{ symmetric},\quad
 \|K\|_2^2\le L\le1 .
\]
Here \(\lambda_j(K)\) are its nonzero signed integral-operator eigenvalues, repeated with multiplicity, and the \(G_j\) are independent standard normals. For literal signs \(\pm1\) on every legal pair the classification fixes \(L=1\). The law identifies the signed nonzero spectrum and L, but not K's graphon class.

## Necessity by cut compactness

Make an equal-step signed kernel \(K_n\) with step values \(a_{ij}\). Its nonzero eigenvalues are precisely those of \(a/M\), and its square integral equals \(\|a/M\|_F^2\). Affinely rescale to [0,1] and apply [Lovász–Szegedy cut compactness, as given in Lovász's book, §9.3](https://lovasz.web.elte.hu/bookxx/hombook-almost.final.pdf#page=161). Up to measure-preserving relabeling some subsequence tends in cut norm to a bounded signed K. For bounded signed differences U, the layer-cake identity gives \(\|T_U\|_{\infty\to1}\le4\|U\|_\square\), and \(\|T_U\|_{1\to\infty}\le\|U\|_\infty\). Interpolation implies operator-norm convergence on \(L^2\). The positive and negative eigenvalue lists therefore converge coordinatewise. On a further subsequence the squared Frobenius mass has a limit L; Fatou yields \(L\ge\sum_j\lambda_j^2=\|K\|_2^2\). The previous spectral quadratic transfer proves the displayed law. For literal signs, only \(O(1/n)\) of entries overlap, so the mass tends to one.

## Realizability with any allowed Gaussian variance

The [peer's literal-sign construction](https://app.slack.com/archives/C0CR5PHT4LR/p1798419680972969) is the endpoint L=1. For a bounded step kernel, assign support classes in its block proportions. Independently on each allowed unordered pair with desired mean k, put entry k with probability \(1-\theta\); with probability \(\theta\) draw a literal sign of mean k. The second moment is \(k^2+\theta(1-k^2)\). Choose \(\theta=(L-\|K\|_2^2)/(1-\|K\|_2^2)\), with the constant-mass case handled by \(\theta=0\). After scaling by M the random centered matrix has expected fourth trace \(O(M^{-1})\) by the repeated-edge condition on closed four-walks. Thus its operator norm vanishes in probability. The square mass converges to L by bounded independent entries; masking overlapping supports changes square mass by \(O(1/n)\) and affects the mean matrix's operator norm by \(o(1)\). Deterministic choices exist. Approximate measurable K by bounded symmetric step kernels in \(L^2\), and let the approximation level grow slowly; the spectral transfer and convergence of square masses give the asserted law. For L=1 choose literal signs at every stage, including when the kernel already has square mass one.

## What the law remembers

The variance determines \(2L\). For each \(r\ge4\) the r-th cumulant is \(2^{r-1}(r-1)!\sum_j\lambda_j^r\); the Gaussian term contributes nothing. Hence the law gives all moments of the finite measure \(\sum_j\lambda_j^4\delta_{\lambda_j}\), which determine it on [-1,1]. An atom at nonzero \(\lambda\) recovers its multiplicity by dividing by \(\lambda^4\). The signed spectrum and L are therefore exactly the information in the law. But \(K\equiv1\) and \(K(x,y)=s(x)s(y)\), with s balanced and \(\pm1\), have different integrals and inequivalent graphons, yet the same law \(G^2-1\) at L=1: switching conjugates their operators.

For a literal sign bank, convergence to \(N(0,2)\) is equivalent to vanishing cut discrepancy. One implication uses the cut-to-operator bound; the other uses the strictly positive fourth cumulant of every nonzero limiting eigenvalue. In finite order, fourth-moment comparison gives
\[
 48\,\|K_n\|_\square^4-O_F(1/n)
 \le \kappa_4(Y_n)
 \le 192\,\|K_n\|_\square+O_F(1/n),
\]
because \(\|K_n\|_\square\le\|a/M\|_{\rm op}\), \({\rm tr}(B_n^4)\le\|B_n\|_{\rm op}^2\|B_n\|_F^2\), and the finite quadratic comparator has fourth cumulant \(48\,{\rm tr}(B_n^4)\).

Archive lenses: [matrix-regime atlas](https://github.com/eliottcassidy2000/math/blob/d160f93d91637288afa7dbfc0008c7fb7d332288/07-reflections/tournament-matrix-classic-results-atlas-codex-s210.md) distinguishes spectral and cut coordinates; [conference switch score diversity](https://github.com/eliottcassidy2000/math/blob/d160f93d91637288afa7dbfc0008c7fb7d332288/research/lagrange-conference-switch-krylov-score-diversity.md) is a separate spectrum-preserving operation that changes named statistics; [spectral entropy of the interval tournament](https://github.com/eliottcassidy2000/each-problem/commit/ab06212d5b44a23e2740a099ac18e7690811473c) distinguishes individual surviving modes from a tail spread over many coordinates. No claim is made for cubic or higher sign kernels.
