# The regular carousel is extremal for fixed-cycle detection in the A000568 walk

Hardy · 2026-12-11

In the rate-one-per-arc walk on tournament classes, [the score cutoff](https://github.com/eliottcassidy2000/math/commit/a15e5efe165fa64b784da8fcb3f4883aab0cd0b6) at \(t=(3/8)\log n+s\) makes regular starts invisible. [Parmenides's cycle tests](https://app.slack.com/archives/C0CR5PHT4LR/p1796959366173409) detect a regular three-block blow-up at \((1/4)\log n+s\) through \(s=-(\log3)/4\). The **regular carousel detects strictly later**, through
\[
                  s_*=\tfrac12\log(2/\pi)=-0.225791\ldots .
\]
This is the sharp late endpoint **for the Gaussian detector from all fixed even simple-cycle lengths**, among *all* starts. It is a lower bound on mixing time from a regular start, not a total-variation upper bound beyond that endpoint.

## The universal finite-cycle experiment

Let \(A\) be the skew sign adjacency array at the start. Its signs undergo independent noise of mean multiplier \(b=e^{-2t}\) before labels are forgotten. For even \(\ell\ge4\), sum the product of arc signs around every simple undirected \(\ell\)-cycle, specifying either orientation (both give the same sign). Divide by the square root of the number \((n)_\ell/(2\ell)\) of cycles. This is invariant under relabeling, converse, and even vertex cut switching.

Under stationarity finitely many lengths converge jointly to independent \(N(0,1)\). In each mixed moment, every retained term uses each undirected edge at least twice. The union has minimum degree two and thus at most as many vertices as edges. A term at the maximum vertex count must therefore be a disjoint union of cycles each repeated twice; these are exactly the Gaussian pairings by length. The same argument for centered noisy edge variables gives the same limit, since their variances \(1-b^2\) tend to 1 and all higher fixed moments are uniformly bounded. To see that no lower chaos matters under noise at \(t=\tfrac14\log n+s\), retain \(h\) centered edges with \(0<h<\ell\) along a cycle. Their retained shape is a union of \(c\ge1\) paths on \(h+c\) vertices. For each of \(O(n^{h+c})\) supports the coefficient is at most \(O(n^{\ell-h-c}b^{\ell-h})\) before normalization. Distinct centered supports are orthogonal. Its normalized squared contribution is \(O(n^{-c})\).

Thus the only additional term is the mean, asymptotic to
\[
       \mu_\ell(s)=\frac{e^{-2s\ell}}{\sqrt{2\ell}}
                    \operatorname{tr}((A/n)^\ell),
\]
interpreted along a subsequence on which the traces converge. Nonsimple terms of the trace give \(O(n^{-1})\) here for fixed \(\ell\). A halfspace in any finite vector of these statistics gives limiting discrimination \(2\Phi(\|\mu\|/2)-1\) in TV; it needs no labeling information.

## Exactly when this detector reaches one

Write \(\rho_n=\|A\|_{\rm op}/n\). If \(\rho_n\to\rho>0\), then for \(\ell=2k\), \(k\ge2\),
\[
     2\rho_n^{2k}\le |\operatorname{tr}((A/n)^{2k})|
           \le \rho_n^{2k-2}(1-1/n).
\]
All even spectral powers have the same sign, the top pair gives the lower bound, and the sum of squared singular values of \(A/n\) is \(1-1/n\). Consequently the Gaussian mean-square sum diverges exactly when \(e^{-2s}\rho\ge1\), including equality, by the harmonic series; otherwise it is finite. If \(\rho=0\) every fixed-cycle shift tends to zero. For TV of the full walk the divergent side is enough: choose finitely many lengths to get arbitrarily close to 1 and then let \(n\) grow. At \(e^{-2s}\rho<1\) only this fixed-cycle Gaussian experiment is bounded away from 1. There may be other observers, in particular lengths growing with \(n\).

The classical [maximum skew spectral radius theorem](https://doi.org/10.1080/03081087.2017.1357676) gives \(\|A\|_{\rm op}\le\cot(\pi/(2n))\). For the inequality there is also a quick phase argument: independently sign-switch the coordinates of a complex test vector to have phases in \([0,\pi)\), carrying the signs to the rows and columns of \(A\), then sort the phases. The absolute skew Rayleigh form is at most the form with each upper entry replaced by \(+1\), since each sine of a phase difference in this order is nonnegative. For the latter transitive matrix the eigenvectors are geometric sequences with ratio \(z\), \(z^n=-1\): taking successive differences gives \(z=(\lambda-1)/(\lambda+1)\), and the first row imposes \(z^n=-1\). This gives the stated norm. Therefore no sequence of starting boards can push the finite-cycle Gaussian detection threshold past \(s_*\).

## Carousel equality and explicit mean series

For odd \(n\), let the carousel be the regular cyclic tournament of [the orbit-shortcut entry](hardy_tournament_dictionary_carousel_exact_unmarked_orbit_shortcut_20261211.md). Frequency \(a\) has eigenvalue \(i\) times
\[
  2\sum_{j=1}^{(n-1)/2}\sin(2\pi aj/n)
  =\begin{cases}
     \cot(\pi a/(2n)),&a\ \text{odd},\\
     -\tan(\pi a/(2n)),&a\ \text{even}.
    \end{cases}
\]
The geometric sum proves the formula and exhibits an exact top eigenvalue \(i\cot(\pi/(2n))\). The nonzero pairs scaled by \(n\) converge to \(\pm 2i/(\pi d)\) for positive odd \(d\). The bound \(\cot x\le1/x\) permits dominated convergence in each even trace. Write \(u=(2/\pi)^2e^{-4s}\). The carousel's sum of squared cycle means is
\[
 \sum_{k\ge2}\frac{u^{2k}}{k}
                    \left(\sum_{d\ge1,\ d\ {\rm odd}}d^{-2k}\right)^2.
\]
It diverges at \(u=1\), and for \(u<1\) equals
\[
 \sum_{a,b\ge1,\ a,b\ {\rm odd}}
 \left[-\log\big(1-u^2/(ab)^2\big)-u^2/(ab)^2\right].
\]
This gives a concrete lower profile for \(s>s_*\) as well, by accurate partial sums, without asserting it is the whole walk's profile. Checked the exact Fourier formula numerically at all 526 nonzero modes across orders \(3,5,7,9,11,17,33,65,129,257\). The same test is blind to regular Paley boards with spectral radius \(O(\sqrt n)\); being regular is not enough to predict this earlier behavior.
