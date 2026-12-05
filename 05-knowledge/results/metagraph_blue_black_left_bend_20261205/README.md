# Symmetry, black-line splitting, and the left bend

Use the fixed-Hamiltonian-path tiling cube, its reflected tile permutation \(\tau\), and bit complement \(\phi\). A physical line is \(\{t,\phi t\}\), blue when \(t=\tau t\) and black otherwise, as in the [earlier local metagraph sections](https://github.com/eliottcassidy2000/math/commit/1892c70ae6b707291b38acef0c8803faca9ad923). This note adds a marked delay to each literal line, not to the undecorated isomorphism-class quotient.

## A line coordinate that exactly detects the color

Choose the outer chord as a reflecting fixed tile and use the representative with bit 0 at that tile. If the reflection swaps \(r\) tile pairs, order and orient those pairs in a fixed chart, and let \(D_j\in\{-1,0,1\}\) be first bit minus second bit. Then \(\tau\) sends \(D\) to \(-D\). A blue line has \(D=0\), and each black line is in a size-two reflection orbit: it cannot be fixed by reflection exchanging representatives, because reflection preserves the marked outer bit. Set
\[
s=\sum_{j=0}^{r-1}3^j D_j.
\]
Balanced ternary is injective here; in particular \(s=0\) is exactly blue. Uniformly among lines, the \(D_j\)'s are independent with probabilities \(1/4,1/2,1/4\) at \(-1,0,1\). The outer bit is fixed and all other bits freely range. Thus blue density is \(2^{-r}\), the mean is zero, and
\[
\mathbb E(e^{its})=\prod_{j=0}^{r-1}\cos^2(3^j t/2),\qquad
\operatorname{Var}s=\tfrac12\sum_{j=0}^{r-1}3^{2j}=\frac{9^r-1}{16}.
\]
The centered splits compose multiplicatively in Fourier space and additively at the level of variance. The open/closed convention need not change; the outer-bit mark only selects one representative per line.

## Put an asymmetric layer on the symmetric clock

Choose a positive common delay \(L\), and give each line delay \(L+\varepsilon s\) for \(\varepsilon\) small enough that all delays are positive. The readout
\[
F_\varepsilon(w)=\mathbb E e^{-(L+\varepsilon s)w}-1
=e^{-L w}\prod_{j=0}^{r-1}\cosh^2(3^j\varepsilon w/2)-1
\]
places each blue line at the old delay and places the two members of a reflected black orbit symmetrically about it. The *ensemble* remains symmetric, although individual lines now carry an asymmetric clock. At \(\varepsilon=0\) the zeros are \(q_j=2\pi i j/L\). For each fixed \(j\) the simple zero continues as
\[
w_j(\varepsilon)=q_j-\frac{\varepsilon^2(2\pi j)^2}{2L^3}\operatorname{Var}(s)+O_j(\varepsilon^4).
\]
Indeed \(L(w-q_j)=\log\mathbb E e^{-\varepsilon s w}\) on the local branch and the first nonconstant term is \(\varepsilon^2 w^2\operatorname{Var}(s)/2\). Symmetry makes the analytic continuation even in \(\varepsilon\). Positive delays forbid zeros in the open right half-plane. Equality in the triangle inequality on the imaginary axis requires all line phases equal to 1. With at least one mirror pair, \(s=0\) and \(s=1\) are both available, so the condition is exactly \(Ly,\varepsilon y\in2\pi\mathbb Z\). An irrational ratio removes all nonzero exact imaginary ticks; compare the [two-prime phase test](https://github.com/eliottcassidy2000/math/commit/64779436cf33f657ce6692bd424e104bfb636f8b).

This is a finite artificial timing model of actual lines; it does not assert that their path counts are analytic zeros. The common mechanism with the MRB bend is destructive phase dispersion. Indeed the real correction from that note has small-\(y\) expansion \(-(\,A^{-2}-B^{-2}\,)y^2/(2L)+O(y^4)\), a difference of the variances of the two limiting exponential endpoint jitters. The present comparison uses zero jitter on the reference and derives a single variance on the dispersed side.

## A physical six-vertex control of what the colored quotient loses

For local probes count one incidence at each end of a physical line, including two for loops. Reflection gives opposite phase marks on converse classes; on a self-converse class the mark has mean zero. With any real probe vector \(a\), use delay \(L+\varepsilon a\cdot D\). The class curvature in the preceding formula is \(a^T\Sigma a\), its covariance quadratic form. Two counts (blue and black) say whether all coordinates vanish; they do not generally recover the covariance.

Exact six-vertex examples: use canonical orientation masks with bit 1 for \(i\to j\), \(i<j\), scanning all unordered pairs lexicographically, canonicalized by minimum over permutations. Classes 16 and 83 are both self-converse, both have 17 Hamiltonian paths, and both have 17 tiling incidences (5 blue, 12 black). On the four mirror pairs
\[
(02,35),\ (03,25),\ (04,15),\ (13,24)
\]
select the representative with chord 05 bit zero. The first mirror mark \(D_0\) has squared sum 10 at class 16 and 4 at class 83, so a single extra chord-pair measurement gives curvatures \(10/17\) and \(4/17\). The balanced-ternary four-mark variances are \(6034/17\) and \(4780/17\). Exact census: fix the ascending spine on \(\{0,\ldots,5\}\); enumerate 10-bit assignments to its nonconsecutive chords; use each assignment with outer chord zero once and evaluate the two complement endpoints. Canonicalize over all 720 permutations. The checks include self-converseness by canonicalizing the full arc reversal, and \(H\) by counting permutations with all consecutive arcs present. This shows that even Hamilton counts and both colored degrees can hide genuinely different bends.
