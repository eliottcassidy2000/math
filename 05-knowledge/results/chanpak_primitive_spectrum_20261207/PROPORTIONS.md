# How much of a tournament size belongs to one path count?

Companion to [the primitive-triangle construction routes](README.md). Three measures on size \(n\) are different: uniform labeled boards, uniform isomorphism classes, and uniform fixed-spine tilings. This note derives exact transfer identities, an eventual polynomial law for each fixed realized height, and a Gaussian bulk test from the quadratic triangle term. The bulk test is not a local limit theorem.

## 1. Three measures; two very different meanings of “common”

Put \(\mu_n=n!/2^{n-1}\), the expectation for a uniform labeled tournament (each proposed path fixes \(n-1\) independent arcs; see [Alon's paper](https://web.math.princeton.edu/~nalon/PDFS/hamilton.pdf)). Write \(L_n(h),U_n(h),T_n(h)\) for the counts of labeled boards, isomorphism classes, and fixed-spine tilings at height \(h\). Counting labeled paths above labeled boards, or relabeling along the path, gives
\[
T_n(h)=\frac{h\,L_n(h)}{n!},
\qquad
\mathbb P_{\rm tiling}(H=h)=\frac{h}{\mu_n}\mathbb P_{\rm lab}(H=h).
\]
For a single isomorphism class the tiling multiplicity is \(h/|\operatorname{Aut}T|\); its labeled multiplicity is \(n!/|\operatorname{Aut}T|\). Neither is the uniform isomorphism-class weight.

There is also a different question, **support coverage**: how many distinct odd heights up to the largest observed height are present? The exact census below shows why this is not a frequency.

| vertices | number of represented heights | maximum | first missing positive odd other than 7,21 | support share up to maximum, after removing 7,21 when in range |
|---:|---:|---:|---:|---:|
| 4 | 3 | 5 | 9 | 3/3 |
| 5 | 7 | 15 | 17 | 7/7 |
| 6 | 19 | 45 | 35 | 19/21 |
| 7 | 77 | 189 | 63 | 77/93 |
| 8 | 320 | 661 | 611 | 320/329 |

At order 8 the most frequent height depends on the sampling rule: **281** for labeled boards (1,935,360 of 268,435,456), **345** for classes (49 of 6,880), and **523** for tilings (19,874 of 2,097,152). These modes all have mass below 1%, even though support coverage is over 97%. Height 63 occupies 80,640 labeled boards, two classes, and 126 tilings at this order. Height 57 occupies 336,000 labeled boards, eleven classes, and 475 tilings.

The [census replay](replay.js) marks labeled masks by orbits under adjacent vertex transpositions. A permutation list visits each orbit; duplicate presentations are counted just once. The orientation with the prescribed directed spine is tested directly. Recover \(H\) as \(n!\) times the spine count divided by the orbit size. For example the order-8 aggregate independently checks \(2^{28}\) labeled boards, 6,880 orbits, and \(2^{21}\) spine tilings.

## 2. The eventual fixed-height polynomial and the difference between a short witness and a plentiful one

Every tournament is an ordered join of its strongly connected components. Its Hamiltonian-path count is their product. Every non-singleton strong tournament has a Hamilton cycle, hence at least its order many Hamilton paths (delete any one arc of the cycle). For the cycle claim, take a longest cycle. Any outside vertex with both an in- and out-neighbor on that cycle inserts into it. If none does, all outside vertices split into those dominating the cycle and those dominated by it; strong connectivity gives an arc from the latter set to the former, and the two endpoints insert together.

For a fixed realized \(h>1\), let \(\mathcal F_h\) be the finite collection of ordered tuples \((C_1,\ldots,C_r)\) of non-singleton strong isomorphism types with \(\prod_i H(C_i)=h\). Their orders are bounded by their heights. Write \(\ell=\sum_i|C_i|\). For \(n\ge\ell\), the \(n-\ell\) singleton components interleave into the \(r+1\) gaps in \(\binom{n-\ell+r}{r}\) ways. The order of the strong components is canonical, so even repeated component types do not yield extra graph automorphisms. Therefore
\[
\frac{L_n(h)}{n!}
=\sum_{(C_i)\in\mathcal F_h}
 \binom{n-\ell+r}{r}\prod_i|\operatorname{Aut}C_i|^{-1}.
\]
Use zero for a summand with \(n<\ell\). The same formula without the automorphism factors gives \(U_n(h)\); multiply the displayed formula by \(h\) for \(T_n(h)\). For \(h=1\) use the empty tuple, giving the transitive tournament only.

Thus the **least** witness order is the minimum \(\ell\) over compatible core decompositions, while the eventual degree of the fixed-height multiplicity polynomial is the **largest** number \(r\) of strong components in such a decomposition. These are different optimization problems. For example, height 25 first occurs on six vertices, but the assembly from two 5-path cores (eight vertices before padding) dominates its large-\(n\) multiplicity. At height 49 no split into two 7-path cores exists; at 63 every nontrivial split would use a forbidden factor 7 or 21. Both heights have eventual degree one. Height 57 has degree two via \(3\cdot19\), although a direct 57-path tournament already occurs at order seven. In particular the ratio of the labeled frequencies of 57 and 63 grows linearly for fixed heights as \(n\to\infty\), and so do the ratios for uniform classes and uniform tilings. Each individual fixed-height frequency still tends to zero.

## 3. In the bulk: the triangle contrast controls the variance

Write \(X_{uv}=1\) if \(u\to v\), \(-1\) otherwise, and \(X_{vu}=-X_{uv}\); the signs on unordered edges are independent. Expand the path indicator as a product of \((1+X_{uv})/2\). In the Fourier expansion of \(H/\mu_n\), a nonempty monomial indexed by an edge set is zero unless the edges form a linear forest whose components all have **even numbers of edges**. Indeed each component must occupy a consecutive block within the order, and reversal of the block cancels its contribution if it has odd length. For \(m\) edges and \(c\) nontrivial components, the absolute coefficient for a surviving monomial is \(2^c(n-m)!/n!\) (two orientations per block followed by a permutation of the contracted blocks).

Counting forests with \(m=2r\), choose a composition of \(r\) into \(c\) positive parts, list the participating labels in paths, and divide by \(c!2^c\) for order and reversal. Parseval gives the exact variance
\[
\operatorname{Var}(H/\mu_n)
=\sum_{r\ge1}\sum_{\substack{1\le c\le r\\2r+c\le n}}
\binom{r-1}{c-1}\frac{2^c}{c!}\,
\frac{(n-2r)!^2}{n!\,(n-2r-c)!}
=\frac{2(n-2)}{n(n-1)}+O(n^{-2}).
\]
For the error, rewrite the factorial ratio as \((n-2r)_c/(n)_{2r}\). Since \(c\le r\), the numerator is at most \(n^r\); the denominator is at least \((n/e)^{2r}\), using the geometric mean of the largest \(2r\) factors in \(n!\). Sum the remaining coefficients by \(\sum_c 2^c\binom{r-1}{c-1}/c!\le 4^r\).

The degree-two term is exactly
\[
-\frac{2}{n(n-1)}\sum_v\sum_{u<w,\ u,w\ne v}X_{vu}X_{vw}
=\frac{8(C_3-\mathbb E C_3)}{n(n-1)}
\]
where \(C_3\) counts cyclic triangles. For the equality, set \(s_v=\sum_{u\ne v}X_{vu}\); a transitive triangle has a unique source, so \(C_3=\binom n3-\sum_v\binom{(n-1+s_v)/2}{2}\). This is an exact way in which the local triangle count, rather than a mere analogy with triangles, governs the global Hamilton-path fluctuations.

The normalized degree-two term is asymptotically Gaussian. A quick moment proof counts products of wedges. Make an auxiliary graph whose vertices are independent unordered-edge signs and whose edges are the wedge terms, with their fixed \(\pm1\) coefficients. It has \(O(n^2)\) vertices, maximum degree \(O(n)\), and \(N=n\binom{n-1}{2}\asymp n^3\) terms. A nonzero moment contribution has all auxiliary degrees even. A connected component with \(\ell\) occurrences has at most \(\ell\) vertices, so there are at most \(O(n^{\ell+1})\) embeddings for each fixed component shape. For \(\ell\ge3\) this is negligible after division by \(N^{\ell/2}\). Components with two occurrences are repeated wedges with coefficient squared 1. Disjoint choices of such repeated wedges give the Gaussian pairings; choices sharing an auxiliary vertex are lower order (for any wedge only \(O(n)\) of the \(N\) others share a variable). The nonquadratic terms have \(L^2\) norm \(O(1/n)\) after dividing \(H\) by its mean. Consequently
\[
\sqrt{\frac n2}\left(\frac{H}{\mu_n}-1\right)\ \Rightarrow\ \mathcal N(0,1).
\]
Compare [Janson's related result for Hamilton cycles](https://onlinelibrary.wiley.com/doi/10.1002/rsa.3240060209); the argument here works directly with paths and their even-path Walsh support.

This holds also for uniform tilings by the exact size bias and the \(O(1/n)\) relative variance. It holds for uniform classes as well: a nonidentity automorphism of a tournament has odd order, since a permutation of order 2 would reverse an arc on a swapped pair. For an odd-order permutation moving \(m\) vertices, an unordered pair is fixed only when both vertices are fixed; each moved pair orbit has length at least three. The probability the permutation preserves the orientation is at most \(2^{-2(\binom n2-\binom{n-m}2)/3}\). Summing over at most \(n^m\) permutations of support \(m\) gives \(\mathbb E_{\rm lab}(|\mathrm{Aut}|-1)=o(1)\). Passing from labels to uniform classes weights by \(|\mathrm{Aut}|\), so the distributions differ by \(o(1)\) in total variation. For any of the three samplings, the maximum mass of a single exact height therefore tends to zero: tightness and convergence to a continuous law rule out any fixed-size atom along a subsequence.

Finally, these typical heights do **not** cover the integer line. At size \(n\), a band of width \(2\mu_n n^{-1/4}\) centered at \(\mu_n\) contains \(1-o(1)\) of the boards. But the union of all these bands has natural density zero among odd positive integers. The ratio \(\mu_{n+1}/\mu_n=(n+1)/2\) grows, so below \(X\) the sum of widths from \(\mu_n\le2X\), omitting finitely many initial \(n\), is at most an arbitrarily small constant times \(X\). Centers beyond \(2X\) eventually cannot intersect \([1,X]\). Rounding costs \(O(\log X)\). Thus random-board typicality and coverage of prescribed Chan–Pak targets are genuinely different axes.
