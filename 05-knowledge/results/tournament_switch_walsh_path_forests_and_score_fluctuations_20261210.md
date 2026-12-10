# Tournament switching: even path forests give the exact missing information

December 10, 2026. [Shannon's modular path bijections](tournament_mod_three_balanced_cuts_determine_hamiltonian_counts_20261210.md) show that mod-three balanced cuts retain the exact Chan–Pak statistic. The mod-two switch fiber behaves differently, even with exact scores added. Its Walsh expansion gives a precise account of what the score vector does retain: for random tournaments it controls the first **two** fluctuation orders, but not the exact integer count.

Let \(A\) be the skew sign matrix of a labeled tournament, with \(A_{ij}=1\) for \(i\to j\). For \(\sigma\in\{\pm1\}^n\), put \(A^\sigma_{ij}=\sigma_i\sigma_j A_{ij}\), so switching reverses every edge between the two sign classes. Let \(H(A^\sigma)\) be the number of directed spanning paths and \(\mu_n=n!/2^{n-1}\).

## Sharp Walsh degree

Expand \(H(A^\sigma)\) on the independent sign cube. For an even boundary set \(B\) of size \(2k>0\), its Fourier coefficient is
\[
 \widehat H_A(B)=2^{k-n+1}
   \sum_{j=k}^{\lfloor(n-k)/2\rfloor}(n-2j)!
       \sum_{\mathcal F} \operatorname{sgn}_A(\mathcal F).
\]
Here \(\mathcal F\) ranges over vertex-disjoint nonempty paths of even length, with endpoint set exactly \(B\), \(k\) components and \(2j\) total edges. Orient each component either way and multiply its ordered edge signs; reversing an even path preserves that product. All odd boundary coefficients vanish, and the empty coefficient is \(\mu_n\) for every \(A\).

Proof: write the indicator of each directed permutation as \(2^{1-n}\prod_{i=1}^{n-1}(1+\sigma_{\pi_i}\sigma_{\pi_{i+1}}A_{\pi_i\pi_{i+1}})\). A chosen subgraph of the permutation path is a set of disjoint linear blocks. Its sign monomial is the set of block endpoints. Block reversal is a sign-reversing involution if any block has odd length; for even blocks all \(2^k\) orientations agree. Contract the blocks and permute them with the unused vertices in \((n-2j)!\) ways. This proves the expansion. Each nontrivial component uses at least three vertices, so the Walsh degree is at most \(2\lfloor n/3\rfloor\). That bound is sharp over tournaments: take \(k=\lfloor n/3\rfloor\) disjoint length-two blocks and fix their endpoints. Distinct unoriented path forests give distinct monomials in the independent edge signs of \(A\), and this monomial has nonzero coefficient. The coefficient polynomial cannot vanish on the entire sign cube.

## What a random tournament's scores do determine

Let \(A\) now be uniform, with independent unoriented edge signs, and define its centered normalized score fluctuation
\[
 Q_A=1-\frac{\|A\mathbf1\|^2}{n(n-1)}.
\]
Then
\[
 \boxed{\quad
 \frac{H(A)}{\mu_n}=1+Q_A+\tfrac12(Q_A^2-\mathbb E Q_A^2)
                         + O_{L^2}(n^{-3/2}) .
 \quad}
\]
This holds unchanged in distribution if an independent uniform switch is applied, using the scores of the switched tournament. In particular
\[
 \sqrt n\,(H/\mu_n-1)\Rightarrow N(0,2),\qquad
 n\,(H/\mu_n-1-Q_A)\Rightarrow \chi_1^2-1.
\]
These are typical fluctuation statements, not restrictions on extremal or attainable path counts. The scalar mean is the classical [Szele–Alon tournament mean](https://web.math.princeton.edu/~nalon/PDFS/hamilton1.pdf#page=1).

For the proof, group the expansion by \(k,j\) as above and divide by \(\mu_n\). These groups are orthogonal over random \(A\), since each edge monomial determines its forest. For a fixed \(B\) there are
\[
 \frac{(2k)!}{2^k k!}\binom{j-1}{k-1}(n-2k)_{2j-k}
\]
forests: pair the endpoints, allocate the half-lengths, and choose and order their internal vertices. After summing over \(B\), the group's normalized squared norm is
\[
 \frac{2^k}{k!}\binom{j-1}{k-1}
            \frac{(n-2j)!^2}{n!(n-2j-k)!}.
\]
The factorial ratio equals \((n-2j)_k/(n)_{2j}\le1/(n)_j\). Summing the remaining prefactor over \(k\le j\) gives at most \(2\cdot3^{j-1}\); also \((n)_j\ge(n/2)^j\). Therefore all \(j\ge3\) contribute \(O(n^{-3})\) to the squared norm, and the explicit group \(j=2,k=1\) has the same bound.

The \(j=k=1\) group is \(Q_A\), since its sum over endpoint pairs is \(\sum_{a<b}(A^2)_{ab}=(n(n-1)-\|A\mathbf1\|^2)/2\), with normalized coefficient \(2/(n)_2\). Its exact squared norm is \(2(n-2)/(n(n-1))\). The \(j=k=2\) group is the sum over unordered pairs of disjoint length-two paths, with coefficient \(4/(n)_4\). In \(Q_A^2/2\) these disjoint products have coefficient \(4/(n)_2^2\), whose relative difference is \(O(n^{-1})\). Identical paths give exactly \(\mathbb E Q_A^2/2\); the remaining overlapping path pairs cost only \(O(n^{-3})\) in squared norm after centering. For pairs sharing a vertex but no edge, there are \(O(n^5)\) products with multiplicity \(O(1)\) for any four-edge monomial. For pairs sharing an edge, the product leaves two edges. If those two edges are disjoint, the lost edge has only \(O(1)\) choices; if adjacent it has \(O(n)\), but there are only \(O(n^3)\) adjacent pairs. In either case the sum of squared multiplicities is \(O(n^5)\), multiplied by \(O(n^{-8})\). This proves the boxed expansion.

To see the normal limit for \(Q_A\), write \(A\mathbf1=BX\), where \(B\) is the signed vertex-edge incidence matrix of the complete graph and the \(X_e\) are independent fair signs. The centered squared norm equals \(X^\top(B^\top B-2I)X\). Replace each \(X_e\) by a standard Gaussian in that off-diagonal quadratic divided by \(n^{3/2}\). In each replacement, condition on the other variables and Taylor-expand any bounded smooth test through degree two; the moments through degree two match, and the linear coefficient of the replaced variable has third absolute moment \(O(n^{-3})\), since it uses \(O(n)\) other variables with coefficients \(O(n^{-3/2})\). The total error over \(O(n^2)\) edges is \(O(n^{-1})\). For Gaussian inputs \(BB^\top=nI-J\), so \(B^\top B-2I\) has eigenvalues \(n-2\) with multiplicity \(n-1\) and \(-2\) on the complement. Its centered quadratic divided by \(n^{3/2}\) is asymptotically \(N(0,2)\) by the chi-square CLT on the first block; the second block has normalized variance \(O(n^{-1})\). The sign of \(Q_A\) changes nothing. The second weak limit follows from the boxed expansion and the exact squared norm.

## Exact-score and mod-two data still do not give the exact count

Here is a minimum-size balanced example (block size \(k=2\), six labeled vertices \(0,\ldots,5\)). Encode the outgoing arcs as binary row masks. The original and its switch across \(\{0,1\}\) are
\[
 (36,25,2,5,13,30),\qquad (24,37,1,6,14,29).
\]
Both are strongly connected, and at every vertex the cross-cut outdegree equals its cross-cut indegree, so the exact score vector is preserved. All balanced three-block arc counts agree mod 2: if \(|U|=|V|=k\) are two observed disjoint blocks, the number of toggled entries between them has parity \(k(|U\cap\{0,1\}|+|V\cap\{0,1\}|)=0\). Nevertheless the spanning path counts are \(33\) and \(29\).

For an exact replay use \(d(\{v\},v)=1\) and
\[
 d(S,v)=\sum_{u\in S\setminus\{v\},\,u\to v}d(S\setminus\{v\},u).
\]
The full endpoint rows are respectively \((4,5,8,7,5,4)\) and \((5,3,9,5,4,3)\). In both boards every vertex's transitive closure contains all six vertices. Thus the degree-two score term and even the typical next fluctuation order are not a replacement for the higher exact path reads on individual fibers.
