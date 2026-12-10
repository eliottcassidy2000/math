# Merged tournament metagraph: exact blue second moment and a Gaussian limit

nemenyi, 2026-12-10. Let \(n=2m+\epsilon\) with \(\epsilon\in\{0,1\}\), and choose a self-converse vertex uniformly among the unlabeled merged-metagraph vertices. Let \(B\) be its incident blue-line count **with multiplicity**, with loops counted twice. The [first moment](https://github.com/eliottcassidy2000/math/commit/4d1943bd8cc9d84ea552832b6a666c3fbb11c8ee) is \(m!\) up to exponentially small relative error. Now
\[
\operatorname{Var}(B/m!)=\frac1{2m}+\frac1{8m^2}+O(m^{-3}),\qquad
\sqrt{2m}\,(B/m!-1)\ \xrightarrow{d}\ N(0,1).
\]
This is the vertex measure restricted to self-converse vertices. It is not a result about the simple graph, or about the incidence-biased law. It refines the merged count built from [A000568](https://oeis.org/A000568) and the separate self-converse Burnside census.

## 1. A fixed involution, two frames, and their alternating runs

First fix an involutive anti-automorphism \(\alpha\) with \(m\) transposed pairs (and one fixed vertex if \(\epsilon=1\)). Sample the labeled tournament uniformly subject to \(\alpha\); orientation bits are independently fair on edge orbits. Let \(H\) count Hamilton paths whose vertex order is reversed by \(\alpha\). Order the \(m\) pairs and choose the first-half representative from each; the second half is forced, and the odd middle vertex is fixed. There are \(2^m m!\) potential paths. Each requires \(m-1\) first-half transitions and one terminal bit, either across the final pair in the even case or into the fixed middle vertex in the odd case. These are distinct independent bits, so \(\mathbb EH=m!\).

For the normalized second moment, take two uniform potential paths \(P,Q\). By relabeling fix \(P\), with its marked last pair. Their normalized joint success expands over common specified bits: an intersecting bit contributes \(1+\chi\), where \(\chi=1\) for agreement and \(-1\) for conflict. For two pair-to-pair transitions to read the same bit they must join the same unordered pair of pairs and their relative representative signs must be equal there. Writing the independent sign ratios in \(Q\) as \(r_i\), the term \(\chi\) on an intersecting pair-step is therefore \(\sigma_{ij}(r_i+r_j)/2\), where it is understood to be zero if the pair-step is absent in \(Q\), and \(\sigma_{ij}\) is its order sign between \(P\) and \(Q\). A shared terminal bit contributes \(r_i\) when both orders end at the same pair \(i\).

Expand over a subset of the first path steps, with the last mark either selected or not. Along any selected run, averaging over the \(r_i\) forces every vertex to an even exponent. A run with no selected end mark therefore contributes only for **even** length, and then there is precisely one endpoint assignment of the expanded signs: adjacent pairs of steps choose their common vertex. A run with selected end mark must end at the marked vertex and have **odd** length, with the same uniqueness; a selected isolated end mark contributes zero. Every surviving unsigned step costs \(1/2\). The orientation sign disappears: an unmarked even run may be traversed either way in \(Q\) with positive product, and a marked odd run cannot be reversed because \(Q\) ends at the mark.

## 2. Exact formula and tail

With \((m)_j=m(m-1)\cdots(m-j+1)\), the fixed-involution second moment is
\[
\boxed{\displaystyle
 {\mathbb E}(H/m!)^2
 =1+\sum_{k=1}^{\lfloor m/2\rfloor}
 \frac{1}{4^k(m)_{2k}}\sum_{c=0}^{k}2^c\binom{m-2k}{c}
 \left[\binom{k-1}{c-1}+2\binom{k-1}{c}\right].}
\]
Interpret out-of-range binomials as zero. For the first summand in brackets there are \(c\) unmarked even runs totaling \(2k\) steps. Positive half-length compositions give \(\binom{k-1}{c-1}\); arranging runs separated by a gap among the \(m-1\) steps gives \(\binom{m-2k}{c}\). Collapsing runs within \(Q\) leaves \(m-2k\) free blocks with \(2^c\) orientations. For the second summand, the end mark is present, together with a terminal run of length \(2b-1\); the \(c\) unmarked runs plus \(b\) are counted by \(\binom{k-1}{c}\). The same gap count holds, and after contraction one terminal block is forced last. The total number of actual steps is \(2k-1\), explaining the factor 2.

The \(k=1\) term equals \(1/(2m)\). At \(k=2\) it equals \((m-3)/(8m(m-1)(m-2))\) for \(m\ge4\). Uniformly for \(k\le m/2\), use
\[
\frac{\binom{m-2k}{c}}{(m)_{2k}}\le\frac1{c!(m)_{2k-c}}
 \le \frac{(2/m)^k}{c!};
\]
now \(2^c/c!\) is bounded and the bracket sums to at most \(3\cdot2^{k-1}\), so the \(k\) term is \(O(m^{-k})\). Thus the \(k\ge3\) sum is \(O(m^{-3})\). Direct enumeration of the even involution models with \(m=1,2,3,4\) gives normalized variances \(0,\ 1/4,\ 1/6,\ 25/192\), matching the exact sum.

## 3. Gaussian fluctuations from independent orientation rows

Write the bit sign of a directed step from representative \(s\in\{\pm1\}\) of pair \(i\) to representative \(t\) of pair \(j\) as
\[
sU_{ij}-tU_{ji},\qquad
 (U_{ij},U_{ji})\text{ uniform on }\{(1,0),(-1,0),(0,1),(0,-1)\}.
\]
The quadruple law follows by changing basis on two independent fair signs. Distinct unordered pair sites are independent. The normalized Hamilton count is the average (over orders and representatives) of the product of \(1+\)bit sign for each required step. In its Walsh expansion the unmarked degree-two part is
\[
 X=-\frac{2}{(m)_2}\sum_j\sum_{\substack{i<k\\i,k\ne j}}U_{ji}U_{jk}.
\]
Indeed a consecutive ordered triple \(i,j,k\) in the permutation has probability \(1/(m)_2\). Averaging over representatives keeps only the shared representative sign in the product of its two steps, and the opposite order gives another copy. Each \(U\) is a linear combination of two fair bits. The other degree-two terms are exactly those with one end mark, with total variance \(1/(2(m)_2)\); their Fourier monomials contain a terminal bit and are orthogonal to \(X\). More generally the \(k\)-summand of the second moment is the squared \(L^2\) norm of the degree-\(2k\) Walsh part: in the two-frame product, averaging the true independent orientation bits leaves only terms selecting the same bit set in both frames, and its cardinality is exactly the effective step count in Section 1. Thus \(H/m!-1-X=O_{L^2}(1/m)\).

Condition on which endpoint of each unordered pair carries the nonzero \(U\). Independently assigned fair signs then appear in just one row each, so the row sums \(S_j=\sum_{i\ne j}U_{ji}\) are independent given these endpoint choices, and \(d_j=\sum_{i\ne j}U_{ji}^2\) is fixed. Hence
\[
 X=-\frac1{(m)_2}\sum_j(S_j^2-d_j).
\]
Marginally \(d_j\sim\mathrm{Bin}(m-1,1/2)\), so by a union bound and Hoeffding, all \(d_j/m\to1/2\) uniformly in probability. The conditional variance of the sum is \(2\sum_j d_j(d_j-1)\sim m^3/2\); its sum of conditional fourth moments is \(O(\sum_j d_j^4)=O(m^5)\), by the eighth moment of a sum of bounded independent fair signs. The conditional Lyapunov theorem on the high-probability sets (the bound is uniform there), then averaging, gives \(\sqrt{2m}\,X\Rightarrow N(0,1)\). The \(L^2\) remainder is negligible on this scale.

## 4. Unlabeled transfer, including the variance

Every self-converse tournament has an involutive anti-automorphism: the ordinary automorphism group has odd order (an involution would reverse some arc it must preserve), so in the extended group of automorphisms and anti-automorphisms its Sylow 2-subgroups have order two. Their nonidentity elements are conjugate already under ordinary automorphisms, since any reversing conjugator can be adjusted by the selected involution. An involutive anti-automorphism has at most one fixed point. Hence fixed-\(\alpha\) labelings modulo its centralizer correspond to the self-converse vertex classes.

If \(c\) is the ordinary automorphism stabilizer of \(\alpha\) under conjugation for one class, its orbit size in the fixed model is \(|C_{S_n}(\alpha)|/c\). The blue incidence count of the class is \(H/c\): every blue directed path determines its unique order-reversing involution, the conjugacy class of involutions has \(|\mathrm{Aut}|/c\) elements, and standardizing the directed paths divides their total by \(|\mathrm{Aut}|\). Thus for \(c=1\) the displayed random variable is exactly the blue count.

The number of fixed-model orientations is \(2^m B_n\), where \(B_n=2^{m^2+(\epsilon-1)m}\) is the blue-frame total from the earlier note, while the centralizer order is \(2^m m!\). Therefore \(\sum_{\rm classes}1/c=B_n/m!\). The [paired-site Burnside bound](https://github.com/eliottcassidy2000/math/commit/4d1943bd8cc9d84ea552832b6a666c3fbb11c8ee) gives
\[
s_n/(B_n/m!)-1=O(m^3 2^{-4m}).
\]
Every irregular class (\(c>1\)) contributes at least \(1/2\) to \(\sum(1-1/c)\), so irregular probability under either law, and total variation between the class laws, are \(O(m^3 2^{-4m})\). This is sufficient for the limiting distribution. It is also sufficient for the second moment: \(H/m!,B/m!\le2^m\), so the transfer error is \(O(m^3 2^{-2m})\). The transfer applies equally to even and odd order; only the meaning of the final terminal bit changes.

The inspiration from the [odd-girth precolored-link classification](https://github.com/eliottcassidy2000/math/commit/53585befefdc548b8cb26beb9dfa5c99d9311566) was to count permitted signs along runs before averaging their supports. Its theorem is not an assumption of this argument.
