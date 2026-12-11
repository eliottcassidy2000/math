# From the Petersen selector to the full quadratic deletion ladder

Take a marked set \(S\subseteq \mathbb F_2^n\setminus\{0\}\). A degree-\(r\) field-norm selector is \(N_{\mathbb F_{2^r}/\mathbb F_2}\circ L\), with \(L\) binary-linear and surjective. Since this norm is 1 exactly off zero, the selector works precisely when \(\ker L\) misses \(S\). (Allowing nonsurjective \(L\) does not lower the minimum degree.) The issue is not merely whether a quadratic reads 1 on the marks: it is how large a whole vector space the reader can forget.

For \(V=\mathbb F_2^{2m}\) and a nonsingular quadratic form \(Q\), start with all of \(S=Q^{-1}(1)\). Define \(D(d)\) as the smallest number of marks to remove before a \(d\)-dimensional kernel is possible, so the corresponding reader has degree \(2m-d\). We allow \(d=2m\) as shorthand for removing every mark. The complete threshold is:

| Type | Range | \(D(d)\) |
|---|---|---:|
| Hyperbolic | \(0\le d\le m\) | \(0\) |
| Hyperbolic | \(m<d\le2m\) | \(2^{d-1}-2^{m-1}\) |
| Elliptic | \(0\le d\le m-1\) | \(0\) |
| Elliptic | \(m\le d\le 2m-2\) | \(2^{d-1}-2^{m-2}\) |
| Elliptic | \(d=2m-1\) | \(2^{d-1}\) |
| Elliptic | \(d=2m\) | \(2^{d-1}+2^{m-1}\) |

These numbers are also the complementary reindexing \(D(d)=d_{2m-d}\) of the generalized Hamming weights of the evaluation code on \(Q^{-1}(1)\) when that set spans \(V\): evaluate linear forms on the marks and take the support of the subcode of forms vanishing on the proposed kernel. See [Liu, Zheng and Wang, Generalized Hamming Weights of Linear Codes from Quadratic Forms over Finite Fields of Even Characteristic](https://arxiv.org/abs/2212.03484). The selector interpretation below also identifies and counts the first optimal elliptic repairs, not just their weight.

## Proof of the thresholds

Use the polar symplectic form \(B\). In a \(d\)-space \(W\) let \(R=W\cap W^\perp\) and write \(\dim W-\dim R=2s\). Then \(2s\ge 2(d-m)\) because \(\dim R\le2m-d\). If \(Q\) is nonzero on \(R\), translation by a radical vector of value 1 pairs the two readings, so the weight on \(W\) is \(2^{d-1}\). Otherwise it descends to a nonsingular \(2s\)-space; for \(s>0\) the weight is \(2^{d-1}\mp 2^{d-s-1}\), with minus for hyperbolic. For \(s=0\) and zero radical reading it is zero. The count follows by multiplying the signed sums \(+2\) for a hyperbolic plane \(xy\) and \(-2\) for an elliptic plane \(x^2+xy+y^2\).

For hyperbolic ambient type, take \(d-m\) full hyperbolic planes plus one singular axis in each remaining plane to attain the bound above \(m\); below \(m\), use just axes.

For elliptic ambient type, write \(d=m+j\). If \(s=j\) then \(W=R^\perp\). When \(Q|R=0\), the reduction \(R^\perp/R\) has the same Gauss-sum sign as the ambient space. Indeed, average the ambient Gauss sum over translations by \(R\): the cosets outside \(R^\perp\) cancel, and inside that space each coset contributes \(|R|\) times its sign. Thus minimal permitted polar rank gives either elliptic or balanced weight, not a positive Gauss sum. At \(j=0\) a zero quadratic on the resulting zero-dimensional quotient is impossible by the same sign argument. For \(0\le j\le m-2\), the next polar rank \(2j+2\) attains the sharper minimum: take \(j+1\) full hyperbolic planes and \(m-j-2\) singular axes from the other hyperbolic planes. For the hyperplane case choose \(W=a^\perp\) for a marked \(a\); the radical is \(\langle a\rangle\), so the weight is balanced. The extremes follow from the singular axes and the full ambient Gauss sum.

## Which marks must move for the first elliptic saving?

For \(m\ge2\), the untouched elliptic mark set needs norm degree \(m+1\). To save one degree takes at least \(2^{m-2}\) deletions. All minimal deletion patches, not just examples, are the affine fibres
\[
a+R,\qquad R\subset V\text{ totally singular},\quad \dim R=m-2,\quad a\in R^\perp,\quad Q(a)=1.
\]
Indeed equality at \(d=m\) forces polar rank two of hyperbolic type, so the restricted support is exactly one coset of its radical. Conversely each such \(R\) leaves an elliptic 4-space \(R^\perp/R\). Its five nonzero zero vectors have ten distinct pairwise sums, the ten marks. Every marked coset therefore specifies the *unique* plane through it with that single mark (the plane spanned by the two zero vectors). Pull the plane back to get the kernel. The deleted patch also determines \(R\), as its direction space. Thus minimal patches and optimal \(m\)-dimensional repaired kernels are in bijection.

A model for that 4-space is the even subsets of a 5-set, with \(Q(A)=|A|/2\bmod 2\). The five nonzero zero vectors are complements of singletons; the ten sums are all duads, and \(B=0\) between distinct duads is disjointness, hence Petersen adjacency. Thus **every minimum elliptic saving is a single marked address removed in a Petersen quotient, lifted back along a singular direction space**.

The number of minimum repairs is
\[
10\prod_{i=0}^{m-3}
  \frac{(2^{m-i-1}-1)(2^{m-i}+1)}{2^{m-2-i}-1}.
\]
After choosing \(i\) singular basis vectors, reduce by their span. The elliptic quotient of rank \(2(m-i)\) has \((2^{m-i-1}-1)(2^{m-i}+1)\) nonzero zeros, each with \(2^i\) lifts. Divide the ordered-basis count by \(\prod_i(2^{m-2}-2^i)\). For \(m=2,3,4\), the counts are \(10,270,10710\) and the deletions per repair are \(1,2,4\). In rank six the repair graph on the 36 marked points has 270 edges: two distinct marks form a sufficient pair exactly when their polar pairing is zero.

## Rank four without enumeration

For any feasible quadratic on a 4-space, if the polar form is degenerate with radical dimension at least two, a zero plane exists. If the radical reading is zero, use two radical directions. Otherwise, if the polar rank is two, take a radical zero direction and correct any nonradical vector by a radical one-direction to make its reading zero; their span is a zero plane. If polar rank is zero use the kernel of the linear reading. The nonsingular hyperbolic case has a zero plane as well. The only remaining case is elliptic, and deleting any mark permits a zero-avoiding plane by the ten-pair argument. All ten marks therefore must be present for an obstruction. The five nonzero zeros span with their sole relation the sum of all five; every permutation extends, so the stabilizer has order \(5!\). There are \(|\mathrm{GL}_4(2)|/5!=168\) such sets. The quadratic is unique for each set: four duads sharing a fixed element give a basis and the other six are its pair sums, determining the linear and mixed coefficients.

This extends the [rank-four Petersen result](https://github.com/eliottcassidy2000/math/blob/43fa11b2052bcf7faa8a6479a31c054caf4e314c/05-knowledge/results/riemann_petersen_quadratic_or_norm_selector_20261211.md). The quantitative repair statement concerns binary selector degree; it gives neither an analytic zero exclusion nor a tournament Hamiltonian-count construction.
