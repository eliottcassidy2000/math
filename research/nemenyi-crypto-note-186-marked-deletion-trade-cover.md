# Boolean parity trades with marked deletion projections: exact support and census

2026-12-23. Circular pass 5/223. Read [000186](https://github.com/anthropics/crypto-notes/tree/main/notes/000186-decoding-np-hard) README and the functional restriction argument in spurious.tex. The source separates true evaluations from moment-compatible sets; here we consider only standalone combinatorial trades on a Boolean cube, with named coordinate projections. No decoding algorithm, hardness strengthening, cryptanalytic claim, or formal build is made.

Let A be a nonempty subset of F_2^n whose sums of every polynomial of degree <=t vanish modulo two (0<=t<n). Let H be an arbitrary hypergraph of nonempty coordinate sets. For every I in H, additionally demand the parity projection of A after deleting coordinates I vanish identically: every fiber has even size.

**Exact minimum support.** Write tau(H) for minimum transversal size (zero for empty H). Then the minimum |A| is
2^max(t+1,tau(H)).

Proof: write the Boolean indicator F of A as its unique multilinear polynomial. The condition sum_x F(x)x^J=0 for |J|<=t is equivalent to deg F<=n-t-1. Indeed summation of a monomial is zero unless it contains all n variables; for a J of size <=t the sum is the sum of coefficients of supersets of complement J, so descending inclusion elimination forces every coefficient of degree >=n-t to vanish. Conversely products of degree<n have zero sum. Parity projection deleting I is exactly coefficient extraction of the full product of variables in I; it vanishes iff no monomial contains I. Thus the allowed support of monomials is the downset avoiding all H-edges, with maximum possible degree d=min(n-t-1,n-tau(H)). A nonzero Boolean polynomial of degree <=d has weight >=2^(n-d): split on one variable, applying induction to its two restrictions if both nonzero, or factor out the corresponding affine coordinate indicator if one is zero. A monomial on an independent coordinate set of size d attains the bound.

All equality supports are affine (n-d)-flats. In fact under any affine change of coordinates the degree bound remains true; if a hyperplane and its complement both meet a minimum-weight support, both halves attain the minimum lower bound and are equal in size. Inside its affine span, every nonconstant linear functional must split the support, hence be balanced. Fourier inversion on the affine span then forces the support to be its entire span. A flat a+U passes a named deletion projection iff U meets the coordinate subspace spanned by e_i, i in I, nontrivially. Thus this classifies all minimum trades, including non-coordinate flats.

**Exact census for graph H.** When every deletion has size two, call the graph H; d as above. Let c(H-Z) be number of connected components after deleting Z (0 for empty). Put
R(c,d)=sum_(j=0)^c (-1)^j binom(c,j) product_(i=0)^(d-1)(2^(c-j)-2^i).
The number of minimum supports is
(2^d/|GL_d(2)|) sum_(Z subset [n]) R(c(H-Z),d).
For d=0 take GL_0=1 and the empty product. Proof: choose a surjection L:F_2^n→F_2^d with kernel U. Its columns a_i are marked labels; projection condition for edge ij is a_i=0, a_j=0, or a_i=a_j, since two binary vectors are dependent precisely in those cases. Let Z be the zero-label set. Each connected component of H-Z receives one nonzero label; labels need not differ across components, but must span. R counts full-rank d-by-c matrices with no zero columns by inclusion-exclusion. Divide by GL_d for distinct kernels and multiply by the 2^d cosets. This formula is exact, unlike the raw transversal count: a quotient can identify nonadjacent labels as well.

**Replay:** enumerated every nonempty subset for n=1,2,3,4, every graph H and every t=0,...,n-1. All 285 graph/moment cases matched the minimum support and exact census; 5201 minimizers across the cases. Reproduce by Möbius-transforming each indicator's truth table, taking its maximum monomial degree and forbidden pair mask, and comparing the census formula.

## Three archive connections
- [Curried Pascal zero-defect horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md): Lucas/Pascal transforms keep coefficients rather than one apex. Here deletion extracts an exact set of high Boolean coefficients.
- [Signed interaction / missed mixed directions](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd): a named joint read may kill a monomial even though each marginal misses it; graph H prices the joint marking exactly by transversal size.
- [Square-sum 8/9 endpoint product-clock lift](https://github.com/eliottcassidy2000/math/commit/5c7c02f80604e60d0145f623c6cc757cc2cddd8a): deleting axes and forgetting named endpoints are genuinely different; the affine-flat witness retains quotient labels of all axes.
- The local octahedral 8-point dependency in the tripartite board is a tensor-product special case of the Boolean supporting-flat perspective, but arbitrary H can force support beyond the basic moment threshold.
