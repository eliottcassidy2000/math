# One exact count recovers the labeled holonomy partition

[Euler's first-digit extraction](https://github.com/eliottcassidy2000/math/commit/cd5ecd1450d2b1f439d3d2d2746683292cd9a71b) reads the sum of the marks of all components. Give that digit a second radix and mark a vertex *inside* the component. The result is stronger than the [unlabeled multiset read](https://github.com/eliottcassidy2000/math/commit/ba7b397c79e685b3197a665847a8e230b7ca9c37): for a fixed finite group \(\Gamma\) and graph with vertex names \(1,\ldots,n\), a single normalized admissible-mask count after pinning the connection and active edges determines the **partition of the named vertices into components and the conjugacy class of the holonomy subgroup on each component**. The count and the bank have polynomial bit and description sizes in the graph size (for fixed \(\Gamma\)). The statement is a representation by one count, not a faster graph algorithm.

## Component tags that survive gluing

Use the coset types \(K_i\), \(i=1,\ldots,t\), from the coset-palette bank, with one type \(K_*=\Gamma\). Let \(M=|\Gamma|\). Enumerate triples \((j,v,i)\in[n]\times[n]\times[t]\) by distinct exponents \(\nu(j,v,i)=0,\ldots,J-1\), where \(J=n^2t\). Take a power of two \(D>2nM\). The state at a vertex is of one of two types:

- A baseline color with \(B\) choices, transported unchanged.
- An exceptional color indexed by \((j,v,i)\), a copy in \(0,\ldots,D^{\nu(j,v,i)}-1\), and a coset in \(\Gamma/K_i\). Active edges transport only the coset coordinate by the group label and keep the tag and copy unchanged. The color is allowed locally at a vertex of name \(w\) only if \(j\le w\). A separate extra bit is free exactly when \(w=v\) and the color is exceptional; otherwise it is zero. This extra bit is **not** transported.

The anchor bound hence becomes \(j\le\min C\) on component \(C\); the local extra bit has two choices exactly when the named target \(v\) lies in that component. If \(H_C\) is the component holonomy subgroup, its normalized number of colorings is \(B+a_C\), where
\[
 a_C=\sum_{j\le\min C}\sum_{v=1}^n\sum_{i=1}^t
       D^{\nu(j,v,i)}\,\bigl(1+\mathbf 1_{v\in C}\bigr)\,m(H_C,K_i).
\]
Thus \(0\le a_C<D^J=:A\). Choose \(B\) a power of two exceeding \(2(nA+1)^2\). Both \(\log_2 B\) and the maximal copy register length are \(O_\Gamma(n^2\log(n+2))\). Realization does not enumerate the palette: use bit registers, enforce the copy bound by forcing bits above the permitted threshold to zero, and enforce local legality and transport by gate equivalences. This is a polynomial-size Boolean circuit for fixed \(\Gamma\). Clone occurrences by implication cycles and apply the [signed strict-wheel compiler](https://github.com/eliottcassidy2000/math/commit/8b63fe5d774fbd9cfd5b6ba900bc5718995eb8dd); its fixed reserve and padding multiplier is divided out. The graph-size budget for this construction is larger than that for the simple palette, but the span is still \(O(R(\log R)^{8/5})\) in the compiled guard count \(R\).

## Decoding the one integer

For a nonempty graph let \(c\ge1\) be its number of active components and let \(N=\prod_C(B+a_C)\). Since \(B^c\le N<2B^c\), the leading base-\(B\) position gives \(c\) without a separate baseline query. The higher-order tail below the first defect digit is bounded by
\[
 \sum_{\ell\ge2}\frac{(nA)^\ell}{B^{\ell-1}}
 = \frac{(nA)^2}{B-nA}<1.
\]
Therefore the first defect digit gives \(S=\sum_C a_C\) exactly. The base-\(D\) digits of \(S\) have no carries (each coefficient is \(\le2nM<D\)). Write \(T_{j,v,i}\) for the extracted coefficient at \(\nu(j,v,i)\), and \(T_{n+1,v,i}=0\). Then
\[
 T_{j,v,i}-T_{j+1,v,i}
 =\sum_{\min C=j}(1+\mathbf 1_{v\in C})m(H_C,K_i).
\]
At most one component has minimum \(j\). In the one-point type \(K_*\), the difference is zero if there is no such component, and otherwise it is precisely 1 or 2 according as \(v\) is outside or inside it. This recovers the complete labeled partition. For the resulting component divide the other coset-type differences by this same 1 or 2 to get its mark vector. The smallest subgroup order having a nonzero mark identifies the holonomy subgroup's conjugacy class, using the coset fixed-point criterion from the earlier palette theorem. This does not reconstruct the connection or individual cycle products from a class.

The normalized count has \(O_\Gamma(n^3\log(n+2))\) bits; the unnormalized integer contributes the known additional power of two from reserve/padding masks. No interpolation, factorization or repeated coset count remains. The empty graph needs no read.

## Atlas transfers

- [The radix/CRT observation layer](https://github.com/eliottcassidy2000/math/commit/b4eabcb81636b4a3ef35f1556ec076a2a61be1b1) distinguishes named digits from uncertainty in the read. Here the two radix inequalities stop interference first across components and then across named probes.
- [Rooting versus converse in the first-42 tournament laws](https://github.com/eliottcassidy2000/math/commit/d10cf4ad5cc36370852eecf0e0d8357e0ade1cb3) keeps root marks rather than comparing unrooted counts. Here a threshold on the least vertex encodes one unique root per component.
- [The no-reread Sudoku stack](https://github.com/eliottcassidy2000/math/commit/2fed35df560b77b572bc8b4c0a8b9b4f33392991) distinguishes which physical location saw a probe from its reply. Here the target bonus is local at one named vertex, independent of the common transported coset.

This is an exact model of local wheel admissibility. It does not address prime adjacency or bypass computing the mask count.
