# Near-critical unweighted mark collisions complete to a single circuit shear

Euler's sharp cube argument bounds a nonextendable \(d\)-mark comparison by density \((d+2)/2^d\), and the equality case is a subspace plus the cosets of a circuit, with a shear on one coset. The same structure in fact holds with **missing points**. A nonextendable comparison near the bound is the restriction of a critical-density shear; one can complete both supports without changing the given comparison.

**Stability theorem.** Suppose two spanning binary column dictionaries of rank \(r\), with zero adjoined, have a bijection fixing zero and preserving all named unweighted ranks of sets of at most \(d\) types. Assume \(d\ge3\) and common density
\[
 \rho>\frac{d+2-\eta}{2^d},\qquad
 \eta=\begin{cases}1/3&d=3,\\3/8&d\ge4.\end{cases}
\]
If the bijection does not extend linearly, then, up to linear coordinates on both sides, it is obtained from two copies of the critical example by deleting corresponding points. The critical example is the common subspace \(K\) and \(d+1\) cosets whose quotient labels are a circuit, with the comparison equal to the identity except for a translation by a fixed nonzero \(h\in K\) on one coset.

## 1. Complete the scalar graph

The rank data preserve all short zero-sum relations in both directions: every such relation is a sum of circuits in its support, and minimal dependent subsets are detected by the ranks. Choose a linear scalar component of the comparison which is not the restriction of a linear scalar functional on the source. Its graph \(A\) spans one extra dimension, with vertical bit \(e\). A shortest representation of \(e\) uses \(k\ge d+1\) distinct independent points \(b_1,\ldots,b_k\) of \(A\). Set \(B=\langle b_i\rangle\) and view \(A\) in slices over \(Q=(G\oplus\mathbb F_2)/B\), using a fixed linear choice of coset representatives.

Two graph points in the same slice differ in at most two basis bits, or they could replace at least three of the \(b_i\) and shorten the representation. Each slice has at most \(k+1\) points. Indeed, translate a point to zero; the other points have weight one or two, the two-subsets pairwise intersect, and any singleton lies in every two-subset. A pairwise intersecting family of edges is a star or at most a triangle. In dimension \(k\ge4\), equality is precisely a radius-one Hamming ball. The resulting bound \(\rho\le(k+1)/2^{k-1}\) and our lower bound force \(k=d+1\); for \(k\ge d+2\) this upper bound is already at most \((d+3)/2^{d+1}\). The zero slice is already full, since it contains \(0,b_1,\ldots,b_k\).

Call a slice good if it is a full ball. The mean number of missing points per slice is \(k+1-\rho2^{k-1}<\eta\); hence the good slices have density \(>1-\eta\) in \(Q\). Write \(c(q)\in B\) for the good centers, \(c(0)=0\).

For three distinct nonzero good indices \(q,s,q+s\), their center sum must be zero. Otherwise, by changing at most one bit in each of the three balls, the three chosen points can sum to a vector of weight at least four in \(B\): starting from a nonzero vector, turn on missing bits to reach weight four if it is not already there. These three points and the unused basis bits would give \(e\) with fewer than \(k\) summands. This proves the triangle equations on the good centers. By the [three-mark extension theorem above \(5/8\)](slack_seminar_three_mark_sharp_five_eighths_column_density_20261210.md) (its extension argument works for arbitrary triangle maps to a binary vector space), \(c\) extends linearly to all \(Q\).

Every thin slice lies within the ball about its predicted center. In a bad slice \(q\), express \(q=s+t\) with two good indices, possible by their density \(>1/2\). A point displaced by at least two bits from \(c(q)\), plus the two good balls, can again sum to a vector of weight at least four in \(B\). This would shorten \(e\); hence the displacement is at most one. Therefore \(A\) lies in the straightened product of a subspace with one ball, and contains every ball point on each good slice. Projecting away \(e=\sum_i b_i\) gives \(K\) plus \(k\) circuit cosets in the source; each of the \(k+1\) types is present at each good common-subspace coordinate.

## 2. Complete the full comparison, not just one scalar component

Use \(q\in K\) as the common-subspace coordinate, with \(G_0\) the good subset just constructed, and \(v_i\) as rail representatives. The given comparison \(f\) on \(G_0\subset K\) again satisfies triangles. It extends linearly to \(L:K\to G'\) by the same \(5/8\) theorem. The extension is injective: each nonzero \(q\) is the sum of two distinct members of \(G_0\), and their images under the injective comparison are distinct.

For each occupied rail, \(f(v_i+q)+L(q)\) is constant:
* If \(d\ge4\), for any two occupied positions \(q,s\), express \(q+s=a+b\) with \(a,b\in G_0\). The four-point relation gives the claim (if either \(a\) or \(b\) is zero, reduce to a triangle).
* If \(d=3\), choose \(t\in G_0\cap(q+G_0)\cap(s+G_0)\); it exists because the good density is \(>2/3\). The site \(v_i+t\) is present, and each of the two steps to it is a triangle with a good point of \(K\).

On the base fiber, any occupied point outside \(G_0\) is a sum of two members of \(G_0\), so \(f=L\) there as well. Write \(w_i\) for the fixed offset on rail \(i\). Modulo \(L(K)\), any relation on at most \(d\) of the \(w_i\) would violate rank preservation: if there are at least two rails, use two good coordinates to absorb the putative \(K\)-component (their sums cover \(K\)), thereby finding a forbidden relation among the original sites. A relation involving just one rail would give an actual collision with a point in the base fiber by the same sum-cover property on good coordinates. Thus the \(k=d+1\) target quotient labels form a circuit in the dimension-\(d\) target quotient.

A linear isomorphism can now match \(L\) and any \(d\) rail offsets. After that identification only the last rail differs, by translation by \(\sum_i w_i\in L(K)\). Its residual translation cannot vanish without giving a linear extension of the original \(f\). Fill in the missing sites on all rails using this shear, completing the comparison. Conversely the filled comparison still preserves all short relations: a zero-sum on at most \(d\) points contains each nonzero quotient type an even number of times, because the only nontrivial quotient circuit uses \(d+1\) types.

The resulting statement is stronger than an average error bound: inside this density window **every observed point**, including in each thin slice, is compatible with the same completed obstruction.
