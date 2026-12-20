# Tate determinant geodesics have actual intermediate curves

Work over a finite extension K of Q_p with split Tate curves E_q, v_K(q)>0, and the full integral p-adic Tate modules. This extends the [integral boundary checkpoint](../05-knowledge/results/absolute_shtuka_integral_research_20261209/README.md) and the [determinant tree](tate-integral-modification-determinant-tree.md). The latter left open whether its graph's shortest paths can be realized by intermediate Tate parameters. They can, with one possible zero-length comparison at the join. This comparison may fail to be an algebraic isogeny of degree one.

## Every parent ball is realized by a canonical isogeny

Use the notation of the determinant-tree note: the coordinates of a parameter in the pro-p completion of K× are (m,t,epsilon), with m>0 its valuation, t its free-unit component, epsilon torsion of order dividing p^s, and r=v_p(m). For the fixed free slope t/m, the labeled ball is
```
B(q)=epsilon/m + p^(s-r) Z_p.
```
Under q→q^p, all three coordinates multiply by p. The center is unchanged modulo the new radius lattice: reducing p·epsilon modulo p^s changes the center by a multiple of p^(s-r-1). The radius exponent decreases by one. Thus this is precisely the unique *larger* neighboring ball, realized by the actual degree-p isogeny z↦z^p of Tate curves, from E_q to E_(q^p). Its dual is the degree-p map z↦z in the reverse direction, by [Tate uniformization](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf).

Take two parameters of the same free slope. Follow powers of p until their first common ball of exponent s-R. The two exponents of the powers are alpha=R−r_i and beta=R−r_j. Both ascents are represented by actual curves, even though the two curves at the join need not be isomorphic. At the common ball their full integral p-adic Galois modules are isomorphic with unit determinant. Traversing upwards, then this zero-length comparison, then downwards gives the tree distance alpha+beta with exactly that many degree-p moves. If the free slopes differ, even rational comparison of nonzero determinant is impossible in this chart.

**Factorization of any integral comparison.** In compatible triangular frames a comparison T has diagonal (a,d) and upper right entry b. The determinant-tree relation forces a/p^alpha and d/p^beta to be integral, and both are units when T has minimal length. More explicitly, the triangular determinant formula gives valuations alpha+v_p(x), beta+v_p(x) after absorbing the compulsory torsion factor in the minimal diagonal. In compatible root frames the degree-p moves compose to diag(p^alpha,1) on the way up and diag(1,p^beta) on the way down. Hence the middle map has diagonal (a/p^alpha,d/p^beta) and the same off-diagonal entry b. It is integral and Galois-equivariant by cancellation over Q_p. This factors *the given comparison*, not merely its index. The determinant unit squareclass resides entirely at that join after removing the degree-p factors.

## Why a zero-length join can still have positive algebraic cost

Let g=gcd(m_i,m_j), A=m_j/g, D=m_i/g and eta=q_i^A/q_j^D. Equal free slope implies eta lies in the roots of unity of K: the valuations and free unit coordinates cancel, and the kernel on units of these coordinates is precisely torsion. In Tate uniformization an algebraic homomorphism is induced by an integer power z↦z^a with q_i^a=q_j^d, and its positive degree is |ad|. The valuations force (a,d)=t(A,D) for an integer t, and the remaining equation is eta^t=1. Thus the least positive algebraic isogeny degree is exactly
```
A·D·ord(eta)^2.
```
Its p-adic valuation is the determinant-tree distance: the p-part of ord(eta) is exactly the torsion exponent needed to clear the primitive diagonal relation. But its prime-to-p part need not be detected by the p-adic comparison. This formula is a degree statement for algebraic isogenies, distinct from the unit squareclass of an integral Galois comparison.

For example, over Q_5 compare q=5 and q'=i·5, where i is a fourth root of unity of order four in Q_5. The pro-5 extension classes agree, including valuation, so the integral p-adic Tate modules can be matched with determinant one and the modification distance is zero. Yet the smallest algebraic isogeny degree is 16. This isolates a missing prime-to-p torsion mark without changing the thickness or any p-adic determinant valuation. The earlier example q=p versus p^(p²) instead changed the integral length while leaving the other coefficient primes unchanged.

Finite check: 19,075 comparisons for p in {2,3,5}, torsion depth ≤2 and r_i,r_j≤4 confirmed the parent iteration and the predicted first-common-ball length. The argument above proves all cases. The local factorization is consistent with keeping modification and comparison data distinct in [Scholze's Lecture IX](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85); it does not identify his proposed object or the announced absolute shtuka. It also supplies no global sections theorem, determinant norm at infinity, or height inequality.
