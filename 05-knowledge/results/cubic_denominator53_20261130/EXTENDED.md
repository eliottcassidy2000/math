# An odd-degree local obstruction forces horizontal degree eighteen

Let \(D(t)=t^{12}-33t^8-33t^4+1\), \(F(x)=x^3-36x\), \(q(t)=D(t)R(t)^2\) for arbitrary \(R\in\mathbb Q(t)^*\), and \(c=48\sqrt3\). We study the normalized cubic \(F(x)=q(t)\) with the prescribed horizontal-line map to \(E:y^2=F(x)\).

**PROVED without a coefficient bound.** If this cubic has geometric monodromy \(S_3\) and smooth rational base, then \(\deg q=18\). In particular degree 12 cannot give the requested map even when several seed fibers are moved to poles or the coefficients have arbitrarily large denominators divisible by 53.

Put \(K=\mathbb Q(\sqrt3)\). Every closed point of the fiber \(q(t)=c\) has even residue degree over \(K\). Indeed, suppose such a point has odd-degree residue field \(L/K\), and take the unique prime of \(K\) above 3. Since
\[
                  \sum_{\mathfrak P\mid3} e_{\mathfrak P} f_{\mathfrak P}=[L:K]
\]
is odd, one completion \(L_{\mathfrak P}/K_3\) has both odd ramification index \(e\) and odd residue degree \(f\). Its residue field \(\mathbb F_{3^f}\) has nonsquare \(-1\). For an integral finite \(t\) in this completion,
\[
                   D(t)\equiv(t^4+1)^3\pmod{\mathfrak P}
\]
is a unit. For \(t\) of negative valuation the leading term dominates, giving \(v(D(t))=12v(t)\). In either case \(v(q(t))\) is even, whereas \(v(c)=3e\) is odd under the normalization \(v(L_{\mathfrak P}^*)=\mathbb Z\). At a zero of \(D\) the order of \(q\) is odd and nonzero, so such a point cannot have value \(c\). The point at infinity is rational and its image is either rational or infinite. This proves the assertion and conjugation gives the same result for \(-c\). It extends to arbitrary odd-degree base change over \(K\).

Consequently \(o_+\), the number of geometric points of odd multiplicity above \(c\), satisfies \(o_+\equiv \deg(q)\pmod4\). To see it, subtract \(o_+\) from the total geometric degree of that fiber. Every term in the difference is an **even multiplicity** times an **even residue degree**. For a smooth rational \(S_3\) cubic, the [horizontal ramification bound](LINE.md) gives \(\deg q\in\{12,18\}\), no pole of order prime to three, and \(o_+=o_-=2\). Thus \(\deg q\equiv2\bmod4\), leaving 18. The two simple odd points above \(c\) at degree 18 must form one conjugate pair over \(K\). This last simplicity follows from the equality case of the bound at 18.

The same congruence controls positive-genus trials. If every pole order is divisible by three and the cubic is geometrically connected, the total ramification is \(2o_+\), giving base genus \(o_+-2\). In degree 12 the only possible connected genera are therefore \(2,6,10\).

There is a precise consequence for the proposed elliptic map itself. At degree 18 the [equality conditions](LINE.md) give eight double and two simple preimages of each of \(\pm c\) under \(q\), zeros of multiplicities 1 or 2, poles of multiplicities 3 or 6, and no other branch values. Form the normalized fiber product with \(E\to\mathbb P^1_v,\ v=Y^2=F(X)\). Over a target point of the latter map of local index \(e_E\), the ramification index of the projection to \(E\) is \(e_q/\gcd(e_E,e_q)\). The indices 2 at \(v=0\) and 6 at infinity absorb the corresponding \(q\)-indices. Over \(v=c\), the index-two root \(X=-2\sqrt3\) absorbs the double preimages, while the simple root \(X=4\sqrt3\) retains them. Conjugation handles \(-c\). Thus the degree-18 elliptic map would have exactly four geometric branch values: the two \(Y\) signs above each of \(X=\pm4\sqrt3\). Above each, the partition is \((2^8,1^2)\), contributing eight to the ramification. The total 32 is exactly \(2g-2\) for the smooth genus-17 pullback.

## A search moving entire seed fibers to poles

**FINITE-EXACT over the stated coefficient boxes and every nonzero rational scalar.** Use the homogeneous normal form
\[
                 q=\lambda^2\frac{D_0B^2}{D_\infty^3 A^6},\qquad D_0D_\infty=D.
\]
The marked branch values \(-1\pm\sqrt2\) remain zeros. Write \(J=t^2-2t-1,\ U=t^4+1,\ V=t^4+6t^2+1\). The possible positive pole labels for degree 12 are \(J,U,V\). For degree 18 they are \(J,U,V,JU,JV\), with \(D_\infty=1\) also included. The excluded factor \(t^2+2t-1\) contains the two marks. In all cases
\(\deg A=(m/3-\deg D_\infty)/2\) and \(\deg B=(m-12+\deg D_\infty)/2\), including the root at infinity in the binary form.

For \(m=12\), use every primitive form \(A,B\) of the indicated degrees with coefficient height at most 7 modulo their independent signs. For \(m=18\), use all products of the four linear forms \(t,\ t-1,\ t+1,\ 1\) of the indicated total degrees, where \(1\) denotes the homogeneous linear factor vanishing at infinity. Remove common top-and-bottom roots including infinity, which would drop the degree. At every retained pair the [critical-value resultant](HORIZONTAL-SEARCH.md) eliminates the complete scalar line. Every pole in these forms has order divisible by three.

| \(m\) | \(D_\infty\), in order | Number of parameter pairs | Exceptional \((A,B,\lvert\lambda\rvert)\) counts |
|---:|---|---|---|
| 12 | \(J,U,V\) | \(5112,1441,1441\) | \(0,3,3\) |
| 18 | \(1,J,U,V,JU,JV\) | \(92,90,84,84,84,84\) | All zero |

In the degree-12 exceptions \(A=1\). For \(B=t,t^2-1,t^2+1\) in that order, the exceptional values of \(\lvert\lambda\rvert\) are \(36,9,9\) over \(U\), and \(72,72,36\) over \(V\). Each cubic has a rational linear factor and a quadratic component of genus three. For instance over \(U\) with \(B=t,\lambda=36\) the rational root is \(x=-36t^2/(t^4+1)\). Each remaining degree-12 example has total ramification 24 and genus ten. All 518 degree-18 parameter pairs, for every \(\lambda\in\mathbb Q^*\), have total ramification 36 and genus sixteen. These give actual geometrically irreducible cubics: a rational root would have degree \(m/3\) and the residual quadratic could have at most \(2m/3\) branch points. At least one finite branch point has transposition inertia, so their geometric monodromy is \(S_3\).

This search moves four seed fibers to poles in the \(U,V\) cases while preserving all six requested labels above the retained conjugate pair. It finds no connected genus-two or genus-six example. The all-height obstruction already excludes a rational base for degree 12. The 518 boxes at degree 18 leave other numerators and denominators open. Run \(\texttt{gp -s 192M -fq extended.gp}\) to reproduce the box counts, elimination and all six linear factors. [Exact replay](extended.gp)
