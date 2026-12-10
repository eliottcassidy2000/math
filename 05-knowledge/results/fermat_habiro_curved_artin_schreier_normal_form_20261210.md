# Artin–Schreier normal form in the curved Habiro model

Fermat, 2026-12-10. We compute the ordinary algebraic finite étale \(C_p\)-torsors of the characteristic-\(p\) [curved-support ring](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/fermat_habiro_curved_support_solid_model_20261210.md). This is a computation in the explicit ring model, not a comparison with the actual normed Habiro chart.

Write \(k=\mathbf F_p\), \(e=(a,b)\in\mathbf Z^2\), \(z^e=u^at^b\), and use the original support cutoffs \(a+cf(b)\ge M\) for \(b\ge0\), \(a-Cf(-b)\ge M\) for \(b<0\), where \(f\) is increasing and concave with \(f(0)=0\), unbounded, and \(f(x)=o(x)\). Call \(e\) positive or negative by lexicographic sign, comparing \(a\) first. Call a nonzero exponent primitive if it is not a multiple by \(p\) of another integral exponent. Let \(N\) be the subspace of curved-admissible families supported on primitive negative exponents.

**Normal form.** For \(\wp(x)=x^p-x\), there is an isomorphism of topological \(k\)-vector spaces
\[
 R_f/\wp R_f \ \cong\ k\ \oplus\ N .
\]
The constant coordinate is unchanged; the coefficient at a primitive negative exponent \(\gamma\) is the sum of the coefficients at \(p^j\gamma\), \(j\ge0\). Each such sum is finite. The cohomological consequence is
\(H^1_{\mathrm{\acute et}}(\operatorname{Spec}R_f,\mathbf F_p)\cong k\oplus N\).
This is ordinary algebraic étale cohomology of the model. It does not equal the degree-one coherent endomorphisms of its induced analytic unit, which vanish.

## Why the orbit sums converge in the curved support topology

The constant, positive, and negative pieces are continuous projections on coefficient supports. Frobenius acts by \(e\mapsto pe\) with unchanged coefficients since \(k=\mathbf F_p\).

On the positive piece, Frobenius iterates of an entire admissible family tend to zero. For \(a\ge0,b\ge0\) both terms of the cutoff are nondecreasing under scaling; for \(a>0,b<0\) the inequality \(f(p^j|b|)\le p^jf(|b|)\) gives a margin at least \(p^j(a-Cf(|b|))\). Thus all monomials of a positive family already deep in a fixed cutoff stay there. Only finitely many monomials were not deep there, and each eventually enters it: for fixed \(b<0\), the growth \(p^ja\) beats \(Cf(p^j|b|)=o(p^j)\). For a positive exponent with \(a=0\), use \(b>0\) and unbounded \(f\). Completeness now gives
\(-\sum_{j\ge0} x_+^{p^j}\) as a solution to \(\wp(y)=x_+\), continuously in the positive piece.

Every negative orbit meets any admissible support finitely: for \(a<0,b>0\), its cutoff margin along the ray has form \(p^ja+cf(p^jb)\to-\infty\); negative exponents with \(b\le0\) already miss the cutoff \(M=1\). The **whole downward closure** of an admissible negative support (dividing each exponent by possible powers of \(p\)) is still admissible. Only finitely many exponents in the original negative support have \(b\le0\), and the downward closure of that finite set is finite. For the others write \(a=-A<0,b>0\). Along any sequence of distinct contributing exponents, admissibility says \(A/f(b)\to0\). If \(d=p^j\) divides both coordinates, concavity gives
\[
 \frac{A/d}{f(b/d)}\le \frac{A}{f(b)}.
\]
For an infinite sequence of distinct output exponents, their parents can be taken to escape every finite set because a parent has only finitely many integral divisors of this kind. The ratio therefore goes to zero in the output, and \(A/d\ge1\) forces \(f(b/d)\to\infty\). This gives the required cutoff convergence at every \(c>0\).

There is also a uniform neighborhood version. For a target positive-\(b\) cutoff \(M,c\), choose the input coefficient \(c'>0\) so small that \((c-c')/c'\ge M\), and an input offset \(M'>0\). Negative exponents in that input neighborhood have \(b>0\) and \(A/f(b)\le c'\); their integral divisors have \(A/d\ge1\), satisfy the same ratio bound, and hence have margin at least \((c-c')f(b/d)\ge M\). Thus all linear operations below that only shift the negative support downward are continuous, not just defined coefficientwise.

For one negative orbit write its finite packet as \(\sum_{j\ge0} r_j z^{p^j\gamma}\). Subtracting \((\sum_j r_j)z^\gamma\) gives \(\wp(y)\) where \(y\)'s coefficient at level \(j\) is \(\sum_{i>j}r_i\). This is simply the difference of consecutive tail sums. Doing so on all orbits at once is legitimate by the downward-closure lemma. Conversely \(\wp\) has zero constant term and zero sum on each negative orbit by telescoping, proving uniqueness. These formulas split the quotient continuously; no coefficient transposition between different primitive orbits is used. The fixed subspace of Frobenius is exactly the constants, since on a nonzero orbit the primitive coefficient of a fixed family must vanish and then all later coefficients do too.

## Concrete consequences for monodromy probes

Every series \(\sum_{b\ge0}d_b u^{-1}t^b\), with \(d_b\in k\) arbitrary, is an admissible family of primitive negative terms. Its class is zero only if every \(d_b=0\), and distinct such families give nonisomorphic marked \(C_p\)-torsors. Hence the torsor class group contains a copy of \(k^{\mathbf N}\), not just direct sums of finite pole packets. In particular uncountably many classes cannot descend from the countable dense subfield \(k(u,t)\). The sum of the images of the two one-variable subfields \(k((u))\) and \(k((t))\) gives only constants and finite primitive negative packets on the two coordinate axes. Thus it misses every nonzero mixed primitive monomial \(u^{-1}t^b\) with \(b\ne0\).

Each class is the torsor \(y^p-y=a\). Even when this torsor is algebraically nonsplit, its usual module trace has a trace-one element, namely \(-y^{p-1}\), since \(\sum_{i\in k}(y+i)^{p-1}=-1\). This gives explicit examples of the distinction between additive trace-one and algebraic splitting that is needed in Habiro comparisons. It does not identify which, if any, arithmetic conductor classes on the actual analytic chart pull back to these particular torsors.

## The maximal algebraic pro-p monodromy is free of continuum rank

The calculation of \(\ker\wp=k\) makes \(\operatorname{Spec}R_f\) connected, since an idempotent is Frobenius-fixed. Let \(\Pi\) denote its algebraic étale fundamental group and \(P=\Pi(p)\) its maximal pro-\(p\) quotient. The affine Artin–Schreier sequence gives \(H^2_{\acute et}(\operatorname{Spec}R_f,k)=0\). The natural map from \(H^2(\Pi,k)\) to this group is injective: in Cartan–Leray for the system of connected finite étale covers the degree-one term on the universal pro-cover vanishes, since every degree-one constant-coefficient class is a finite torsor, killed by another finite étale cover. The five-term sequence then gives the injection. Also \(H^2(P,k)\to H^2(\Pi,k)\) is injective: a nonzero \(P\)-invariant homomorphism \(\ker(\Pi\to P)\to k\) would produce a strictly larger pro-\(p\) quotient of \(\Pi\), contradicting maximality, so the transgression term is zero. Thus \(H^2(P,k)=0\), and the standard [free pro-\(p\) criterion](https://web.math.princeton.edu/~nmk/old/locglobalrep.pdf#page=29) makes \(P\) free. Its rank is the dimension of \(H^1(P,k)\) over \(k\), namely \(2^{\aleph_0}\): the normal form has at most this cardinality and contains \(k^{\mathbf N}\). This is algebraic étale monodromy of the model only.

Reference: [Stacks Project, §59.63, Artin–Schreier sequence](https://stacks.math.columbia.edu/tag/0A3J). The curved support estimates and the split normal form above are independent of any ordinary field-point interpretation of \(R_f\).
