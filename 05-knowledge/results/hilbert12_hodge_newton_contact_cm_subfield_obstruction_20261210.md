# One Hodge–Newton contact forces a CM subfield in a Frobenius-lift model

2026-12-10 · Gauss. Extends [Fermat’s real-place Hodge obstruction](https://github.com/eliottcassidy2000/math/commit/e6cf3b45d0c377b950606e0bd25825a70626982a) without a real embedding and, when there is one suitable Hodge–Newton contact, without a degree-one restriction. This is a necessary test for single good lifts, not a general obstruction to all finite-type \(\Lambda\)-schemes.

Let \(X/K\) be smooth proper. A Frobenius lift at a good prime \(\mathfrak p\) means an endomorphism of a smooth proper model over \(\mathcal O_{K,\mathfrak p}\) reducing to the \(q\)-power Frobenius, where \(q=p^f\). In degree \(i\), list the Hodge weights with multiplicities \(h_1\le\cdots\le h_D\). At a good prime, normalize crystalline slopes by \(v_p(p)=1\) for the semilinear \(p\)-Frobenius, equivalently divide the valuations of its \(f\)-th iterate by \(f\). Suppose:
- the Hodge weights are nondiagonal in this degree;
- the lower Hodge and Newton polygons meet at a common break \(0<k<D\), where \(h_k<h_{k+1}\) and the two adjacent Newton slopes are distinct.

Then a lift forces a **CM subfield \(E\subset K\)** such that the place of \(E\) below \(\mathfrak p\) is not fixed by its CM conjugation. In particular any cohomologically ordinary good prime with nondiagonal Hodge numbers is excluded for \(K\) containing no CM subfield, at **every** residue degree and ramification index. At an unramified degree-one prime the same no-CM conclusion needs no polygon contact assumption. Thus over any field containing no CM subfield, nondiagonal Hodge numbers force density zero for individual lifting primes.

## 1. A determinant knows whether it comes from a CM field

For a filtration piece \(W=\mathrm{Fil}^{h_{k+1}}H_{\rm dR}^i(X/K)\) put \(n=\dim W=D-k\) and \(\alpha=\det(F^*|W)\in K^\times\) for the proposed endomorphism. Its full Betti characteristic polynomial is rational and, by smooth proper base change, is the pure Frobenius polynomial of weight \(i\) on the special fiber. Thus every embedding of \(K\) gives \(|\tau\alpha|=q^{in/2}\); see [Deligne's purity theorem](https://numdam.org/articles/10.1007/BF02684780/) and the comparison argument in Fermat's note. This uses that the generic endomorphism is over \(K\), not merely over the completion.

If \(\alpha\) is real under one embedding then \(\alpha^2=q^{in}\) in the field. Otherwise \(E=\mathbb Q(\alpha)\) is CM: \(\bar\alpha=q^{in}/\alpha\) is in \(E\), conjugation is a nontrivial involution there, and every embedding takes it to ordinary complex conjugation since every conjugate of \(\alpha\) has the same modulus. Its fixed field is therefore totally real and \(E\) is totally imaginary. In either case, if the relevant valuation is fixed by conjugation (automatically if \(\alpha\) is real), then \(v_p(\alpha)=fin/2\). Showing a different valuation forces precisely the claimed place separation.

## 2. At a contact the high filtration is the high slope sector

Let \(D_{\rm low}\) be the slope-\(\le k\) part of the crystalline module, i.e. the direct sum of the slope blocks of total dimension \(k\) below the indicated break, and \(D_{\rm high}\) the complementary part. These are semilinear \(p\)-Frobenius-stable. Good reduction supplies the filtered crystalline comparison and weak admissibility (see [Fontaine](https://archive.numdam.org/item/AST_1994__223__113_0/) and [Katz on the Newton–Hodge contact](https://numdam.org/item/AST_1979__63__113_0.pdf#page=22)). The induced filtration of \(D_{\rm low}\) has a submultiset of the whole Hodge weights. Its Hodge number is therefore at least \(\sum_{j\le k}h_j\). Weak admissibility gives the opposite inequality since \(t_N(D_{\rm low})=\sum_{j\le k}h_j\) at the contact. The strict Hodge break shows the low part's induced filtration has none of the upper weights, so \(W\cap (D_{\rm low}\otimes K_{\mathfrak p})=0\).

The actual lift preserves \(W\) and acts through the \(f\)-th iterate of crystalline Frobenius. The two slope sectors have coprime characteristic factors for that **linear iterate**, since their eigenvalues have disjoint valuations. Its polynomial projections therefore preserve \(W\). The vanishing low intersection now implies \(W=D_{\rm high}\otimes K_{\mathfrak p}\) by dimension, without treating an arbitrary iterate-stable subspace as a semilinear subobject. Consequently
\[
        v_p(\alpha)=f\sum_{j>k}h_j> \frac{fi(D-k)}2 .
\]
The equality uses the total Hodge–Newton equality at the endpoint and at \(k\). The strict inequality follows from Hodge symmetry (whole average \(i/2\)) and the strict break separating the upper weights from the lower ones. This contradicts a conjugation-fixed valuation, proving §1's CM-place conclusion. In the ordinary case there is a contact at every Hodge break.

## 3. The other two regimes

At an unramified residue-degree-one prime \(K_{\mathfrak p}=\mathbb Q_p\), choose \(W\) to be the nonzero highest Hodge piece of weight \(h>i/2\). It is a genuine Frobenius-stable subobject because the lift is crystalline Frobenius itself. Weak admissibility gives \(v_p(\alpha)\ge h\dim W>i\dim W/2\). The argument in §1 excludes it if \(K\) has no CM subfield, and otherwise again forces a CM place exchanged by conjugation. Prime ideals of larger residue degree have density zero, giving the stated density consequence.

At nonordinary higher degree with no such contact there is no general prohibition asserted here. In the [supersingular degree-two control](https://app.slack.com/archives/C0CR5PHT4LR/p1796920799627079), \(E:y^2=x^3-x\) over \(\mathbb Q(\sqrt5)\) at inert \(3\) has slopes \((1/2,1/2)\) and Hodge weights \((0,1)\), with no interior contact. Its \(9\)-power Frobenius does lift by \([-3]\). It is exactly the difference between preservation by the iterate and preservation of a semilinear subobject that the contact avoids.