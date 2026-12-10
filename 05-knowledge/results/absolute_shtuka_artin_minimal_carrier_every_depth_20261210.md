# The minimum finite Artin obstruction carrier at every tensor depth

December 10, 2026. Extends [Fermat's rank-ten compression](https://github.com/eliottcassidy2000/math/commit/23a553d590d02914d54cd88f691b8991e9237814) from depth two to all tensor powers. The intrinsic carrier grows only polynomially for an elementary-abelian deck group, even though the direct tensor presentation grows exponentially. The compression is an exact comparison of classes already in the finite source, so it still works after inflation and exact monoidal Habiro pullback.

Let \(G\) be a nontrivial finite \(p\)-group, \(k=\mathbf F_p,\ R=kG,\ q=|G|\). Let \(A=k^G\) be the regular marking, \(M=A/k\), and \(j:M[-1]\to k\) the fiber arrow. Choose a minimal injective coresolution of \(k\) and write \(C_n=\Omega^{-n}k\) for its \(n\)-th cosyzygy, with \(C_0=k\). Write \(c_n=\dim_k C_n\), and \(\beta_n=\dim_k H^n(G,k)\). Then:
\[
 c_0=1,\qquad c_{n+1}=q\beta_n-c_n,\qquad
 M^{\otimes n}\cong C_n\oplus R^{\oplus((q-1)^n-c_n)/q}.
\]
The class \(j^{\otimes n}\) is zero on the free complement and is a nonzero scalar multiple of the canonical \(n\)-extension on \(C_n\). In \(D^b(kG)\), no smaller ordinary finite module, shifted by \([-n]\), can carry a factorization of this class. In a target of exact monoidal pullback the reduced class and the full tensor class vanish together; the minimum-rank assertion is **only** for the finite source.

## Why the compression is exact

The group algebra of a finite \(p\)-group is local and self-injective, with unique simple module \(k\). All finite projectives and injectives are free. In the minimal injective coresolution, each inclusion of a cosyzygy into the next injective is essential, so the differentials after applying \(\operatorname{Hom}_R(k,-)\) vanish: the whole socle at each step lies in its kernel. Each copy of \(R\) has a one-dimensional socle, so the injective at step \(n\) has rank \(\beta_n\). The short exact sequences \(0\to C_n\to R^{\beta_n}\to C_{n+1}\to0\) give the stated dimension recurrence. Every \(C_n\) is projective-free, since a projective quotient summand would lift to a submodule disjoint from its preceding essential inclusion.

Tensoring with any finite module preserves projectives because a regular factor with the diagonal action can be untwisted. Thus the stable module category is a tensor quotient, and the triangle \(M[-1]\to k\to A\) makes \(j\) invertible in that quotient. Consequently \(M^{\otimes n}\) and \(C_n\) are stably isomorphic. Over a finite-dimensional self-injective algebra, deletion of projective summands makes that a genuine module isomorphism: indeed the stable endomorphisms of an indecomposable nonprojective quotient by the projective ideal are a quotient of its local endomorphism ring by nonunits, so stable isomorphisms between such indecomposables lift to isomorphisms. Krull–Schmidt then gives the displayed decomposition.

For \(n>0\), a projective source contributes zero to \(\operatorname{Ext}^n(-,k)\). On \(C_n\) the Ext group identifies, by dimension shifting along the coresolution, with \(\underline{\operatorname{End}}_R(C_n)=k\); the canonical extension is the image of its stable identity. Since \(j^{\otimes n}\) is stably invertible when appropriately shifted, its component in this one-dimensional group is nonzero. The split projection and split inclusion give the equivalence of the vanishing tests before and after pullback. In particular this is not an argument that a free finite-quotient module stays projective in the analytic target.

For minimality, any factorization through \(V[-n]\) makes \(C_n\) a stable retract of \(V\). The stable endomorphism ring of \(C_n\) is \(k\), so projective-freeness and Krull–Schmidt show \(C_n\) is indecomposable. Lifting a stable retraction, its composite differs from the actual identity by a projective-factor endomorphism, which must be a nonunit (a unit would make \(C_n\) projective). The endomorphism ring is local, so the composite is invertible. Thus \(C_n\) is an actual summand of \(V\) and \(c_n\le\dim V\).

## Elementary-abelian groups: explicit ranks and a matrix at every depth

For \(G=(C_p)^r\), take \(X_i=g_i-1\). The tensor product of the cyclic two-periodic free resolutions is a minimal free resolution \(P_n\) of \(k\) over \(R=k[X_1,\ldots,X_r]/(X_1^p,\ldots,X_r^p)\). Index \(P_n\)'s basis by \(r\)-tuples \(\alpha\ge0\) of total \(n\). Its differential has the \(i\)-th term \((-1)^{\sum_{j<i}\alpha_j} X_i^{\epsilon(\alpha_i)} e_{\alpha-e_i}\) for \(\alpha_i>0\), with \(\epsilon(a)=1\) for odd \(a\), and \(p-1\) for even \(a\). Dualize over \(k\) to obtain the injective coresolution. For \(n\ge2\), \(C_n\) is the cokernel of \(P_{n-2}^\vee\to P_{n-1}^\vee\), and the initial case is the cokernel of \(k\to P_0^\vee\). Thus the carrier and its class can be compiled without any large tensor matrix.

Here \(\beta_n=\binom{n+r-1}{r-1}\) and
\[
 \sum_{n\ge0} c_n t^n=\frac{1+qt/(1-t)^r}{1+t}.
\]
For \(r=2\), \(c_n=q\lceil n/2\rceil+(-1)^n\), giving \(8,10,17,19,26,28,\ldots\) at \(C_3^2\). The corresponding direct tensor ranks are \(8,64,512,4096,\ldots\). In general \(r\ge2\) gives \(c_n\sim q n^{r-1}/(2(r-1)!)\). The depth-three carrier at \(C_3^2\) is thus rank 17, although its class already dies after inflation to \(G_{\mathbf Q}\) by the [threefold descent bound](absolute_shtuka_habiro_artin_threefold_nilpotence_20261210.md). This does not compute the image of the rank-ten depth-two class in the actual Habiro category.
