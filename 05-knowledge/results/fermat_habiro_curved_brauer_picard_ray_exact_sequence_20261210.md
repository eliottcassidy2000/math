# The Picard correction to the curved model's Brauer ray test

December 10, 2026. The [free-line ray obstruction](fermat_habiro_curved_rank_one_p_curvature_ray_test_20261210.md) is not yet the Brauer obstruction: a splitting line can live on a nontrivial line bundle. On the explicit characteristic-p curved model, the difference is *exactly* Picard modulo p. If R is the curved ring, A=R^p and N is the admissible primitive negative-ray module, then there is an exact sequence
\[
0\longrightarrow \operatorname{Pic}(A)/p
\longrightarrow \mathbf F_p^2\oplus N
\longrightarrow H^2_{\mathrm{et}}(\operatorname{Spec} A,\mathbf G_m)[p]
\longrightarrow 0.
\]
Every class on the right is represented by a fiber of the logarithmic p-center algebra. Thus every cohomological p-torsion Brauer class of this affine model has a degree-p² Azumaya representative and a finite étale splitting algebra of rank p². No vanishing of Picard modulo p, and no comparison with Scholze's actual chart, is assumed.

## 1. Two exact sequences on the étale site

Write X=Spec A, Y=Spec R, and v:Y→X. The ring R is finite free over A with p-basis u,t: the basis is u^i t^j for 0≤i,j<p. The maps v and the isomorphism obtained from R→A, r↦r^p, present v as absolute Frobenius up to identification of source and target. In particular their étale sites identify, and pullback on G_m cohomology is p multiplication after that identification (relative Frobenius for each étale algebra is an isomorphism). These elementary facts and the p-basis calculation suffice in place of any finite-type smoothness hypothesis. Compare the classical smooth-variety p-curvature sequence in [Bezrukavnikov–Mirković–Rumynin, §2.2.3(4)](https://annals.math.princeton.edu/wp-content/uploads/annals-v167-n3-p05.pdf).

Let Z¹ be the sheaf on X of closed logarithmic one-forms on the base change of Y. It is the kernel of the A-linear log differential between finite free cochain modules, hence quasi-coherent. Write K for the image of dlog from v_*G_m. There are short exact sequences of abelian étale sheaves
\[
0\to \mathbf G_{m,X}\to v_*\mathbf G_{m,Y}\xrightarrow{\,d\log\,} K\to0,
\qquad
0\to K\to Z^1\xrightarrow{\;\kappa\;}\mathcal O_X^{\,2}\to0 .
\]
The first kernel is the group of units killed by the two log derivations, precisely the units of the scalar algebra: project onto the residue components (i,j) of the p-basis to check this, also after any étale base change.

Here kappa sends a closed form to the two scalar p-curvatures of d+h. It is additive and takes values in O_X²: the p-center operators commute with the derivations in the flat connection, so their scalar values lie in the joint derivation kernel. For surjectivity as a sheaf, a pair c_u,c_t of scalars is realized by the constant log coefficients alpha_u,alpha_t after adjoining the two roots alpha_i^p−alpha_i=c_i by finite étale equations. For exactness at Z¹, the two commuting operators with zero p-curvature satisfy D_i^p−D_i=0, so simultaneous additive spectral projectors give eigenspaces indexed by F_p² over the scalar ring. Multiplying by u or t translates the respective eigenvalue by 1. The joint zero eigenspace of a line connection is therefore a rank-one projective over the scalars, and tensoring it up gives back the line. After locally trivializing that eigenspace one has a horizontal generator, precisely an exact dlog gauge up to sign. This proves the sheaf kernels without invoking an algebraic Cartier theorem beyond the coefficient calculation.

## 2. Global Brauer classes and actual splitting lines

Both Z¹ and O_X² are quasi-coherent on affine X and therefore have vanishing higher étale cohomology as additive sheaves. The second sequence gives H¹(X,K)=coker Gamma(kappa) and H²(X,K)=0. The first sequence then gives
\[
0\to\operatorname{coker}\bigl(\operatorname{Pic}(X)\to\operatorname{Pic}(Y)\bigr)
\to \operatorname{coker}\Gamma(\kappa)
\to\ker\bigl(H^2(X,\mathbf G_m)\to H^2(Y,\mathbf G_m)\bigr)\to0.
\]
The two Frobenius identifications yield the asserted Picard and cohomological Brauer terms. By the free-line calculation, after taking unique Frobenius roots of the two curvature coordinates, the middle term is F_p² plus one copy of N: it reads the two constant residues and the transverse combination a*y_e−b*x_e on each primitive negative ray e=(a,b). This comparison does not confuse the full two-coordinate target with the quotient by curvatures of free lines.

The Brauer arrow sends c=(c_u,c_t) to the class of the [p-center algebra](fermat_habiro_curved_log_p_center_azumaya_index_20261210.md) at that pair (up to the convention of taking the opposite algebra). Indeed, over étale charts choose line connections with curvature c. On overlaps their differences are dlog gauges, and the cocycle of local lifts of those gauges lands in scalar units. This is both the two successive connecting maps and the obstruction to gluing the local splitting modules. The latter assertion is seen directly on the Artin–Schreier cover: the splitting module is R with the two shifted differential operators, and any two splitting modules are locally isomorphic with scalar automorphisms. Thus every p-torsion cohomological class is represented by one of these Azumaya algebras. The two Artin–Schreier equations furnish a splitting algebra finite étale free of rank p², including possibly disconnected covers.

Equivalently, a nonzero free-line ray obstruction can still split the Azumaya fiber, but exactly when it comes from Picard modulo p. To compute that image concretely, start with a line bundle on Y; its transition dlogs are a Z¹-cocycle. Since H¹(X,Z¹)=0, they are differences of local closed forms. These forms give an integrable line connection of some global scalar p-curvature; changing the line connection changes the curvature only by a free-line term. The resulting ray obstruction is the displayed Picard injection. In particular, dropping the Picard term would need a new theorem about this curved ring, not another coefficient calculation on free lines.
