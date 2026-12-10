# The character module of a wild cyclic curved-chart cover

December 10, 2026. Keep u fixed and make the nonlinear chart comparison
\[
s=\frac{t^p}{1-t^{p-1}} .
\]
For the same cutoff on both sides this is a finite étale cyclic cover of degree p between the explicit curved models. It kills precisely one ordinary Artin–Schreier character on pullback. On the covering chart the entire H¹ character module is one trivial deck line plus a free module of continuum rank. The norm (sum of deck translates) sees the free part but misses that one invariant line, an explicit character on the t-axis. This is not a calculation on Scholze's actual chart.

## 1. The cover and the transfer

Let R be the curved ring on u,s and S the one on u,t. Write y=t^{-1} and x=s^{-1}=y^p−y. The [triangular comparison theorem](fermat_habiro_curvature_scale_cutoff_comparison_20261210.md) identifies S with the base change of the Laurent-series field extension. It is therefore R[y]/(y^p−y−x), with cyclic deck generator sigma(y)=y+1. Here y is a unit because y(y^{p−1}−1)=x. The base and cover are both connected by the curved coefficient computation of Artin–Schreier constants. In particular x is a genuine torsor class, also directly visible at the primitive exponent (0,−1) on the source.

Write k=F_p, wp=F−1, and delta=sigma−1. By the affine [Artin–Schreier sequence](https://stacks.math.columbia.edu/tag/0A3J), H¹ on the two charts is R/wp(R) and S/wp(S). If z in S satisfies wp(z) in R, then wp(delta z)=0, so delta z belongs to k. Subtracting that constant times y makes z invariant, hence in R. Thus the pullback kernel is exactly the line spanned by the class of x. Corestriction is induced by the additive ring trace (the wp sequence is compatible with the sum on the split cover). It is onto, since e=−y^{p−1} has trace 1, and multiplying e by any source representative produces the desired trace. So the composite of corestriction and then restriction is the norm on H¹, and its image equals the image of restriction. The image is not all the deck invariants.

## 2. An explicit invariant character not pulled back

With Lambda=k[C_p]=k[delta]/(delta^p), the elements e,delta e,...,delta^{p−1}e form a basis of S over R: finite differences lower the polynomial degree with nonzero leading coefficients through degree p−1. In particular delta^{p−1}e=1, and the ring trace is delta^{p−1}. The same basis argument holds over the polynomial algebra k[x] inside R. Hence the trace-zero polynomial wp(e), whose trace is wp(1)=0, has a polynomial delta-primitive b in k[y]: expand it in the finite-difference basis over k[x], where its coefficient at e is zero, and lower each delta-exponent by one. Then
\[
\delta b=\wp(e),\qquad [b]\in H^1(S,k)^{C_p}.
\]
If b differed from an element of R by wp(w), then e−delta w would be killed by wp and hence lie in k. Taking trace is impossible: the trace of e is 1, while the trace of delta w or of a constant in k is 0. This provides the advertised explicit one-line witness. For p=2 one can take b=xy, since e=y, wp(e)=x and delta(xy)=x.

## 3. There is exactly one nonfree deck block

The norm-one basis makes S a free Lambda-module, with S=Lambda e⊕P' after choosing a k-linear complement of k·1 in R. The map wp is Lambda-linear with kernel exactly k= k delta^{p−1}e. Therefore its image in S is a direct sum of Lambda/(delta^{p−1}) and a free summand isomorphic to P'. That free summand splits off inside the target S: any free Lambda-module Lambda⊗_k W identifies with the coinduced module Hom_k(Lambda,W) using the nondegenerate group-algebra pairing, and is injective because vector spaces are injective over k. This applies to arbitrary ranks.

The remaining target summand is projective and hence free over Lambda. For clarity, lift a basis modulo delta; nilpotence gives surjectivity of the free map, projectivity splits it, and the complementary kernel has zero reduction and is therefore zero. Inside that remaining free module, the image of the cyclic summand has a generator w with annihilator (delta^{p−1}); one can project wp(e) to obtain it. All its basis coefficients are divisible by delta and at least one has delta-adic order exactly 1. Consequently w is delta times a vector having a unit coordinate. Replace one basis element by that vector: quotienting by w gives precisely one copy of Lambda/(delta) plus a free remainder.

It follows that H¹(S,k) is k plus a free Lambda-module. Its free rank is continuum by the unrestricted transverse row in the [ordinary primitive-ray computation](fermat_habiro_curved_artin_schreier_normal_form_20261210.md), and the countable coefficient grid supplies the matching bound. This is an algebraic module decomposition, not an assertion of topology or canonical bases. The explicit invariant [b] can be used for the trivial summand because it is not in the norm image. In particular the deck-invariant quotient by the pullback image is one-dimensional, with the witness furnished on the t-axis.
