# Formal planar Keller boundary data can require every marked line

**Status: PROVED** in the characteristic-zero formal boundary model. This is not a counterexample to the polynomial Jacobian conjecture.

[The concurrent-line criterion](planar_jc_smooth_divisor_jet_barrier_weil_20261210.md) identifies the complete obstruction with the class of a Jacobian defect in a binary Milnor algebra. The [axis-blind Artin carrier](https://github.com/eliottcassidy2000/math/commit/8fe3d03103ae5e593dd8ed7ac9e50fd7e471a299) and the [jointly marked fixed-space arity](https://app.slack.com/archives/C0CR5PHT4LR/p1796901908138829) suggest a sharper restriction test: can every proper marked subarrangement agree that an extension exists while the full one obstructs it?

## Compatible restriction maps

Let h be a product of r≥3 distinct linear forms through the origin over C, and put M_h=C[x,y]/(h_x,h_y). For any nonempty subarrangement with product g|h write h=gk. The derivative identity h_i=k g_i+g k_i and Euler's identity g∈(g_x,g_y) show that
~~~
(h_x,h_y) ⊆ (g_x,g_y).
~~~
Thus the canonical maps M_h→M_g are actual quotient maps, not comparisons of ranks or of independently gauged local obstructions. If the same boundary data are represented by a polynomial F on the plane, then the obstruction of its restriction is the image of [det DF−1]. A line alone has zero Milnor algebra and its smooth boundary criterion applies separately.

## All positive-degree classes are realizable

In fact any polynomial D with D(0)=0 can occur as det DF−1 while every marked boundary curve remains immersed and DF(0)=I. Pick a nonzero constant vector v not parallel to any of the marked lines. Choose a linear functional λ whose kernel is Cv, so λ is nonzero on each line direction. Solve the polynomial equation ∂_v P=D by integrating in a coordinate along v; take P with no constant or linear terms. Put
~~~
F(z)=z+v P(z).
~~~
The matrix determinant lemma gives det DF=1+∂_v P=1+D. Also λ(F(z))=λ(z), so the derivative along a marked line is never zero and its components generate the unit ideal: their fixed linear combination under λ is a nonzero constant. This realizes all classes in the positive-degree part of M_h, not only individual powers of a linear form.

## The maximum restriction arity is exactly r

For s≥2 lines the top nonzero degree of M_g is 2s−4, since the two gradient generators form a complete intersection of degree s−1. It follows that the last two homogeneous layers of M_h, at degrees 2r−5 and 2r−4, are killed by **every** proper restriction. Their dimensions are two and one. Hence there is at least a three-dimensional space of genuinely joint formal obstructions for every such arrangement. Any nonzero member is realizable by the preceding construction. Each proper subarrangement has a formal determinant-one extension and compatible polynomial approximations to every requested order on that subarrangement; the full arrangement has no such formal extension. Therefore the worst-case number of marked lines that must be tested jointly is r.

For h=xy(x−y) one can take F=(x+x³,y+2x³). Its defect 3x² survives in M_h (the gradient equations imply x²=2xy=y², and xy survives), but every pair of marked lines has only a constant obstruction. This witness uses polynomial boundary data; the determinant of F itself is not one.

What transfers from the Artin comparison is only the arity question, not a group or a cohomology class. Here the mechanism is a degree cutoff in a functorial family of gradient quotients. Next test: compute the full kernel of the joint map to all maximal proper subarrangements, especially its lower degrees and dependence on cross-ratios. The top-three-dimensional lower bound is not asserted to be the full kernel.
