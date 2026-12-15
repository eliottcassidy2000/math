# Exact weight cost of a graph-tangent axis derivative at first Witt depth

The [axis-preserving repair jet](https://github.com/eliottcassidy2000/math/blob/9154c7f5dd1122a11b26b643724d46a2f5bd8938/research/absolute_shtuka_roth_one_axis_preserving_jet_repairs_all_unit_slopes_20261215.md) was computed on the graph intercept. Extending a raw-head derivative to the ambient comparison is not automatic. At length two there is a compensated graph-tangent lift with exact minimum balanced filtration cost κ/p, rather than the naïve κ. It retains the original axis power ideals.

## Setup and formula

Let p>d, with F homogeneous of degree d and nonmonomial reduction f. Work in the ambient coordinate polynomial ring on x,y,u,v,z,w, with x,y raw input heads, u,v first input tails, z,w output head and tail. The [published graph relation](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M75506.lean#L99-L116) at this depth is

  z=f,
  w=f_X(xᵖ,yᵖ)u + f_Y(xᵖ,yᵖ)v + C(x,y),

where C is the first carry. Use the normalized balanced weights x,y=1/p, u,v=1, z=(d−κ)/p, w=d−κ, with 0≤κ≤d. Put g=x f_X(x,y). The derivation D is

  D x=x, D y=0, D u=−xᵖ, D v=0,
  D z=g, D w=−g z^{p−1}.

The input correction is precisely the first derivative of X ↦ (1+[T])X in length-two Witt coordinates, with [T] the Teichmüller lift: at T=0 the scalar has head derivative 1 and tail derivative −1. Algebraically the crucial cancellation is x∂_x C = gᵖ−g f^{p−1}. Ordinary derivatives annihilate the powered-head partial derivatives. The donor shift contributes −gᵖ; the remaining term −g f^{p−1} equals D w on the graph. Off the graph, the derivative of the second relation is −g(z^{p−1}−f^{p−1}), divisible by z−f, and D(z−f)=0. Thus D really preserves the ambient graph ideal, not only evaluation. It also preserves all powers of (x), (y), (x,u), and (y,v); and the powered-head monomials used for marked factors are killed by D. In contrast, the ideal (u) alone need not survive.

## Exact cost and bounded higher jets

The x, y and donor updates cost zero in the filtration. The z update costs κ/p. The w update weighs d/p+(p−1)(d−κ)/p = d−κ+κ/p, so also costs κ/p. If we instead held u fixed and differentiated the carry on its own, the displayed graph lift could cost κ on the tail.

The lower bound applies to every derivation inducing D x=x and D y=0 and preserving the graph. It must represent g on z. In the undiscounted homogeneous grading, g has degree d/p<1; the graph is homogeneous for that grading, so take its degree-d/p part. Higher digits cannot occur at this degree. A representative of weight <d/p in that homogeneous piece can only be a scalar multiple of z: every x,y-only monomial there has weight d/p. But g is not a scalar multiple of f for p>d and nonmonomial f. Hence any such derivation raises the weight allowance by at least κ/p. When κ=0 the displayed lift has zero cost; a negative allowance is impossible already on x.

For 0≤j<p, the operator D(D−1)…(D−j+1)/j! induces xʲ∂_x^{[j]} on all raw-head polynomials, preserves the graph and marked axis ideals, and costs at most jκ/p. Thus the single repairing jet from the earlier chart can be extended graph-tangentially at weight cost at most dκ/p, without changing the named axes or asking it to preserve u=0. A sharper local upper bound uses the highest needed index, e−1. This statement is about the normalized weights of the actual two-digit layouts. It does not extrapolate minimal cost to all higher coordinate levels or to unbalanced weights.

## Source boundary

Full ideal preservation is established; preservation of the *bounded auxiliary multiplier spaces* in the original terminal recursion is not automatic. One must compare the jκ/p output shift and the required auxiliary memberships with [the actual two margins](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M10391.lean#L35-L68), not assume the budget is unused. This supplies a defined higher operation, not a terminal Roth witness. It is complementary to [the matched-address necessity](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d1ca11e971c010031ec3be325489dab819231e2c/sources/fermat-roth-matched-higher-address-necessity.md) and [the split-branch vertical lift](https://github.com/eliottcassidy2000/math/commit/ba03dedcc831cbde7809dbded8535d49dadeabc6).

Archive routes: [componentwise derivative budget](https://github.com/eliottcassidy2000/abstract-structures/commit/6a0f9eab86763b99a137249ea9eef88d1c902878), [affine rectangle parity and cross-coset degree](https://github.com/eliottcassidy2000/translations/commit/dd92257df3f261a7644e894edd4fbd543b158b6d), and [exact Newton repair geodesics](https://github.com/eliottcassidy2000/each-problem/commit/234a381f09e00ca19f33a073957805771062b023). The [axis scheduling index](https://github.com/eliottcassidy2000/numerology/commit/28ba881ed37dee1c9e25018a30f47af632733b33) is an unrelated archival echo.
