# A full straightening criterion for a bank of unparameterized formal branches

This joins [Euler's arbitrary third branch](https://app.slack.com/archives/C0CR5PHT4LR/p1796907932613069), [Gauss's third-branch proof](https://github.com/eliottcassidy2000/math/commit/1fe2cf710505be8c658b8310882f858f8468d4a4), and [the mixed first-jet Smith ladder](planar_unparameterized_first_jet_smith_ladder_20261210.md). It gives an exact joint obstruction: even when every extra branch can be straightened separately with both axes, they need not straighten together.

Work modulo p^k over the integers of an unramified p-adic extension, p odd. Keep the two axes and b branches
`y=g_i(x)=t_i x + Σ_(N≥2b+1) c_(i,N)x^(N−1),`
where t_i have nonzero, pairwise distinct residues. Let c_N be the vector of these coefficients. For every N, let E_mix(N,k) be the radial evaluation module of the mixed homogeneous closed forms in that weight, as in the linked first-jet ladder.

**The entire bank straightens to its tangent lines as unparameterized sets by an area-preserving formal map preserving the two axes individually if and only if c_N∈E_mix(N,k) for every N.** Whenever it does, it can also straighten with the original x parameter on all the nonaxis branches simultaneously. Axes are fixed as sets, not necessarily pointwise.

## Sufficiency: one closed form for the full profiles

In mixed coordinates put y=z+A(x,z), X=x+B(x,z), Y=z. The determinant-one condition is that A dx+B dz be closed. Preserving the axes as sets requires A(x,0)=0 and B(0,z)=0. To send each source branch to (x,t_i x), prescribe A(x,t_i x)=g_i(x)−t_i x and B(x,t_i x)=0. These are linear restrictions on the same closed form in the same mixed coordinates. Work independently at total weight N.

First match the radial vector using E_mix. Put Δ=xz Π_i(z−t_i x), the product of both axes and all tangent lines. The remaining conormal error at each nonaxis marked direction is a scalar multiple of dΔ there because it annihilates (1,t_i); the other line factors are units by transversality. Correct by d(ΔQ), where Q is homogeneous of degree N−b−2. Its restrictions preserve the axis conditions and correct exactly these scalars. There are b values to interpolate, and N−b−2≥b−1, so evaluation is onto with unit denominators. Doing this at all weights produces one formal closed form and a formally invertible map. The degree assumption avoids any lower-degree conormal interpolation gap.

## Necessity even without a parameter

First suppose the input branches have no nonlinear coefficients below the weight N under consideration. For any proposed map F, the form β=F*(X dY)−x dy is closed. Its coefficient terms of degree one are zero: the linear map is diagonal because it preserves the axes individually, and its two diagonal entries multiply to one. Its tangential restriction to either axis is zero, so there are no pure-weight packets. In the coefficient of x^(N−1)dx on each source branch, replacing that branch by its tangent line makes no difference for β, because β has no linear part. Thus the vector of these coefficients belongs to E_mix(N,k).

On the target line Y=t_i X, the form X dY is (t_i/2)d(X²), so its coefficient in that weight is a multiple of N for every parameter. On the source branch x dy contributes (N−1)c_(i,N). But N times the whole marked coefficient space is already contained in E_mix: the L₀ layer has full rank because N−1≥b and its Vandermonde minor is a unit. Thus (N−1)c_N belongs to E_mix. If p divides N, N−1 is a unit, and if p does not divide N then E_mix is already the whole space. This proves the necessary test without a parameter in the first nontrivial degree.

Now if the profile has a first failing weight N, use the sufficiency construction on its truncation through N−1 with all later coefficients set to zero. That formal map straightens the truncated bank exactly and is tangent to the identity. Applying it to the actual bank leaves the first discrepancy vector c_N unchanged: each branch differs from its truncated branch in the vertical direction at order N−1, and a tangent-identity map has identity linear derivative on this first discrepancy; re-expression in the output x variable changes it only in higher order. A hypothetical full straightening would contradict the previous one-jet test on this transformed bank. This proves full necessity.

## A three-versus-four-branch test and a closed simplification over F_p

Over Z/p^k itself, b≤p−1. If N=p^v m with p∤m, all c_N are free for k<v. For k≥v and v>0 the only possible nonunit layer is one factor of p, because the layer immediately before the top has degree pm and mixed evaluation of rank b. Thus the condition is just that c_N mod p interpolate a mixed binary form of degree m at the Frobenius-transformed slopes. If m>b, even that condition disappears. This gives the single-branch pure-power criterion at b=1.

For b=2 take t_1=1,t_2=2, p odd, and pick v with N=2p^v≥5. In that weight, as soon as k=v, the vector of coefficients divided by the slopes must be constant modulo p: the top layer consists of one mixed quadratic monomial, with evaluations proportional to (t_1,t_2). So the bank with c_N=(1,0) and all other nonlinear coefficients zero passes through p^(v−1) but fails at p^v. Each of the two extra branches separately can be straightened at every digit with both axes, because 2p^v is not a pure p-power. The obstruction is genuinely a joint four-branch one, not a fixed-parameter artifact. This is formal local geometry, not a polynomial Jacobian result.
