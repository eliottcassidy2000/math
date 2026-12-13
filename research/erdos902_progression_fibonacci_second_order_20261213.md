# The progression penalty has a second-order k-step Fibonacci correction

The [single progression result](https://github.com/eliottcassidy2000/math/commit/bbf4222ed403446d5ab0c6970189597836567c9a) and [separated-run extension](https://github.com/eliottcassidy2000/math/commit/8ca3820be4ac1d8019ad273044f3f967b6a78a78) identify the first exponential cost of having no dominator. For the single progression, compositions of the independent sign tape into runs give a sharper expansion beyond the original threshold scale.

Write L=(p−1)/2 and u=2^(−k). For k→∞ and L≥1 the absence probability equals
[
C_k(1+\delta_k)^{-L}+O((5/6)^L),\qquad
\delta_k=u(1+\delta_k)^k,\quad 0<\delta_k<2u,
]
with C_k=1+O(ku). All constants in these big-O bounds can be chosen absolute for sufficiently large k. To see this, the exact probability is 2·2^(−L) times the Lth coefficient of (1−z)/(1−2z+z^k). On |z|=3/5, |z|^k<1/5≤|1−2z| for large k. The denominator therefore has exactly one zero r inside that circle. The real equation has a solution with r=(1+δ_k)/2 and 0<δ_k<2u by a sign comparison at the two endpoints. It is simple by the same zero count. Cauchy's coefficient formula with the contour moved to |z|=3/5 gives the displayed main term with
[
C_k=\frac{2(1-r)}{r(2-kr^{k-1})},
]
and the contour integral has uniformly bounded integrand after removing z^(−L−1). The prefactor claim follows from r=1/2+O(u).

Taylor expansion in kδ_k=o(1) gives δ_k=u+ku²+O(k²u³), hence
[
\log(1+\delta_k)=u+(k-1/2)u²+O(k²u³).
]
In particular if L tends to infinity,
[
\log\Pr(\mathrm{absence})
=-Lu-(k-1/2)Lu²+O(ku+Lk²u³+\rho^L)
]
for an absolute ρ<1 (the contour error can be divided by the leading term). The second term vanishes at the global #902 threshold p=Θ(k²2^k); but at L∼c·4^k/k the ratio to the leading exp(−Lu) tends to exp(−c), with no unknown prefactor. This correction is a cost of forbidding long monochromatic runs on one skew tape, not a comparison between independent witnesses. The root is the same dominant pole as for compositions with parts 1 through k−1, the higher-order Fibonacci version of the guarded staircase. This does not establish the unrestricted minimum in #902.
