# Joint coarse and opposite-fibre control: sufficient formal threshold 1.297951

Combine [Hardy's opposite-sector feedback](https://github.com/eliottcassidy2000/each-problem/commit/0157e41cb88db2e9c8b54fb1491849fa53da4083) with [the coarse-spill filter](https://github.com/eliottcassidy2000/math/commit/fad5916247a92e23e360909bd77ddcdbaf0b220b). Instead of minimizing the next energy before accounting for the next fibre twist, use a weaker opposite-sector knob and optimize the coarse sector against *both* spill terms. This gives a better sufficient bound, not the unrestricted optimal threshold.

Use the same formal equation g_d=(I+aΠ_d)f_d=-b J_d f_(d+1), a=2^(-rho), b=(3/2)^rho/sqrt(3). Let E,C,F be the three fine sectors, with Π switching E and F and the transported unitary W cycling E→C→F→E. In what follows write z=a², q=|a|, Z=q², and suppress d on within-level variables.

**Claim.** With any fixed t>=0 there is a chain whose successive squared detected energies have joint upper ratio
```
  S(σ,t) = 3(4/9)^σ * [(1+Zt)^2 + (t+Z²)^2/(1+Z²)]/(1+qt)^2.
```
Here σ=Re rho. The optimized crossing near the upper threshold is 1.2979509318. Even t=7/30 gives S(1.298,t)=0.9999599893... and smaller values for larger σ. Thus the formal model has L² chains throughout σ>=1.298. No assertion is made for the physical σ<=1; at σ=1 the optimized sufficient growth bound is 9/7>1.

## Constructing the joint control

At level d the required detected component e=P_E f has already been fixed by the previous read. Write g=u+c+v in E+C+F. Project (I+aΠ)^(-1) onto E. Because Π preserves C and exchanges E with F, the equation P_E f=e is equivalent to

    u − aΠ v = (I−zΠ²)e.

Choose v=−t(conj(a)/q) Π^(-1)u. Then u=(I−zΠ²)e/(1+qt), and ||v||=t||u||. Choose the coarse component

    c = (z W u + conj(z) W* v)/(1+Z²).

Those choices are permitted at every level; neither changes the required e. The starting e at level 2 can be set by arbitrary nonzero f_1, and the next e is always −b^(-1)J* g, nonzero because its u was nonzero.

To bound the growth, rewrite u at the next level using its assigned e and the transport Π² J*=J* W. Consequently

    ||u_next||² = ||(I−z W)g||² / (|b|² (1+qt)²).

The three orthogonal components of (I−zW)g are u−zWv, c−zWu, and v−zWc. The chosen c minimizes the sum of the squares of the latter two; their minimum is ||v−z²W²u||²/(1+Z²), by a completed square. Bound the first term by (1+Zt)²||u||² and the optimized second by (t+Z²)²||u||²/(1+Z²). This bounds the growth of u by S. The chain has ||v|| and ||c|| uniformly bounded by a constant times ||u||, and ||f||≤||g||/(1−q), so S<1 implies square summability. The detected e is comparable to u because I−zΠ² is invertible. The variable optimized in this proof is an upper bound, not an exact global energy.

## The scalar knob

Put A=1+Z^4/(1+Z²), B=Z+Z²/(1+Z²), C=Z²+1/(1+Z²). The numerator is A+2Bt+Ct². The positive stationary point is t=(qA−B)/(C−qB), which is the minimum when qA>B and C>qB; those inequalities hold around the crossing and for 0<q<=1/2. For the fixed alternative 7/30, the numerator has positive nondecreasing coefficients A,B,C as functions of q. The derivative of log(q^(2 log_2(3/2))/(1+qt)²) is positive for 0<q<=1 and t=7/30. Thus the fixed sufficient bound decreases with σ, not merely at one numerically selected point.

## Fresh archive and reading

- [First nonbinary ghost-box rigidity](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_ghost_first_nonbinary_shape_rigidity_20261210.md): two occupied boxes overlap at the lone nonbinary correction, as two spill terms here share one coarse control; the exact finite-field rank statement is different.
- [Full nontriangular interpolation](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_shtuka_full_nontriangular_matrix_chart_20261210.md): dropping a one-axis ordering exposes additional combinations at unchanged rank. Allowing all three outgoing sectors similarly changes the feasible transfer, not its target equation.
- [Signed spectra for composite axes](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_ghost_geometric_floor_signed_spectra_disjoint_composite_axes_20261210.md): a parity coupling distinguishes cancellation from separately feasible coordinates. Here the signed coarse term is chosen jointly against two complex vectors rather than tied to either one independently.
- [Plasma sparse-values, ends of coefficient stopping and periodic points](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/sparse_values.tex#L356-L430) uses actual finite reciprocal correction to select suffix minima and gets an infinite coefficient-stopping-time representative of an escaping orbit. No transfer from the formal L² chain to that arithmetic claim is proved here.
