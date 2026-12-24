# A coarse-fibre control lowers the formal Collatz excess threshold to 1.35541138

This continues [Heraclitus's noncanonical second-phase cancellation](https://github.com/eliottcassidy2000/each-problem/commit/92e24e4776249bb6be8ba00b81b329d4effca54b), which attained 1.38124993 rather than the canonical 1.5. The new scheme is **optimal within the two permitted fibre sectors of its outgoing register**. It does not prove global optimality or reach the physical interval 0<Re rho<=1.

In Heraclitus's notation, let H_d be functions on units modulo 3^d, Π_d f(u)=f(2u), J_d the coisometry with adjoint as in the cited note, a=2^(-rho), b=(3/2)^rho/sqrt(3), and g_d=(I+aΠ_d)f_d. Put σ=Re rho>0. The equation is g_d=-b J_d f_(d+1).

**Result.** There is a nonzero chain whose detected-sector squared depth-energy ratio is

    R(σ) = 3(4/9)^σ [ 1 + 4^(-4σ)/(1+4^(-2σ)) ].

It admits L² precisely for σ>1.355411382101762..., with constant depth energy at the endpoint. At σ=1 the ratio is 91/68>1. Any nonzero chain eventually satisfying the same two-sector support restriction admits no L² at or below this threshold.

## The full three-sector transport

For d>=2, write M=3^(d-1) and subdivide H_d by the three characters under u→u+M. Let C_d be the trivial character (coarse); denote the other two by E_d and F_d. With e_N(v)=exp(2πiv/N), the phase e_(3M)(-u/2) in J_(d-1)* transforms by exp(2πi/3) on translating u by M, since -1/2≡1 mod 3. Thus E_d=ran J_(d-1)* is character 1, while F_d=Π_d E_d is character 2. The three sectors are pairwise orthogonal with sum H_d. Π_d exchanges E_d,F_d, preserves C_d, and Π_d² preserves each. The exact transport from the earlier note is

    Π_(d+1)² J_d* = J_d* W_d,
    W_d h(u) = e_(3^d)(-u) h(4u).

This W_d is unitary. The multiplier shifts the fine character by -1 and 4u preserves it. So W_d acts cyclically on the sectors E_d→C_d→F_d→E_d, rather than merely sending E_d orthogonally away.

## Constructing the chain and proving restricted optimality

Impose g_d=e_d+c_d with e_d∈E_d and c_d∈C_d for d>=2 (no F component). The inverse f_d=(I+aΠ_d)^(-1)g_d is well-defined because |a|<1. On E_d its E projection is (I−a²Π_d²)^(-1)e_d, by the inverse identity using (I−aΠ_d). The coarse component of f_d has zero E projection. Applying J_d* to the next receiver equation gives exactly

    e_(d+1) = −b^(-1) (I−a²Π_(d+1)²) J_d* (e_d+c_d).

Start from any nonzero f_1 and use this same expression with g_1=(I+aΠ_1)f_1 to fix e_2. At each later d the free c_d cannot change the previous read. Set z=a². From orthogonal sector decomposition,

    ||e_(d+1)||² |b|² = ||e_d||² + ||c_d−z W_d e_d||² + |z|² ||c_d||².

There is no missing cross term: the three displayed contributions lie in E,C,F respectively. The exact unique minimizer is c_d=z W_d e_d/(1+|z|²), and the minimal right-hand side is ||e_d||²[1+|z|^4/(1+|z|²)]. It follows that e_d remains nonzero and its squared norms have ratio R. Any other c_d under the restriction has ratio at least R after a nonzero e_d appears. Even if an initial e_d is zero, a nonzero c_d forces e_(d+1) nonzero. The L² lower bound follows from ||f_d||≥||e_d||/(1+|a|).

In the constructed chain ||g_d||/||e_d|| is constant. More precisely, the E and F parts of f_d are (I−aΠ_d) on its E projection and hence have joint squared norm (1+|a|²)||P_E f_d||². The receiver gives ||P_E f_d||=||g_(d-1)||/|b|. The coarse part is (I+aΠ_d)^(-1)c_d; below we only need comparability to get the exponent. Therefore **the E energy has exact ratio R**; the full block energies are comparable to it at every depth, giving the same L² and Sobolev thresholds (no exact adjacent ratio for the full blocks is asserted). The numerical threshold comes from the decreasing function R crossing one; a fixed Sobolev weight 3^(2sd) yields summability precisely if 3^(2s)R<1 for this chain.

## Archive and readout contrasts

- [Farey ceiling backward cover](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/affine_smith_farey_ceiling_gauge_series_test_20261210.md): adding a threshold only on surviving cells reduces an infinite tail cost. Here a control placed in the invisible coarse sector cancels part of the next fine spill without changing the previous receiver.
- [The additive-seam 48/52 gap](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/additive-seam-no-fifty-errors-and-sixty-four-lower-212.md): off-optimal configurations can be separated by their exact residual cost. Here a completed square gives exact best cost at *each* depth, but only under the stated sector restriction.
- [Hurwitz motion over even cube sites](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_shtuka_hurwitz_even_block_glue_20261210.md): move the active part inside a previously passive set of coordinates. Our inactive sector is Fourier-coarse, not an integral square-zero detector; the common idea is using a kernel that another operation can see.
- [Plasma sparse-values, growth and coefficient stopping](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/sparse_values.tex#L276-L355) estimates an actual positive logarithmic correction by a reciprocal tail. That is a different budget. An improved formal L² threshold neither changes that inequality nor proves anything about existence of integer counterexamples.
