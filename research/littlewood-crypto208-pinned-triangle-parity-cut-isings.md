# Pinned tournament triangle parity: exact cut-Ising phase and charge spectrum

Source [000208 polynomial Fourier growth](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000208-polynomial-fourier-growth/tex), all six substantial TeX sections read. Its general bound uses a phase slicing on the Boolean degree Rees algebra; semistable restriction stays between half-angle walls, and the sum/difference recursion is paid by the mass of a cone. Riemann's complete-tournament quadratic threshold suggested removing the symmetry hypothesis and allowing arbitrary frozen arc sets and heterogeneous noise.

## Signed transform
Fix a baseline tournament T, score vector d, and free graph H (other arcs frozen). Let x be the indicator of reversed free edges, b=B_H x over F2 (boundary parity on each vertex). Then
```
(-1)^(cyclic triangles of T^x) = (-1)^(cyclic triangles of T) * (-1)^(wt(b)/2 + d.b).
```
Proof: transitive triple count is sum_v binom(d_v,2); if scores change by integer s_v, the change is sum_v d_v s_v + binom(s_v,2). Here sum s_v=0, and b_v=s_v mod2, in {0,1}. For all signed integers s, binom(s,2)=floor(s/2) mod2; summing floors gives -wt(b)/2. Thus the parity depends only on boundary, even when the selected arcs do not themselves form an Eulerian directed subgraph.

For each connected component C of H with m vertices, b ranges uniformly on the even binary subspace of C. The only possibly nonzero Walsh frequencies are cuts delta_H(S). On a component their *signed* coefficient, apart from the common baseline sign, is
```
2^(1-m/2) cos(pi*(m-2 wt(d_C+1_S))/4).
```
Indeed sum over even b equals the real part of the product of (1+i*(-1)^(d_v+1_S(v))), divided by 2^(m-1). Coefficients multiply across components. For odd m the magnitudes are 2^(-(m-1)/2) on every cut. For even m they are 2^(-(m-2)/2) on exactly the cuts satisfying
```
|S intersect C| = epsilon_C mod2,
epsilon_C = m/2 + sum_C d_v mod2.
```
There is a genuine eight-phase sign register, rather than merely a rank value.

## Arbitrary edge-dependent noise
Assign every mutable edge its own retention rho_e in [0,1]. The exact noisy absolute Fourier mass is the product over components of
```
2^(-r_C/2-1) sum_{S subset C, allowed} product_{e in delta_H(S)} rho_e,
r_C=m-1 (odd m), m-2 (even m).
```
Here both complementary shores are counted, so the factor 1/2 is necessary. This is a zero-field cut partition function with an explicit parity restriction in even components. It recovers the complete-graph formula without assuming any symmetry of pins or noise. For a fixed connected component and charge, adding free edges can only decrease mass at fixed common rho in [0,1]. Hence completion can only increase its representation threshold.

## Exact forest threshold
On a tree every edge subset is a cut modulo complementary shores. Thus for odd m the mass is exactly 2^(-(m-1)/2) product_e(1+rho_e). Uniform threshold is sqrt(2)-1 for every odd tree of size >=3, versus near one for the complete tournament. This attains the general quadratic Boolean radius on a sparse free graph.

For even m let J be the unique edge set having all vertices odd (the T-join for T=C), obtained by taking an edge iff one side of its deletion has odd size. Since |S| mod2=|delta(S) intersect J| mod2, the exact mass is
```
2^(-m/2) [product_e(1+rho_e)
          + (-1)^epsilon * product_{e notin J}(1+rho_e) product_{e in J}(1-rho_e)].
```
At even m, |J| lies between m/2 and m-1: every vertex in J has positive odd degree; paths attain the lower bound (perfect matchings), stars the upper. For epsilon=0 and common 0<rho<1, the mass decreases strictly with |J|, so the smallest threshold is attained by a tree with a perfect matching and the largest by a star. For epsilon=1 the ordering reverses. A whole spanning even component always has epsilon=0 because m/2+sum d=m^2/2 is even. Any constant function or linear character uses threshold 1 when its norm never exceeds 1.

## Exact global charge constraint for disconnected free graphs
With component vertex sets fixed, changing the baseline orientation of a cross-component frozen edge toggles the degree-parity sum on both endpoint components. All such cross edges exist in the underlying complete tournament. If one component has odd cardinality, the charges on all even components can therefore be chosen independently by flipping edges to that component. If all components have even cardinality, the only constraint is XOR of their charges =0, since sum d=n(n-1)/2. Pairwise toggles generate every even-weight change, giving sufficiency. These are genuine distinct pinned baselines, not changes in permitted free flips.

For forest H this gives an exact optimization over all pinned baselines. For each even component write its mass as A_C(1+(-1)^epsilon z_C), with z_C=product_{e in J}(1-rho_e)/(1+rho_e). The odd factors are fixed. Max mass is always achieved with all epsilon=0. Min mass uses all epsilon=1 if allowed; if all components are even and their count is odd, one component must instead have epsilon=0. Choose one minimizing (1+z_C)/(1-z_C), equivalently smallest z_C (handle endpoints by continuity or direct products). This is a finite global compatibility cost not visible from separate components.

## Checks and archive links
Checked signed-support magnitude against exact integer Walsh transforms on 277 pinned graph/baseline cases, orders 2–5, with at most eight mutable arcs; proof uniform in n. Formulae are general mathematical claims, no Lean rerun. [Paley dyadic gate repair](https://github.com/eliottcassidy2000/math/blob/main/research/euclid-paley-parity-triangle-dyadic-gate-repair.md), [old Eulerian cut Fourier squares](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/tournament_cut_fourier_squares_20261020/README.md), [quadratic prefix joint Walsh tensor](https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-gilbreath-quadratic-prefix-joint-walsh-tensor.md), and [odd-cycle indispensable switch](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/littlewood_staircase_odd_cycle_linear_indispensable_switch_20261211.md) connect the boundary and eight-phase sign laws. In contrast to a fixed score affine cube, this noise norm is sensitive to which physical arcs are free. Neither parity nor its sharp noisy representation proves integer triangle count or Gilbreath.
