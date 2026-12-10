# All sublinear depths: the wrap grid is a dense closed horocycle

Euler's moving-base Hecke estimate reached B=o(q^(25/32)). In the growing-depth regime the same set of lattices admits a second reading: it samples a continuous periodic horocycle with mesh exactly 1/B. This gives the joint Haar law for **every** sequence B→∞ with B=o(q), without Ramanujan or any Hecke estimate, even on composite boards. On prime boards, a scale-aware Möbius remainder also extends the full marked critical-moment asymptotic to every sublinear depth.

## Exact orbit, not a limiting identification

For every q and r modulo q, the scaled winding lattice is
\[
\Lambda(q,r)
=\begin{pmatrix}\sqrt{B/q}&0\\-r/\sqrt{Bq}&\sqrt{q/B}\end{pmatrix}\mathbb Z^2
=u_{-r/B}\,a_{q/B}\mathbb Z^2,\qquad
u_t=\begin{pmatrix}1&0\\t&1\end{pmatrix},\quad a_L=\operatorname{diag}(L^{-1/2},L^{1/2}).
\]
The period of this left-unipotent orbit is exactly L=q/B: conjugating by a_L makes t/L the integer lower entry. Thus the q samples form a uniform Riemann grid on a closed horocycle of length L, with constant mesh 1/B. For a compactly supported smooth function F on the space of lattices, its derivative along u_t is uniformly bounded. The difference of the sampled and continuous normalized averages is at most ||UF||∞/(2B). As L→∞, the continuous horocycle average tends to Haar by [Sarnak's closed horocycle equidistribution](https://doi.org/10.1002/cpa.3160340602). Smooth approximation therefore gives weak convergence of the sampled lattices. No primality hypothesis occurs in this paragraph.

Reflect r to the shorter wrap (only reflects one lattice coordinate and does not change count or work), and omit the O(B) deep endpoint wraps. Their fraction tends to zero. The sail count and the least work read continuously off the same bracketing lattice basis except on the Haar-null cone-boundary/horizontal degeneracies. Hence their joint law is the [same count–work Haar law](https://github.com/eliottcassidy2000/math/tree/789728a9040bfadeee3c2fbbbaf8b3b8358d700a/05-knowledge/results/hamilton_shallow_wrap_joint_work_cycle_tail_20261210). For bounded B and prime q, the separate Hecke argument still applies, so every sequence 1≤B=o(q) on prime boards is covered by the two arguments.

## Critical matching without a logarithmic loss in depth

On prime boards retain the work mark V=2W/(Bq). Fix a nonnegative integer j, set Z=C/sqrt(Bq), and average over shallow shorter wraps. The [fixed-depth marked formula](https://github.com/eliottcassidy2000/math/blob/835124c23493fd7aa1d833f7ff305ea2a3d04358/05-knowledge/results/hamilton_shallow_wrap_mixed_mellin_beta_bias_20261210.md) is valid with B=B(q)=o(q), including its o(1) remainder:
\[
\mathbb E[Z^2V^j]
=\frac{\log q+\log B}{2\zeta(2)(j+1)}
+K_j+K^{\rm ar}_{B,j}
+\frac1{j+1}\left(\frac\gamma{\zeta(2)}-\frac{\zeta'(2)}{\zeta(2)^2}\right)+o(1).
\]
The constants have exactly the definitions in the fixed-depth note. Here are the uniformity points that matter.

For a large fixed cutoff R, a wrap with Z≥R has a disjoint rational capture with denominator b≤H=√(q/B)/R. As in the signed work proof there are O(BH²)=O(q/R²) such wraps. Write n=Bb+e with 1≤e≤Bb the signed offset magnitude. The exact sail gives C=Bq/n+O(e), with V=2e/n+O(e²/(Bq)). Because n is of order Bb and j is fixed, replacing the raw marked normalized square by Bq(2e/n)^j/n² costs O_j(1) on each such wrap, uniformly in B and q. Changing the threshold to n≤Y=√(Bq)/R introduces a relative O(R^(-2)) band; using A_{B,j}(n)≤n/B in that band makes its average contribution O_j(R^(-2)). The b≥2 capture centers are at least q/H from the omitted endpoints by numerator positivity, so no additional shallow deletion is required. Möbius inversion and primality give the same arithmetic sum, 2BΣ_{n≤Y}A_{B,j}(n)/n². The normalization changes from all modular residues to shallow ones by O(B/q); the normalized moment is O_j(1+log(Y/B)) above the cutoff, since A=0 for n≤B and A(n)≤n/B thereafter. Thus this normalization error tends to zero even when B/q shrinks arbitrarily slowly.

It remains to replace the finite arithmetic correction by the infinite series uniformly. For this purpose include b=1 temporarily. Define the unrestricted integer weight-sum
\[
a_{B,j}(m)=\sum_{m/(2B)\le b<m/B}\bigl(2-2Bb/m\bigr)^j
\]
over positive integer b, and subtract its integral to obtain g(m)=a_{B,j}(m)−m/[2B(j+1)]. By bounded variation, |g(m)|≤C_j for m≥B; for m≤B the sum is empty and |g(m)|≤m/(2B). The coprime count minus its main term is μ*g. The removed b=1 terms have support B<n≤2B and are all below Y for fixed R eventually. Therefore the absolute tail of the arithmetic correction is bounded by
\[
O\left(B\sum_{m\ge1}\frac{|g(m)|}{m^2}
                 \min(1,m/Y)\right)
=O_j\left(\frac B Y(1+\log(Y/B))\right)=o(1).
\]
For the inequality sum first over the Möbius divisor d with dm>Y and use Σ_{d>Y/m}d^(-2)≪min(1,m/Y); for the equality split at m=B and m=Y. This is a log of the relative scale Y/B, not log Y. Finally below R the joint horocycle limit gives the bounded truncated moment, and its log R term cancels the arithmetic one as R→∞. In particular j=0, together with the uniform count first-moment bound, gives the full unmarked variance throughout the unconditional sublinear range.

## The endpoint is genuinely different

If B/q→β>0, the mesh 1/B still vanishes but the closed horocycle has bounded length 1/β. It converges to that periodic orbit rather than Haar (before restricting wraps). Also the discarded deep wraps need no longer be negligible. Thus the sublinear threshold reflects actual geometry, not a limitation of the moving-base norm bound.
