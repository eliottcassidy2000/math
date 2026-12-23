# Typical stable Walsh support has sharp vertex saddle 2δ/logδ

Following [the sharp full-endpoint growth and giant defect core](nemenyi-full-stable-walsh-third-term-giant-core.md), identify the typical number of nonmatching nonsingleton vertices V_δ in the uniform stable high-Walsh support:
\[
\frac{V_\delta\log\delta}{\delta}\xrightarrow{\mathbb P}2.
\]
The unique macroscopic defect component also carries asymptotically all these vertices. Consequently average degree is (1/2+o_P(1))logδ, and total cycle surplus is (1/2+o_P(1))δ. Thus the actual full stable species is neither the coherent tree fringe nor any fixed-surplus cubic kernel gas.

## Refined suppression of the remainder

Write f(d)=½d log d−d log log d+(log2−½)d. The preceding theorem gives log H_δ=f(δ)+o(δ); for connected components log G_d≤f(d)+o(d). It also gives the sharp vertex-profile bound for connected components with κ=v log d/d in compact ranges:
\[
\log G_{d,v}\le f(d)+d(\log(\kappa/2)-\kappa/2+1)+o(d).
\]
The bracket is strictly negative off κ=2. Uniformly for κ outside compact ranges the coarser spanning-tree argument gives log G_{d,v}≤f(d)+C d−v log d/4, for an absolute constant C; this follows from logκ−κ/2≤C'−κ/4 (the range v≤2√d has only O(d) logarithmic count, so also satisfies this inequality for large d).

It follows that for any fixed η>0 the cost of forcing |v log d/d−2|≥η in a connected giant of defect d is exp(−c_η d) relative to the general f(d) upper bound, for large d. The giant defect theorem says its largest component has d_g≥(1−γ)δ with high probability for each fixed γ>0. The other components' combined upper bound is at most (δ−d_g) f(δ)/δ+o(δ), by the monotonicity of f(d)/d and the partition argument. Hence the giant vertex order concentrates at 2d_g/log d_g.

It remains possible at first glance that many tiny components use appreciable vertices despite little total defect. Let t≤γδ be the total remaining positive defect, and v_r their total vertex count. Divide the remainder components at d=√δ.

Small components have log G_d≤(d/2)log d+C d≤(d/4)logδ+C d. Compared to their budget d f(δ)/δ this loses at least (1/5)d logδ−C d for large δ. Their total vertex count is at most three times their defect sum, so the loss is at least (1/15)v_small logδ−C t_small.

For larger remainder components use the uniform profile bound above, with log d≥(1/2)logδ. Monotonicity of f(d)/d gives total log count at most t_large f(δ)/δ+C t_large−v_large logδ/8. Combining and adding the giant bound gives
\[
\log(\text{number of supports with these constraints})
\le f(\delta)+C t-\frac1{15}v_r\log\delta+o(\delta).
\]
The total cost partition factor is exp(O(√δ)); the choices of large-component vertex profiles cost exp(o(δ)) since there are at most δ/√δ such components, and small component counts were already summed over v. The optional isolate contributes only bounded shifts. Thus imposing v_r≥η δ/logδ while t≤γδ loses at least ηδ/15−Cγδ, a positive linear loss on choosing γ sufficiently small in terms of η. Dividing by H_δ proves v_r=o_P(δ/logδ).

Since d_g/δ→1 and the giant has sharp κ=2, adding the negligible remainder gives the claimed vertex saddle and giant vertex fraction. The total graph edge count (excluding matching padding and optional isolate) is (δ+V_δ)/2, which immediately gives the degree and surplus statements.

This proof identifies a macroscopic vertex profile; it does not establish a tight distribution of the residual defect or prove typical support rigidity itself.

Three archive roots: [typical mixed-prime metagraph degree multiplicity](https://github.com/eliottcassidy2000/math/commit/426e05249d39493cde9bf9d32963fd605bf06273), [Paley full-degree Walsh energy](https://github.com/eliottcassidy2000/math/commit/90849e7953b37d1a73dfa893d49edbdf981c3f85), [binary-form class-number entropy](https://github.com/eliottcassidy2000/math/commit/18d96e72375bb1b249810c621070e6789ee4c95a). This is about the stable high-end spectrum of the weighted tournament quotient; matching padding and the original tournament vertex number are separate registers.
