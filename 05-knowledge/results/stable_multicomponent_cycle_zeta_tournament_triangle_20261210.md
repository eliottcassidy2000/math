# Stable cycle zeta: a negative integer reads a tournament triangle

December 10, 2026. The [two-jump spectral-zeta endpoint](stable_spectral_zeta_across_two_jump_endpoint_20261210.md) isolates closing on one interval. Here inclusion–exclusion removes all local terms on separated intervals and exposes cycles of a prescribed component graph. With phases it gives an exact tournament test: at \(s=-3\), the sign distinguishes a directed triangle from a transitive one.

## Component gluing

Use disjoint bounded intervals \(I_i\) at positive distances, indexed by vertices \(i\in V\) of a finite simple connected graph, \(|V|\ge2\). On \(L^2(I_i)\), \(A_i\) is the killed symmetric \(\alpha\)-stable generator, \(0<\alpha<2\), with whole-line symbol \(|\xi|^\alpha\); see [Chen–Kim–Song for the killed realization](https://doi.org/10.4171/JEMS/231). Define \(K_{ij}:L^2(I_j)\to L^2(I_i)\) along edges by the kernel
\[
k_{ij}(x,y)=c_\alpha |x-y|^{-1-\alpha},
\qquad K_{ii}=0.
\]
Allow optional phases \(K^\theta_{ij}=e^{i\theta_{ij}}K_{ij}\), \(\theta_{ji}=-\theta_{ij}\), with absent edges zero. On a subset \(S\), put \(A_{S,\theta}=\bigoplus_{i\in S}A_i-K^\theta|_S\). With all edges and no phases this is the killed generator on the union. Every phased or thinned version is selfadjoint with strictly positive spectrum: its quadratic form on \(f\) is at least the full unphased killed form on the vector \(|f|\), since each cross-kernel is nonnegative. The latter has a uniform positive lower bound from jumps out of a bounded enclosing interval. The perturbations are bounded, and all these operators have compact resolvent and trace-class heat operators.

Set
\[
H_V(t)=\sum_{S\subseteq V}(-1)^{|V|-|S|}\operatorname{Tr}e^{-tA_{S,\theta}},
\qquad
Z_V(s)=\sum_{S\subseteq V}(-1)^{|V|-|S|}\operatorname{Tr}(A_{S,\theta}^{-s})
\]
initially for \(\Re s>1/\alpha\), with the empty term zero. Let \(\ell\) be the shortest length of a closed walk in the component graph visiting every vertex. For closed walks of length \(\ell\) let
\[
W_\theta=\sum_{(i_0,\ldots,i_\ell=i_0)\,:\, \{i_j\}=V}
 \operatorname{Tr}\big(K^\theta_{i_0 i_1}\cdots K^\theta_{i_{\ell-1}i_0}\big)
\]
where the sum includes rooted walks, so rotations are counted as they occur in the operator trace. Then
\[
H_V(t)=\frac{W_\theta}{\ell!}t^\ell+O(t^{\ell+1/4}),\qquad
Z_V(-j)=0\ (0\le j<\ell),\qquad Z_V(-\ell)=(-1)^\ell W_\theta.
\]
The relative zeta is holomorphic for \(\Re s>-\ell-1/4\). Without phases the leading coefficient is strictly positive. With phases, walks and their reverses pair, giving the cosine of the summed phase around the walk; vertex-dependent gauge phases cancel exactly. If the graph is disconnected, no covering closed walk exists and the alternating heat trace is identically zero.

## Exact tournament test

On three labelled vertices put all edges in and give each directed comparison phase \(+\pi/4\) in its chosen direction and \(-\pi/4\) in reverse (either global convention gives the same cosine). The sextet of rooted triangle walks contributes
\[
Z_{\{1,2,3\}}(-3)=
-6\,\cos(\theta_{12}+\theta_{23}+\theta_{31})\,
c_\alpha^3 \int_{I_1\times I_2\times I_3}
\frac{dx\,dy\,dz}{(|x-y||y-z||z-x|)^{1+\alpha}}.
\]
A cyclic triangle has total phase \(\pm3\pi/4\), so the relative zeta is **positive**. A transitive triangle has total phase \(\pm\pi/4\), so it is **negative**. The scalar therefore distinguishes the two possible cycle types without a small-interval or constant-kernel approximation. Rephasing just one edge by \(\pi/2\) gives the sine quadrature if an oriented holonomy is needed. On four complete components, the \(-4\) reading sums the three unoriented Hamiltonian circuit weights with their holonomy cosines; Fourier extraction in the edge phases separates the circuits. The vertex deletion is acting as an exact selector of walks with full support.

## Proof

Expand the bounded off-diagonal perturbation by the time-ordered Dyson series about the block-diagonal heat semigroup. The \(n\)-jump term is integrated over \(n+1\) nonnegative semigroup times with sum \(t\), of volume \(t^n/n!\). A block trace is a closed walk; its term depends only on the vertices and edges it visits. Therefore its inclusion–exclusion coefficient is exactly zero unless it visits every vertex, in which case it is one. The zeroth-order diagonal traces cancel, and a one-jump trace is zero. For \(n\ge2\) use two Hilbert–Schmidt edge factors and bound the other factors in operator norm, so the sum of orders \(n\ge\ell+1\) is \(O(t^{\ell+1})\) in trace norm. This also proves the exact heat-trace cancellation, without a conditional trace rearrangement.

For a fixed edge the semigroup replacement \((e^{-hA_i}-1)K_{ij}=O(h^{1/4})\) in Hilbert–Schmidt norm follows directly from separation. Cut the smooth kernel off in its output variable within \(\varepsilon\) of the interval boundary. The omitted strip costs \(O(\varepsilon^{1/2})\) in Hilbert–Schmidt norm. The cutoff version has form norm \(O(\varepsilon^{-1/2})\) in the Hilbert–Schmidt sense: zero-extend and bound the \(\alpha/2\) form norm by the \(H^1\) norm; the derivative of a smooth cutoff costs \(O(\varepsilon^{-1})\) on a strip of length \(O(\varepsilon)\). Spectral calculus bounds \(e^{-hA_i}-1\) from this form norm to \(L^2\) by \(O(h^{1/2})\). Choose \(\varepsilon=h^{1/2}\). The right-composed estimate follows by adjoint. After cyclic placement of the semigroups, telescope their replacement by identities; another Hilbert–Schmidt edge factor gives the trace error \(O(t^{1/4})\) uniformly on the time simplex. This yields the claimed coefficient integrated over a simplex. Finally \(H_V(t)\) decays exponentially at infinity and
\[
 Z_V(s)=\Gamma(s)^{-1}\int_0^\infty t^{s-1}H_V(t)\,dt .
\]
Subtract the leading power at the origin. The pole at \(-\ell\) of the Mellin integral has residue \(W_\theta/\ell!\), and the reciprocal gamma has slope \((-1)^\ell\ell!\) there. Its earlier nonpositive-integer zeros are uncompensated. This proves both the continuation and the readings.

A directly equivalent positive-mass readout is \(-\int_0^\infty e^{-qt}H_V(t)dt/t\) for \(q>0\), a relative log determinant with no local counterterms. At large \(q\), it is \(-W_\theta/(\ell q^\ell)+O(q^{-\ell-1/4})\). Both versions are statements about a stable comparison geometry, not about the arithmetic Weil form.
