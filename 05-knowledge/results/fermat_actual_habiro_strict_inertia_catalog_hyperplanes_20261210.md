# A component test for tame boards with a strict inertia catalog

Let \(E=k^r\) have prescribed basis \(v_1,\ldots,v_r\), \(k=\mathbf F_p\) with \(p\) odd, and \(V=E\oplus ke_0\). There are two different meanings of a prescribed marking:

1. Every prescribed line must appear somewhere, but other inertia lines may also occur.
2. The prescribed lines must appear and **no other inertia line may occur**, even on the extra rows of a decomposable basis.

This note studies the second condition. For a target hyperplane \(L=A^\perp\subset\Lambda^2 V\) with \(A\ne0\) alternating, the unrestricted board is always realizable by the [codimension threshold](fermat_actual_habiro_plucker_sharp_codimension_gap_20261210.md). In contrast, under the strict catalog the exact number of unattainable directions is
\[
 \boxed{\#\text{active components of the commutator graph of }A-1.}
\]
Form the graph on the prescribed basis: put an edge \(ij\) iff \(A(v_i,v_j)\ne0\); count each nontrivial connected component and count a singleton \(i\) iff \(A(v_i,e_0)\ne0\). The graph does **not** include \(e_0\) as a vertex; using it would erroneously link distinct power constraints.

## Proof

A row admitting prescribed inertia \(kv_i\) is exactly a nonzero element of the star \(v_i\wedge V\) (all its elements are decomposable). Thus the maximum reachable subspace inside \(L\) is \(M=\sum_i S_i\) with \(S_i=L\cap(v_i\wedge V)\). Necessarily any board using the catalog has row span in \(M\). Conversely each row in each \(S_i\) is legal with mark \(kv_i\), and their union spans \(M\); add zero rows to guarantee that all \(r\) marks occur. The tame construction can give these marks at distinct primes.

For any alternating \(B\) annihilating \(M\), the star condition says that \(B(v_i,-)\) is a scalar multiple \(t_i A(v_i,-)\) if \(A(v_i,-)\ne0\), and is zero otherwise. The scalar is unique when it exists. Skew symmetry enforces \(t_i=t_j\) precisely at nonzero commutator edges, giving one independent scalar per active connected component. Conversely every such assignment makes an alternating form \(B\): use \(B(v_i,e_0)=t_i A(v_i,e_0)\), set \(B(e_0,e_0)=0\), and use the agreeing values on edges. This determines every coefficient. Therefore \(\dim M^\perp\) is the number of active components and \(\dim L/M=\dim M^\perp-1\). There is at least one active component because \(A\ne0\).

If \(r\ge3\), **the reachable space \(M\) takes exactly \(\dim M\) sites, with all prescribed marks occurring**. Each \(S_i\) has dimension at least \(r-1\ge2\). Choose one global coordinate order on the wedges of the full basis and echelonize each \(S_i\) in this order. A pivot of \(S_i\) is incident to \(i\), so any coordinate occurs as a pivot for at most two stars. For any index set \(I\), the \(S_i\) for \(i\in I\) have at least \(|I|\) distinct pivots between them. Vectors with those pivots are independent in \(\sum_{i\in I}S_i\). This is the [Rado criterion](https://doi.org/10.1093/qjmath/os-13.1.83), as in [Parmenides's prescribed-mark argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796934343795059), and supplies independent nonzero choices, one from every star. Extend them to a basis of \(M\) using rows from the same star union. In particular the strict hyperplane problem, for \(r\ge3\), either needs exactly \(\dim L\) sites or is impossible no matter how many sites are supplied.

For example, if \(A\) has no commutator entries and \(A(v_i,e_0)=1\) for every \(i\), then all \(r\) vertices are active singletons. Each prescribed star has only pure commutator tests, so \(M=\Lambda^2 E\) and \(r-1\) power directions of \(L\) cannot be hit. A noncatalog inertia direction such as \(v_i-v_j\) can read the missing power difference. This is literal failure of the allowed catalog, not an extra-padding cost.

## Exact frequency over hyperplanes

For uniformly chosen nonzero \(A\), equivalently a uniformly chosen hyperplane after projectivization, the polynomial counting active component numbers before conditioning is
\[
 P_{r,p}(z)=
 \sum_{G\text{ on }[r]}(p-1)^{|E(G)|}\,
 p^{r-i(G)} z^{c_{\ge2}(G)}
 (1+(p-1)z)^{i(G)}.
\]
Here \(i(G)\) is the isolated vertex count and \(c_{\ge2}(G)\) is the number of nonsingleton components. Nonzero edge values have \(p-1\) choices each, nonisolated power entries are freely arbitrary, and an isolated vertex is active for precisely its \(p-1\) nonzero power values. The unique constant term is the zero form. Thus the defect-\(j\) probability is \([z^{j+1}]P_{r,p}/(p^{\binom{r+1}2}-1)\). At \(p=3,r=3\), the exact counts of nonzero forms are \(600,120,8\) for defects \(0,1,2\); dividing by two gives the hyperplane counts \(300,60,4\).

For fixed \(r\ge3\) the strict catalog fails with probability \(r p^{-(r-1)}+O_r(p^{-r})\). A specified vertex is an active singleton with probability \(p^{-(r-1)}(1-1/p)\) before conditioning. The chance that all other vertices are inactive then is lower order; two specified active singletons simultaneously cost at least \(2r-3\ge r\) missing edges. Failure without active singletons requires a cut with both sides of size at least two, costing at least \(2(r-2)\ge r\) missing edges whenever such a cut exists. Excluding the zero form does not change the stated error. These frequencies are over the hyperplane coefficients, not over primes.
