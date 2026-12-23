# Coherent connected graphs of fixed positive surplus are asymptotically cubic-kernel expansions

Extend the [coherent tree](nemenyi-even-edge-tree-otter-cancellation-asymptotic.md) and [unicyclic](nemenyi-coherent-unicyclic-walsh-dihedral-cycle-index.md) species. For any fixed integer surplus s=e−v≥1, let g_s(n) count connected simple sign-compatible supports on n vertices with n+s edges. Then
\[
g_s(n)\sim \frac{K_s}{c^{3s}\Gamma(3s/2)}\rho^{-n}n^{3s/2-1}.
\]
Here ρ,c are the signed rooted-tree critical constants and K_s is the finite weighted number of connected cubic multigraph kernels on 2s vertices, with loops and multiple edges allowed and each kernel weighted by the reciprocal of its half-edge automorphism group order. The full tournament spectrum has unbounded surplus, so this theorem concerns one fixed-surplus layer only.

## Kernel reduction and parity

A connected graph of surplus s≥1 has a nonempty two-core. Suppress all maximal degree-two paths in that core, allowing loops and parallel edges in the kernel. The resulting connected multigraph has min degree≥3, e−v=s, so v≤2s and e≤3s, with equality precisely for cubic kernels. There are finitely many kernel types at fixed s.

Every unsubdivided kernel vertex and every internal vertex of a subdivided edge carries an attached rooted tree. Root-preserving automorphisms of such a tree must be even, because they preserve all oriented outward branch edges and fix the rest of the graph. Therefore each decoration has exactly the rooted OGF R from the earlier theorem.

Temporarily distinguish kernel vertices and orient each kernel edge for constructing its ordered sequence of internal decorations. The unrestricted subdivision OGF for kernel K is R(z)^{v(K)}(1−R(z))^{−e(K)}. Impose simplicity: forbid too-short loop subdivisions and having two parallel edges both unsubdivided. These restrictions replace at least one freely variable chain by finitely many possibilities, reducing the pole order by at least one.

A nonidentity kernel automorphism either permutes distinct edge chains, forcing equal decorations on the moved chains, or reverses at least one chain, forcing a palindrome. (If every half-edge and each orientation is fixed the automorphism is identity.) The moved/reversed chains then have OGFs involving R(z^q), q≥2, instead of independent arbitrary sequences, with at most a central R(z) factor in a palindrome. These are bounded near ρ and reduce the pole order by at least one. Kernel vertex decoration restrictions cannot increase that order. Thus all nontrivial stabilizer configurations are lower-order in coefficient asymptotics. For a trivial kernel stabilizer every allowed rooted automorphism is even, so the graph is sign-compatible. The identity term of the orbit count gives the leading term divided by |Aut K|; whether a nontrivial stabilizer meets the orientation sign rule can only affect lower-order terms. This proves that the parity restriction on the kernel contributes no leading penalty beyond its rooted-tree decorations.

Only cubic kernels reach pole order 3s; their R^{2s} numerator tends to one at ρ. As 1−R(z)~c√(1−z/ρ), the leading OGF is K_s c^−3s (1−z/ρ)^−3s/2, with unique dominant singularity by the tree law. Coefficient transfer proves the formula.

## Exact compensation constants

Pair 6s stubs arranged at 2s labeled 3-stub vertices. Dividing by (3!)^{2s}(2s)! removes vertex and local half-edge labels; disconnected kernels are a multiset of connected kernels. Consequently as a formal series
\[
\sum_{s\ge1}K_s t^s=
\log\left(1+\sum_{s\ge1}
\frac{(6s-1)!!}{6^{2s}(2s)!}t^s\right).
\]
There are no convergence claims for this formal series over s. At s=1 the theta kernel contributes 1/12, the dumbbell 1/8, giving K_1=5/24. At s=2 the formula gives K_2=5/16. In particular connected bicyclic coherent graphs have asymptotic (5/(12√π c³))ρ^−n n^1/2, exceeding unicyclic connected counts by a factor of order n^1.5. For each fixed surplus the exponent increases by 3/2 per extra independent cycle. This explains why extending the pseudoforest sector by even a fixed bicyclic allowance changes its asymptotic scale.

Three archive roots: [F7 cubic Fejér kernel](https://github.com/eliottcassidy2000/math/commit/dfed21d30a70cbe40ccd4ea06f44798adbb6c2a5), [skew parity bicyclic spectral audit](https://github.com/eliottcassidy2000/math/commit/046b05e905d27f987f064fa82b547bca5e643c43), [seven-arc rooted kernel](https://github.com/eliottcassidy2000/math/commit/b566f2aaf9a961e63ac0d29d92dc4802341bfd17). The trivalent kernel here is an exact bounded-surplus component geometry, not a proof of a degree57 Moore graph or any prime conjecture.
