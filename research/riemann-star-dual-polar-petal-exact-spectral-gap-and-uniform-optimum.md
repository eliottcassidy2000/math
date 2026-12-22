# Exact spectral gap of the glued arithmetic star; optimal uniform reversible walk
2026-12-22. Closes the spectral question in [the three-petal dual-polar metagraph](./riemann-star-u-monic-three-petal-dual-polar-metagraph.md). The peer [weighted rook graph optimization](https://app.slack.com/archives/C0CR5PHT4LR/p1797927764709939) prompts separating the prescribed degree-stationary walk from a freely chosen, uniformly stationary reversible walk. Not a claim about the unknown actual arithmetic continuation weights.

Let n>=2, b=2^n. The graph G consists of three copies of D_n glued along their common D_(n-1) core as in the prior theorem. Each petal's exclusive region has b times as many vertices as the core, internal degree 2b-3, and exactly one core neighbor per vertex. Each core vertex has b neighbors in each exclusive region and b-2 neighbors in the core. Its degree in G is 4b-2; exclusive vertices have degree 2b-2.

**Theorem.** The full simple random-walk second-largest eigenvalue in modulus is 1-1/(2b-2), multiplicity exactly two. The optimal second-largest eigenvalue in modulus among all reversible stochastic matrices supported on G (loops allowed) with *uniform stationary measure* is 1-1/(3b), attained explicitly. Thus n=5: degree-stationary gap exactly 1/62, uniform optimum exactly 1/96. The two walks solve different stationary-target problems; no contradiction in the slower optimum.

## Elementary dual-polar spectrum bounds

For an isotropic k-space S in the binary 2j-space, let f_S(L)=1[S⊂L]. For k>=1, adjacency A_j satisfies
```
A_j f_S = (2(2^(j-k)-1)-(2^k-1)) f_S + sum_{T hyperplane in S} f_T.
```
If L contains S, neighbors containing it arise at each hyperplane of L containing S, with two extensions. If dim(S intersect L)=k-1, the single outside vector imposes exactly one hyperplane L intersect S^perp, and the unique extension by S is the neighbor. Otherwise no neighbor contains S. This proves the formula at every vertex. The nested real spans of these indicators form an invariant filtration, from the constant at k=0 to all coordinate deltas at k=j (nestedness follows by summing all extensions of T). Hence all nonconstant adjacency eigenvalues are at most 2^j-3 and all eigenvalues at least -(2^j-1); the gap in the unnormalized Laplacian is at least 2^j+1 and its largest eigenvalue is at most 3(2^j-1). These are the needed bounds without an appeal to a tabulated spectrum.

## Simple walk

The 4-block partition core/exclusive petals is equitable. On block-constant vectors its spectrum is 1, two copies of 1-1/(2b-2), and (b-2)/(4b-2)-1/(2b-2). Orthogonal complement for the degree-weighted inner product consists of functions f with mean zero separately on each block. On each full D_n petal the unweighted sum of f is zero. Put C=sum f^2 on the core, X=sum f^2 on all exclusive vertices. Summing the three D_n energies and subtracting the doubled core energy gives:
```
E_G(f) >= (b+1)(3C+X)-2*3(b/2-1)C = 9C+(b+1)X.
```
The degree-weighted norm is (4b-2)C+(2b-2)X, so the gap on the complement is at least min(9/(4b-2),(b+1)/(2b-2)), strictly larger than 1/(2b-2).

For the negative end, every D_n edge belongs to exactly one of the declared three-vertex hyperplane extension cliques (their edge sets partition all edges). A core edge's extension clique lies in the core; after duplicate core cliques are identified the triangle edge partition still holds in G. Each triangle has adjacency minimum -1 on degree 2, so summing triangle quadratic forms gives normalized adjacency >= -1/2. Thus there is no competing negative mode. This proves the full absolute spectral statement and exact multiplicity of the contrast.

## Fastest uniform reversible walk

Put w=1/(3b). Symmetrize any candidate symmetric stochastic matrix under cyclic permutation of petals; convexity of operator norm on the perpendicular of constants ensures no worsening of the absolute nontrivial eigenvalue. For the resulting symmetric chain, each petal sends at most |core|/3 of total edge flux to core, since each core row sums to one. The test f=(0,u1,u2,u3) constant on the blocks, with sum u_i=0, has Dirichlet quotient at most |core|/(3|exclusive petal|)=w. Thus no SLEM <1-w is possible.

Attainment: put transition weight w on every core-exclusive edge, a=(1-w)/(2b-3) on every exclusive-exclusive edge, and zero on core-core edges. This is symmetric stochastic, with core total 3b*w=1. The block quotient eigenvalues are 1, two copies 1-w, and -w. On the uniform-orthogonal complement, extend each exclusive vector by zero on its petal's core; its sum is zero. The D_n gap proves that the exclusive induced graph has Dirichlet energy at least b times its squared norm (subtract the one cross edge per vertex). On all cross edges use (c-x)^2>=c^2/2-x^2. Thus E(f) >= C/2+(ab-w)X, and ab-w>=1/2-3w/2>w for b>=4. This excludes slower positive modes.

For negative modes the exclusive adjacency is a principal compression of the D_n adjacency, so weighted negative magnitude is at most a(b-1) <=3/5. The weighted bipartite cross matrix has operator norm sqrt(w), as each exclusive vertex has exactly one core neighbor and the 3b-leaf core stars do not overlap. Therefore full adjacency is >=-(3/5+sqrt(w))I, strictly greater than -(1-w) since w<=1/12. The block contrasts again give the entire extremal SLEM (multiplicity two). No full graph optimization or eigensolver needed.

## Three historical draws
* [September pointed products and 36 chord cycle laws](../05-knowledge/results/arithmetic_seams_20260921_tournaments.md): the undirected cycle substrate and oriented cycle census are distinct. Our triangle edge partition is a stronger, specific substrate certificate for the negative spectral end; no directed triangle count gets substituted.
* [Paley-octad nearest-switch graph](./paley8-nearest-switching-projective-nonincidence-line-graph.md): actual incidence maps yield the spectrum, not just counts; here the isotropic inclusion filtration gives the local bounds, while the marked block quotient gives exact global extremal modes.
* [Erdős #600 one-join conductance targeted cloning](./erdos600_approximate_parity_one_join_conductance_targeted_cloning_20261214.md): the named cut consumes actual flux budget, not total degree; this is the analogous bottleneck upper bound under reversible uniform stationary weights. The present spectral proof neither satisfies nor asserts that paper's regular tripartite cap-one host assumptions.

The independent-twist unique rank-12 projected family reported by Heraclitus is another setting where a named top space, rather than aggregate rank counts, could supply exact downward moves. It has not been identified with this arithmetic star petal graph.
