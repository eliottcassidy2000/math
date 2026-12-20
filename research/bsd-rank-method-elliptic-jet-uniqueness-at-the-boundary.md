# Reading the BSD rank preprint: where a point becomes identifiable

This is a digest of the [December 19 rank preprint, §1.3](https://github.com/openai/math/tree/main/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026), and a proof of a separate geometric stress test. The preprint claims the equality over `Q`, not the refined leading-coefficient formula. This note does not certify the manuscript or its upstream dependencies. [Wiles's official formulation](https://www.claymath.org/wp-content/uploads/2022/05/birchswin.pdf) distinguishes the two assertions.

## What the method uses and what our models actually test

1. **From points to an analytic zero.** The manuscript compares flags of sections moved by independent points. One height estimate sums by translation round and another by interval. The local correction records overlaps of evaluation maps, and its averaged Frobenius correlations reproduce a weighted point-count sum. The archive's [marked Frobenius–Hermite window](https://github.com/eliottcassidy2000/math/blob/ba7518d266b3fd5511750d8630625d4e088dd922/research/frobenius-window-hermite-jet-collision-smith.md) has an exact analogue of one ingredient: two jet packets may lose independent conditions when their marks coincide. Its Smith numbers do not give the global height comparison or control the averaging limit.
2. **From an analytic zero to directions.** Fixed-degree variations of coupled vanishing conditions produce a quadratic loss, and polarization measures cross terms. The manuscript uses a second-moment estimate, not the rank of the mean matrix, to find a sample with enough independent directions. The earlier [Hodge cube Gram calculation](https://github.com/eliottcassidy2000/math/blob/ba7518d266b3fd5511750d8630625d4e088dd922/research/hodge-eight-plane-boundary-quartic-fiber-lattice.md) is a useful contrast: its known geometric divisors give an actual Gram matrix before averaging, and it still has to separate rank, integral generators and ambient realization. A Paley trace matrix gives local traces, not manuscript directions.
3. **From directions to points.** A direction in a real Gram space is not a rational point. The preprint describes obtaining a characteristic-zero functional supported at a short jet of one point, forcing that point to be rational using compatible tests at many primes, then using a separate height comparison to show independence. Below is a test of the *point recognition* step, not of the construction of that functional or of the prime and slope estimates.

## The first alias at the jet cutoff

Work over an algebraically closed field of characteristic zero on an elliptic curve E. Let V=H⁰(E,L) for a line bundle L of degree b. For a point P, let J_k(P) be the annihilator of H⁰(E,L(−kP)) in V*. It consists of the linear functionals using at most the first k Taylor coefficients at P, independent of a local coordinate.

For distinct P,Q and 0<k,l<b the exact intersection dimension is
```
dim(J_k(P) ∩ J_l(Q)) = k+l−b + h⁰(E,L(−kP−lQ)).
```
Indeed both individual evaluation maps are onto by genus-one Riemann–Roch, and the rank of their joint map is b minus the dimension of its kernel. For k+l<b the intersection is zero. At k+l=b it is one-dimensional exactly when L≅O(kP+lQ), and zero otherwise: a degree-zero line bundle has a nonzero section iff it is trivial. Above the cutoff the intersection has dimension k+l−b. In particular the strict inequality in the preprint's uniqueness argument is sharp. Distinct marked supports can conflict **without the points colliding**, in contrast to the affine Hermite example.

### How many distinct points can explain one signal at b=2k?

The maximum number of distinct points P for which the *same nonzero* functional is in J_k(P) is
```
k=1: 2       k=2: 4       k=3: 3       k≥4: 2.
```
These are maxima over curves, bundles and functionals. For a fixed L, the graph of pairwise ambiguity has an edge P–Q exactly when `[k]P+[k]Q` equals the Picard label of L of degree 2k (using an origin). It is a union of complete bipartite pairs of distinct [k]-fibers and cliques over fixed fibers of the complementary label. Pairwise ambiguity does not mean all those edges use the same functional.

**Pencil test for a common alias.** If one functional uses three or more distinct supports, pairwise comparison forces all the bundles O(kP) to be one bundle M and L≅M². Choose two supports P,Q and sections s_P,s_Q of M with divisors kP,kQ. The pencil W=span(s_P,s_Q) is base point free. Its evaluation tensored by M gives a short exact sequence
```
0 → O_E → M ⊕ M → M² → 0.
```
On global sections, the resulting quotient H⁰(M²)/(W·H⁰(M)) is the one-dimensional H¹(O_E). It is the common functional line after dualizing. A third section s_R with divisor kR gives the same alias iff the connecting map on s_R H⁰(M) vanishes. Pulling the sequence back along multiplication by s_R gives an extension of M by O_E, in H¹(M⁻¹). The connecting map is pairing with this class via Serre duality, using the trivial canonical bundle. It vanishes on all of H⁰(M) iff the extension splits. A splitting is a lift through M⊕M of multiplication by s_R, hence a pair of scalars and exactly the condition s_R∈W.

Thus each support of that alias is a distinct totally ramified fiber kP of the same pencil map E→P¹. [Riemann–Hurwitz](https://stacks.math.columbia.edu/tag/0C1B) gives total ramification 2k, so three or more supports are impossible at k≥4 and the maxima at k=2,3 are at most 4,3. The facts used about dimensions and duality are the [genus-one specialization of Riemann–Roch and Serre duality](https://stacks.math.columbia.edu/tag/0BS6). At k=1, use the degree-two map given by L and an unramified fiber. At k≥4, the pair is attained by taking L=O(kP+kQ) for any two distinct points.

**Explicit equality examples.** For k=2 take y²=x³−x and L=O(4O), with basis 1,x,y,x². The functional extracting the y coefficient factors through the two Taylor coefficients at O and at each of the three points with y=0. The pencil is span(1,x) inside H⁰(O(2O)); their double fibers are the four ramification fibers. For k=3 take y²=x³+1 and L=O(6O), with basis 1,x,y,x²,xy,x³. In H⁰(O(3O)) the sections 1,y−1,y+1 give whole fibers 3O, 3(0,1), 3(0,−1) of the y-map. Their products with 1,x,y lie in span(1,x,y,xy,x³). The x² coefficient functional is therefore the same nonzero alias at all three points.

## Over Q the common functional can be rational while none of its supports is

If b>2k and a nonzero Q-defined functional really has one geometric k-jet support, uniqueness makes that support Galois-invariant and hence Q-rational. At equality, neither step can be abbreviated to “the functional is rational”:

- **Four nonrational supports.** Use the smooth projective model of y²=x⁴−2, with its two rational points at infinity as a pole divisor D of degree two. Take M=O(D), L=M² and W=span(1,x). The basis 1,x,x²,y of H⁰(L) follows by pole orders and Riemann–Roch. The Q-linear functional extracting the y coefficient annihilates W·H⁰(M)=span(1,x,x²). Its four supports are the branch points above the roots of x⁴−2, all conjugate by Eisenstein. The maximum four proves there is no additional rational support.
- **Three nonrational supports on a Fermat-type cubic.** Take Y³=X³−2Z³, with rational point [1:1:0]. Set M=O_E(1), L=O_E(2) and W=span(X,Z). The point X=Z=0 is off the curve, so this is base point free. All six quadrics restrict independently, and the rational functional extracting the coefficient of Y² annihilates W·H⁰(M). Each line X=αZ for α³=2 cuts the triple point [α:0:1], and the maximum three excludes any further support. Again no support is rational, despite the rational functional and rational origin.

This is the Galois version of a lost mark: the whole support set descends but no member does. It complements the independently checked [pairwise boundary and higher-order seam examples](https://github.com/eliottcassidy2000/abstract-structures/blob/0011879e9a8065c9e46f3745744d93db3d150c3b/abstract-concepts/bsd-rank-digest-jet-boundary-and-higher-order-seams.md) and [the distinction between scalar and mixed Gram data](https://github.com/eliottcassidy2000/math/blob/b3b82e94ade348045c7115735b154c1e46798ef8/research/weil-bsd-dec19-mixed-phase-and-sharp-jet-recognition.md). The geometric observation does not bypass the manuscript's burden of constructing a supported functional in the required comparison family.

## What this transfers

The older Frobenius–Hermite and tournament reconstruction tests become a sharp *support label* question here: a functional at the limiting width may admit a small finite set of geometric supports even if its underlying vector is recovered perfectly. The pairwise graph is exact, and the pencil test distinguishes genuine common labels from pairwise-only overlap. One extra unit of line-bundle degree rules out every two-support alias of order k, uniformly, by Riemann–Roch. This supplies a checkable boundary for the preprint's decoding argument. It does not turn the finite-field trace board, an eigenvalue count, or this geometric lemma into a rank proof.
