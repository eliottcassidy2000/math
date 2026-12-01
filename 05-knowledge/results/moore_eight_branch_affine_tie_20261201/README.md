# Eight omitted Moore branches: an affine tie does not obstruct reconstruction

Extends the [seven-branch reconstruction and 114-pair bound](../five_cubes_fermat_moore_defect_cover_20261201/README.md). In a hypothetical degree-57 Moore graph, **any automorphism of the exterior leaf graph preserving its branch partition lifts uniquely** after omitting any eight branches. In particular, intact exterior mate pairings after eight omissions would lift to an involution, ruled out by [Ishida's no-involutions theorem](https://arxiv.org/abs/2606.29183v2). Thus every pairing has broken-link vertex-cover number at least **nine**. This does not show that a pairing with a small cover must exist.

## 1. The tied case

Omit eight branches of 56 leaves from a radius-two chart. Write \(D\) for their internal adjacency, \(Y\) for the 49 exterior branches' adjacency, and \(C\) for exterior-by-omitted incidence. Let \(M\) be a permutation of exterior leaves preserving \(Y\) and the exterior branch partition. The full Moore equation implies that \(M\) commutes with \(CC^\top\), since the head term is block-diagonal with one all-ones block per exterior branch. The uncentered off-block equation is
\[
YC+CD+C=J.
\]
For \(S=C^\top C\), its restriction to branch-centered vectors is \(56I-D^2-D\); on branch constants it sends the eight constants to 49 times their sum, repeated eight times. In particular the 392-eigenspace is exactly the global constant line, since the centered spectrum is bounded above by \(56+\tfrac14\).

Each row of \(C\) selects one omitted label in each part, and two rows share at most one label. Their intersection graph is recorded by the positive off-diagonal entries of \(CC^\top\). A true star, the support of a column \(c_p\), is a 49-clique. In a clique with no common label, the rows through any one label are disjoint outside it. A clique row not through that label can hit them in at most seven parts, so at most seven clique rows use the label. Counting from a fixed row bounds a nonstar clique by \(1+8\cdot6=49\). At equality, every label in use occurs seven times; every part supplies seven labels.

This bound is genuinely tied. The 49 rows \((x,y)\in\mathbb F_7^2\) with labels \(x\) and \(y-sx\), \(s\in\mathbb F_7\), meet pairwise in exactly one of their eight parts; none of the labels is common to all rows. That is why the seven-branch large-clique argument cannot simply be reused.

## 2. Why the exterior action cannot send true stars to affine cliques

Call a column faithful in the domain if \(M c_p\) is another true star, and faithful in the range if it is the image of such a column. Let \(u,v\) be the indicators of the respective complementary (false) sets of labels. Images of the faithful columns correspond bijectively, so \(M C u=C v\).

A false image clique intersects a true star in zero or seven rows. If the latter star were faithful in the range, applying \(M^{-1}\) would make that intersection one of two distinct true stars, which have at most one common row. Thus every row of any false image clique uses only false range labels, so \(Cv=8\) on it. It follows that \(Cu\) is either 0 or 8 at every row. Write \(Cu=8w\) with \(w\) the corresponding row indicator. Every column in the false domain has all 49 entries inside \(w\), whereas no faithful column meets \(w\). Hence \(C^\top w=49u\) and \(Su=392u\). Since that eigenspace is one-dimensional, either all stars are faithful or none is. This argument does not require \(M\) to be an involution.

If all images were false, \(R=C^\top MC\) would have entries divisible by seven. From \(MCC^\top M^\top=CC^\top\) we get \(RR^\top=S^2\), so every entry of \(S^2\) would be divisible by 49. For distinct omitted labels \(i,j\) in one branch, each has 49 exterior-common-neighbor partners in each other omitted branch, with seven missing partners. Let \(x_b\) be the size of the intersection of their missing sets in another branch \(b\). The contribution of that branch to \((S^2)_{ij}\) is \(42+x_b\); their own branch contributes zero. Thus \(\sum_b x_b\) is a multiple of 49 and is either 0 or 49. Whenever two same-branch labels share a missing partner anywhere, their missing sets must agree everywhere.

Between any two omitted branches the missing-partner relation is seven-regular on both sides. The preceding equality therefore partitions each branch into groups of exactly seven with identical missing sets in all seven other branches. Fix a missing partner in one branch: its seven reverse neighbors are exactly one such group, and no other label can belong to the same group. Applying this argument in both directions identifies corresponding groups across each pair of branches. Any actual omitted edge must join corresponding groups (a direct edge cannot have a common neighbor), as must an omitted two-step route between distinct branches (an exterior common neighbor would give a square). Taking an actual two-step route via any third branch proves consistency of the group correspondences around triangles of branches.

Consequently \(D\) splits into blocks with seven leaves in each omitted branch. Appending the eight local heads and the root to one block gives an 8-regular graph of girth at least five on \(8\cdot7+8+1=65\) sites. The radius-two ball exhausts the graph, so it would be a degree-eight Moore graph. An elementary spectral obstruction suffices: its two centered eigenvalues would be \((-1\pm\sqrt{29})/2\), with equal multiplicities by integrality and conjugacy, necessarily 32 of each. The resulting trace \(8-32\ne0\) is impossible. Thus all images are faithful.

## 3. The branch labels are still recoverable if the omitted block disconnects

Faithful images give a unique omitted permutation \(L\) with \(MC=CL\). It remains to recover the omitted branch partition and \(D\); row membership alone would not suffice if \(C\) had an unexamined kernel.

Every component of \(D\) has the same number of leaves in every omitted branch, since the internal matchings are bijective. Its degree is seven and girth at least five, so it has at least 50 sites; hence at least seven per branch. There cannot be eight components, since then each component would have exactly seven per branch and yield the same forbidden augmentation. Thus the number \(k\) of components is at most seven. On the centered space only the eigenvalue \(7\) of \(D\) can belong to \(\ker C\), by \(56I-D^2-D\) and \(\|D\|\le7\). That eigenspace consists of component constants (intersected with the centered space). Together with the branch-constant kernel, the whole kernel is exactly
\[
\{(r_b+s_j) \text{ on branch/component cells }(b,j):\ \text{global mean }0\}.
\]
Here the mean on component constants weights each \(s_j\) by the common number of leaves of that component in a branch.

Coordinates that agree under every kernel vector recover the cells. If there is a single component this already recovers the branches. If \(2\le k\le7\), take ordered differences of evaluations on the kernel, counting once per ordered pair of cells. Such a nonzero difference occurs eight times for a same-branch pair, \(k\) times for a same-component pair, and once if both indices differ. Indeed the row and column coefficients of a difference are separately zero-sum, so equality of differences does not acquire any extra identifications on restricting to the single global-mean hyperplane. These three distinct multiplicities recover both partitions, which \(L\) must preserve as partitions because it preserves \(\ker C\).

Commuting the off-block equation by \(M,L\) gives \(C(LD-DL)=0\). Both \(D,L\) preserve the kernel and its orthogonal complement; on the complement \(C\) is injective. On the kernel \(D\) acts by \(-1\) on mean-zero branch constants and by \(7\) on mean-zero component constants; the recovered partitions give commutation there too. Hence \(L\) preserves \(D\). Extend \(L,M\) to the heads by their branch actions and fix the root. This is the unique full automorphism stabilizing the omitted branches and inducing the specified exterior action. The restriction map is therefore a group isomorphism for this chart with these markings. In the pairing case \(M\) has order two, so its unique lift has order two, giving the stated contradiction. A smaller cover can be padded to eight.

Run `node verify.js` to replay the affine-plane tie, the kernel-multiplicity separation and the small spectral obstruction. These checks supplement the proof; they do not search for a Moore graph.
