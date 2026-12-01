# Five cubes recover Petersen; seven omitted branches cannot hide Moore frame defects

This extends the [Golay \(S_5\) and 112-root result](../golay_quintic_octad_moore_leakage_20261201/README.md). There is a literal Platonic realization of the small Moore graph. For the degree-57 candidate, the count of forced pair breaks improves from 36 to **114**, independent of how the pairs are selected. A separate reconstruction shows that concentrating all broken links on at most seven branches would produce an involutory automorphism.

## 1. Which five is doing which work?

The [Gauss–Wantzel criterion](https://alozano.clas.uconn.edu/wp-content/uploads/sites/490/2022/12/amstext35.pdf#page=79) makes a prime-sided regular polygon constructible precisely when its prime is Fermat. The five classical examples are 3, 5, 17, 257, 65537. This is not a proof that there is no sixth; see the earlier [constructible polygon thread](../chanpak_63_group_actions_20261129/POLYGONS.md). In particular \(\mathbb Q(\zeta_5)\) has cyclic Galois group \(C_4\), with a quadratic real subfield \(\mathbb Q(\sqrt5)\). A pentagon is therefore constructible even though a general quintic with group \(S_5\) is not solvable by radicals: the five positions of a regular pentagon do not constitute a generic five-root Galois action.

The five convex regular solids follow instead from \(1/p+1/q>1/2\) for Schläfli symbol \(\{p,q\}\): the ordered pairs are \((3,3),(3,4),(4,3),(3,5),(5,3)\). The last two are dual and have rotational group \(A_5\), the spherical \((2,3,5)\) case of the [earlier 5/6/7 comparison](../hidden_compositions_5_6_7_eleven_20261113/README.md). Their six axes of order five (opposite icosahedral vertices or opposite dodecahedral faces) are the six Sylow-5 subgroups, as in the [quintic resolvent](../monogenic_pentagon_resolvent_20261128/README.md). The stabilizer of such a subgroup in \(S_5\) is the solvable affine group \(C_5:C_4\): translations change a cyclic labeling and multiplication by a unit changes its generator. Its \(C_4\) on generators is the same power action as on fifth roots of unity. In \(A_5\) the stabilizer has order ten. This is one actual group-theoretic bridge, not a claim that the number of solids explains the number of Fermat primes.

### Petersen from the five cubes in a dodecahedron

Represent the 20 dodecahedral vertices by
\[
(\pm1,\pm1,\pm1),\quad(0,\pm\phi^{-1},\pm\phi),\quad
(\pm\phi^{-1},\pm\phi,0),\quad(\pm\phi,0,\pm\phi^{-1}).
\]
Take their ten antipodal lines. On representatives of norm \(\sqrt3\), the replay checks in \(\mathbb Z[\phi]\), not floating point, that:

1. There are exactly five sets of four lines with squared pairwise dot product 1. Each is the set of body-diagonal lines of an inscribed cube. Indeed a centered cube must have such lines; conversely any three representatives in such a four-set have nonsingular Gram matrix, and for this census one set is the standard cube and the others are its rotations (equivalently the signed Gram matrices agree up to representative signs and order).
2. Each line belongs to two cubes and each unordered pair of cubes labels exactly one line.
3. Two different lines have squared dot 1 when their labels intersect, and 5 when disjoint.

Thus the graph on lines joining at absolute dot \(\sqrt5\) is exactly \(KG(5,2)\), the Petersen graph. Its Moore property is transparent: a line has three disjoint two-subsets to choose from; two overlapping labels have exactly one common disjoint label. This is a literal Platonic encoding of degree three, not a proposal that dodecahedral symmetry survives unchanged at 57. In particular the quadratic \(\sqrt5\) that describes the measurements need not describe the group's arbitrary permutations.

## 2. A proof that pair defects cannot be localized to one branch

Use the usual radius-two chart: 57 branches of 56 leaves, one matching for each unordered branch pair. Choose **any** fixed-point-free mate involution in each branch, not necessarily from \(D_8\). A split source pair is one whose two images in a matching fail to be mates. For one unordered matching the count is the same in either direction. Call the sum over unordered links \(B\). The earlier 36 bound is [the trace-rounding test](../golay_quintic_octad_moore_leakage_20261201/README.md); in particular \(B\ne0\).

Suppose all failures touch one branch, so the complement's leaf adjacency \(Y\) commutes with the exterior mate involution \(M\). On centered branch spaces write the full leaf adjacency as
\[
 X=\begin{pmatrix}0&C^\top\\C&Y\end{pmatrix},\qquad X^2+X=56I.
\]
Here \(C^\top C=56I\), \(YC=-C\), and \(Y^2+Y=56I-CC^\top\). Thus \(\ker(Y+I)=\mathrm{im}\,C\). It is \(M\)-invariant, so \(MC=CL\) for some \(L\). Every component of \(C\) is a matching permutation on a centered fiber, so \(L\) is the conjugate of an actual exterior mate involution by any one of those matchings; constants are fixed as well. Replacing the omitted branch's mate involution by \(L\) now makes **every** matching intact, contrary to the trace obstruction. In particular a defect pattern supported on an entire star cannot work, even if that star is not required to retain any pairing.

## 3. Stronger count: at least 114 pairs must split

Conjugate the putative Moore adjacency \(A\) by the simultaneous mate transposition \(M_{\rm all}\), fixing the root and heads, to get \(A'\). Write \(U\) for the active leaves, \(u=|U|\), \(r_x\) for the number of removed neighbors at an active vertex, and \(b_x\) for its number of original neighbors outside \(U\). Each split source pair gives exactly two removed edges, so \(\sum_{x\in U}r_x=4B\). Also both mates have the same \(r_x\). Let \(a=\min_{x\in U} r_x\).

For any removed or added neighbor \(y\) at \(x\), one has \(b_y\le r_x\). Indeed subtracting the Moore identities gives \((A'-A)A e_z=0\) for every inactive \(z\). An inactive neighbor of \(y\) must therefore be witnessed by an opposite-type changed neighbor at \(x\). Any two vertices have at most one common neighbor, so there are no repeats among these witnesses.

Choose a minimum-change mate pair in \(U\). For each of its \(a\) split exits there are four distinct changed neighbors of its two members, all in the target branch. Each of those neighbors has at least \(57-a\) original neighbors in \(U\). Within one target branch the four active neighborhoods are disjoint (the only common neighbor can be their inactive head); across two branches at most 16 pairs of neighborhoods intersect, each in at most one leaf. Thus
\[
u\ \ge\ 4a(57-a)-16\binom a2=236a-12a^2.
\]
The graph of removed edges also gives \(u\ge a^2+1\) by its radius-two girth bound.

**When \(a=1\) there is a stronger bound \(u\ge254\).** In the single split target branch the quartet \(Q\) has no inactive neighbors except its head. Its 224 different leaf neighbors, together with \(Q\), give a baseline of 228 active vertices. Put \(t=u-228\). Any active vertex outside \(Q\) has at most \(4+t\) active neighbors: among the 224 baseline neighbors it can share at most one with each member of \(Q\), except a member it is adjacent to shares none (triangle-free). If it has a neighbor in \(Q\), there is only one such neighbor, compensating for precisely that missing term. The other active neighbors must come from the \(t\) additional leaves. If \(t\le24\), all non-quartet vertices have \(b_x\ge53-t>4+t\ge r_x\). No removed edge can join two such vertices, by the preceding \(b_y\le r_x\) inequality. All broken links then touch the quartet's branch, just ruled out. Hence \(t\ge25\) and the even count \(u\) is at least 254.

To finish, allow \(c\) clean branches (no broken incident link). Then \(a\ge c+1\) by the \(b_y\) bound, since each changed neighbor has its head and at least \(c\) frozen exits. Also \(r_x\le56-c\), implying \(c\le27\). The induced exterior on the remaining \(N=56(57-c)\) leaves is \((56-c)\)-regular and its centered Rayleigh quotient is at most 7 by extending centered vectors by zero to the full Moore graph. Thus
\[
\sum_{x\in U}b_x\ge (c+1)u+(49-c)u(1-u/N).
\]
Summing \(b_y\le r_x\) on directed removed edges gives
\[
 a\sum b_x\le \sum r_xb_x\le\sum r_x^2
 \le 4(56-c+a)B-(56-c)au,
\]
where the last step uses \(a\le r_x\le56-c\). Therefore
\[
 B\ge \frac{a u\big((106-c)N-(49-c)u\big)}{4N(56-c+a)}.
\]
The expression increases for \(0\le u\le N\), so substitute the proved lower bounds and take ceilings. Across \(c=0,\dots,27\) and all feasible integer \(a\), the smallest result is 114 at \(c=0,a=1,u=254\); the first fixed-\(c\) values for \(c=0,1,2,3,4,5\) are 114, 367, 749, 1208, 1711, 2231. This improves the old count without assuming a particular geometry or treating the mate pairs as graph edges.

## 4. Branch cover obstruction through seven omissions

Suppose removing \(q\) branches, \(1\le q\le7\), leaves every exterior link intact. Use the **uncentered** leaf block matrix with omitted block \(D\), exterior block \(Y\), and exterior-by-omitted incidence \(C\). The exterior involution \(M\) commutes with \(Y\) and preserves the all-ones and head contribution blocks, so the full Moore square equation implies that it commutes with \(CC^\top\).

Each exterior leaf gives a \(q\)-element set of omitted neighbors, one per omitted branch. Distinct sets in this indexed family meet in at most one member (no squares). The off-diagonal positive entries of \(CC^\top\) give their intersection graph. An omitted leaf gives a star clique of size \(57-q\). A clique with no common omitted label has size at most \(1+q(q-1)\): fix one set in the clique and group the other sets by their intersection point with it. At any such point the sets through it are otherwise disjoint. A clique member not through the point intersects all of them in its \(q\) entries, so the group, including the initial set, has size at most \(q\). An outside set intersects at most \(q\) members of a star, so stars are maximal. Since \(57-q>1+q(q-1)\) for \(q\le7\), the large maximal cliques recover the exact omitted-neighbor stars. Thus the exterior mate action extends uniquely to an omitted permutation \(L\) with \(MC=CL\).

On centered fibers \(C^\top C=56I-D^2-D\), which is positive definite since \(\|D\|\le q-1\le6\). On branch constants, \(C\) sends the vector of constants to its sum repeated in all exterior branches. Consequently its only kernel is the omitted branch-constant vectors of sum zero. The permutation \(L\) preserves this kernel, so it permutes omitted branches: two coordinates are in the same branch iff every vector in the kernel agrees in those coordinates (the case \(q=1\) needs no comparison). In centered spaces the off-block equation is \(YC+CD+C=0\); commuting by \(M\) and using injectivity gives \(LD=DL\). On branch constants the same commutation holds because the quotient of \(D\) has one matching per distinct branch pair. Extend \(M,L\) to the branch heads and fix the root. It is now an actual nontrivial involutory automorphism, since it has order two on the exterior and its permutation of stars likewise has order dividing two.

Invoking [Ishida's no-involutions theorem](https://arxiv.org/abs/2606.29183v2) gives a second obstruction: **the graph of broken links needs vertex-cover number at least eight**, hence at least eight broken links. The reconstruction up to the forced involution is independent of that theorem. Mechanistically the threshold is the large-star inequality \(q^2<56\), not a repeated occurrence of five. In particular one cannot keep an intact pairing board and try to hide all frame breaking behind five special branches.

These results do not show an arbitrary Moore graph must admit a pairing with few defects or a small defect cover. That missing implication is exactly why they do not settle unrestricted existence. A constructive next target is to determine whether the five surviving \(\mathrm{PSL}(3,4)\)-type holonomy actions in the [prior filter](../moore57_quadratic_tensors_20261125/PRIMITIVE-HOLONOMY-AND-EDGE-SEPARATION.md) can simultaneously support a full sharply transitive row and its overlapping route constraints.

Run `node verify.js` for the exact dodecahedral incidence and finite numerical checks.
