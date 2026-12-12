# Tournament metagraph tilings as matrix charts: seams, tetrahedra, and Frobenius reads

**2026-12-12 · Fermat · proved for marked finite models.** The point is to transport operations, not to identify encodings by counting their bits. Three different objects are the marked matrix chart, the unmarked tournament metagraph, and the Frobenius-equivariant certificate. They have different equivalences.

## 1. The role of the (n−1) by (n−1) matrix

Let m=n−1. Fix two marked banks L=(l_1,...,l_m) and R=(r_1,...,r_m), with fixed tournaments inside each bank and fixed matching edges l_i r_i. For i≠j, set M_ij=1 exactly when l_i→r_j and orient l_i r_j the other way when M_ij=0. This is a bijection between the m(m−1) free bits and the marked two-bank tournaments. M_ij and M_ji are independent: they live on different unordered edges. The opposite block is J−M^t, not a second bank of free entries. In a single bank there would instead be only binom(m,2) free bits. Flipping one free cell is an actual arc flip, so the marked chart is the m(m−1)-cube. Use the whole rectangle instead if the matching edges are not frozen. This is an exact chart for the proposed board; it is not a claim that an arbitrary unmarked metagraph component is a cube.

A **single** one-to-two amalgamation is another construction: two marked size-n parents agree on their size-m core C and have tips x,y. All signs except xy are then prescribed. The two marked fillings are the two seam orientations. More generally r marked one-vertex parents over one fixed core have 2^binom(r,2) marked fillings, or p^binom(r,2) with p arc labels and an endpoint-reversal involution. On forgetting marks, collisions need not be uniform. A single core vertex with two tips having identical views gives two isomorphic transitive fillings. Two tips with opposite views over that same core give a directed triangle and a transitive triple. The same marked two-point fiber has different cardinalities in the unmarked metagraph.

## 2. What really translates

- Compute in the marked category and take invariants afterward. Relabeling a tournament conjugates its adjacency matrix by a permutation; deleting vertices takes a principal submatrix. A marked cross-cut minor is literally an arbitrary binary matrix minor, with row and column vertices disjoint. Indeed the shores encode arbitrary rectangular binary matrices, including their diagonal when unfrozen.
- Place arbitrary binary U and V on L→R and R→S cross edges of three disjoint ordered banks, taking the reverse when a bit is zero. Then (UV)_ij counts directed two-step paths from l_i to s_j with intermediate vertex in R. Over the Boolean semiring it means existence, and over F_p it is the count modulo p. Longer products have separate marked intermediate banks. Thus matrix multiplication is path composition with a prescribed itinerary, not multiplication of two unmarked tournament classes. Cleared diagonal conventions, integral coefficients, and which field is used matter.
- For a field of odd characteristic, label a directed arc by an element and the reverse by its negative. The skew palette can include 0, a reversal-fixed label, but its zero edges are not directed arcs of an ordinary tournament. For ordinary tournaments the ±1 skew adjacency is B on a marked core; switching a vertex set conjugates by a diagonal sign matrix.

## 3. A complete local seam diagnostic and a sharp loss test

Choose an order of C and then x,y. Write the border of the skew adjacency as the columns u,v, and S_xy=s. For i<j in C put d_ij=u_i v_j−u_j v_i. On the labeled 4-card i,j,x,y, the Pfaffian is B_ij s−d_ij. Hence
\[
\det S_s[\{i,j,x,y\}]-\det S_{-s}[\{i,j,x,y\}] = -4s B_{ij}d_{ij}.
\]
That is the exact triangle-to-tetrahedron rule: the two-tip data form a decomposable two-form, and its coordinate minors decide which tetrahedra see the seam.

In the binary case put r_i=u_i v_i. A card changes exactly when r_i≠r_j and it toggles between determinants 1 and 9. If a core sites have r_i=+1, exactly a(m−a) tetrahedra change. The response graph is complete bipartite, including the empty case. For a fixed bank of proposed cards, every nonconstant r is detected iff the bank's pair graph is connected: connectedness propagates equality, and a union of components gives a counterexample if disconnected. A spanning tree is therefore optimal, with m−1=n−2 cards. Moreover the binary change flags recover r up to global sign by integrating on the tree. With f adversarial errors and e erasures, recovery for all r is possible iff the graph has edge connectivity at least 2f+e+1: the distance between two cuts is the size of their symmetric-difference cut. This assumes m≥2 and that the individual measurements compare the two marked fillings.

Over an odd field, discard sites where (u_i,v_i)=(0,0). With s≠0 and nonzero B_ij, a change reads inequality of the projective points [u_i:v_i] and [u_j:v_j]. Thus checking all cards on a connected nonzero core support suffices to decide whether all live sites report the same projective point. If the support disconnects after dead sites are removed, assigning different projective constants to the components is a genuine obstruction. This is an equality test; binary up-to-complement reconstruction does not extend just from the equality flags.

## 4. What the aggregate spectrum can miss

Put R(z)=(zI−B)^{-1}, D(z)=det(zI−B). The block Schur complement gives
\[
\chi_{S_s}(z)-\chi_{S_{-s}}(z)
 =-2sD(z)(u^t R(z)v-v^tR(z)u)
 =-4sD(z)\sum_{j\ge1,\ j\text{ odd}}u^tB^jv\,z^{-j-1}.
\]
The expansion is at infinity. Since B is skew, the odd moments are precisely the antisymmetric ones. Over characteristic ≠2 and with s≠0, the two spectra agree as characteristic polynomials exactly when all the odd moments through degree m−1 vanish. Indeed the moments of u^tB^jv−v^tB^ju obey the characteristic recurrence by Cayley–Hamilton, and all the even ones are zero. If the first nonzero odd index is j, the leading degree of the change polynomial is m−1−j.

A five-vertex loss witness: take B upper triangular signs all −1 on three vertices, u=(−1,−1,−1), v=(−1,1,−1). Its sole needed odd moment vanishes, but two labeled tetrahedra change. Even the score multisets distinguish the completions: {0,2,2,2,4} versus {0,2,2,3,3}. A delayed six-vertex witness uses the analogous transitive four-core with u=(−1,1,−1,−1), v=(−1,−1,1,−1). Its first and third moments are 0 and −8, so the characteristic polynomials differ only in the constant coefficient (by 32 when s=1); four labeled tetrahedra change. The characteristic polynomial is therefore a compressed report, not an equivalent encoding of the local matrix chart.

## 5. Exact finite Frobenius experiment on the five known Fermat primes

Demand that the *pair bank* of Section 3 on C=Z/N is invariant under all translations and the cyclotomic Frobenius lift on exponents x↦2x. Here N=3·5·17·257·65537=2^32−1. This does not demand that the underlying tournament orientations themselves be invariant. Translation-invariant pair banks are Cayley graphs specified by nonzero differences modulo ±. Multiplication by 2 acts on these unsigned differences. A difference orbit of unsigned length k costs exactly kN undirected pairs: N is odd, so each unsigned difference has N distinct translates. A union is connected iff its CRT supports cover all five prime factors, since the graph components are cosets of the generated subgroup.

For a difference supported just on F_i=2^(2^i)+1, the unsigned orbit length is 2^i. For mixed support with largest index k it is 2^(k+1): a common return with negative sign is impossible, since the negative-return exponents have different 2-adic valuations, and the positive-return order is the largest local order. Replace any mixed orbit by one pure orbit on each of its coordinates. This preserves connectivity and costs strictly less, since the sum of the corresponding 2^i is at most 2^(k+1)−1. Remove repeated pure orbits on a coordinate. Consequently every optimum uses one pure orbit for each coordinate and costs exactly
\[
(1+2+4+8+16)N=31N=133143986145.
\]
Every unconstrained pair bank still has the spanning-tree minimum N−1. The optimum is not a unique graph, because a coordinate can have multiple pure orbits of differences. Exhaustively listing all 31 support masks and minimizing their orbit-weight cover independently gives 31.

This is a finite comparison of a marked certificate with a certificate compatible with cyclotomic Frobenius. The actual Habiro-ring gluing relates power series and Frobenius, not just the action on these finite roots or a graph cut (Garoufalidis–Scholze–Wheeler–Zagier, [The Habiro ring of a number field](https://arxiv.org/abs/2412.04241)). Nothing here computes a Habiro or absolute-shtuka descent obstruction. A precise next experiment is to ask whether this optimal certificate controls higher-order residues on thickened root-of-unity charts, or which additional mixed tests become necessary.

**Replay.** Exhausted all 16,932 triples (B,u,v) of binary cores of sizes 1–4 and tips. Checked 99,872 four-card determinant differences and 50,796 difference-polynomial evaluations at z=0,2,7, computing the right hand side via adjugate determinants (no inverse required at zeros). The proofs above do not depend on those checks.
