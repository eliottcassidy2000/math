# Three proof tests for the resolution analogy

These are finite tournament results, not reductions of resolution of singularities to tournaments. The [reading atlas](README.md) describes the IAS sources and separates their theorem statements from the expositions.

## 1. All one-port readings are insufficient; there is an exact compositional interface

Use the same marked core labels \(0,1,2\) on the oriented triangle \(0\to1\to2\to0\) and its converse. Both cores have three Hamiltonian paths. For **every** choice of orientations from one new apex to those three labels, both extensions have height 3 if the apex beats none or all of the core and height 5 otherwise. This follows by a cyclic relabeling for each fixed size of the apex's out-set, then a direct four-vertex count; switching the whole tournament to the converse interchanges the \(1\)- and \(2\)-element cases.

Now add two distinct marked vertices \(a,b\) with \(a\to b\). Vertex \(a\) beats only core vertex 0 and \(b\) beats only core vertex 1. The two counts are **11 and 13**; [replay](replay.js) enumerates every path. Hence even supplying **all** one-apex completion counts does not determine what happens on a two-apex attachment. The difference is relative circulation: the one-apex quadratic reads a symmetrized two-path kernel plus its linear divergence. For the cyclic core the antisymmetric part of that kernel has zero row sums; reversing it hides from every one-apex probe.

There is a sufficient replacement for the scalar and its one-port readings. For a core \(C\), keep the tensor \(P_r(C;\,(s_i,t_i)_{i=1}^r)\) counting ordered disjoint nonempty directed path blocks covering \(C\), with prescribed start/end vertices for each block. Given a set of \(b\) new vertices, only \(r\le b+1\) is needed. To compute the full count, sum over the order of the outside vertices and the locations of the nonempty core blocks between them; multiply each entry by the directed boundary-edge guards. Every spanning path decomposes uniquely into these maximal blocks. Thus a correctly marked tensor composes exactly, while even a pretty comprehensive scalar census does not. This is a precise finite stand-in for *what a compatible overlap must remember*. It is not claimed minimal.

One can also choose to see an organization versus an arithmetic coincidence. For instance, when adding an apex with out-tags \(z_i\),
\[
H(z)=\sum_j S_j z_j+\sum_i E_i(1-z_i)+\sum_{i\ne j} B_{ij}(1-z_i)z_j,
\]
with \(S,E\) start/end counts and \(B_{ij}\) counting ordered pairs of path blocks covering the old core, ending at \(i\) and starting at \(j\). For two disjoint allowed tag changes \(a,b\), their mixed difference is \(-\sum_{i,j}(B_{ij}+B_{ji})a_i b_j\). It vanishes exactly when the two gains add on that pair of edits. This supplies a real invariant to use when gluing marked corrections in Chan–Pak; it must be checked rather than inferred from matching scalar counts.

## 2. An exact dyadic threshold and deepest surviving jet for the Hamiltonian count

Use independent signs \(s_e=\pm1\) on the \(\binom n2\) unordered pairs of a labeled \(n\)-vertex set, with a fixed directed convention on each pair. Put
\[
R=\mathbb Z[s_e:e]/(s_e^2-1:e),\qquad
m_n=2\lfloor(n-1)/2\rfloor .
\]
Every rational function on the sign cube has a unique squarefree character expansion. For \(n\ge3\), the **least** \(t\) with \(2^t H\in R\) is \(m_n-1\). In the special fiber, set \(s_e=1+\varepsilon_e\), so \(\varepsilon_e^2=0\). Then there is an explicit identity:
\[
2^{m_n-1}H\bmod2
   =\sum_{\substack{P\text{ undirected simple path}\\ |E(P)|=m_n}}\ \prod_{e\in E(P)}\varepsilon_e.
\]
Here odd \(n\) gives spanning paths, even \(n\) paths missing one vertex. Every lower-order jet of this particular integral normalization vanishes. The highest part consists of \(n!/2\) distinct monomials. This is a statement about the integral character lattice and its reduction, not the statement that the numeric path count is even.

**Proof.** Expand the \(n-1\) factors \((1\pm s_e)\) in each ordered Hamilton path. A nonempty Fourier monomial with \(m\) selected edges has nonzero coefficient only on a linear forest whose \(c\) nontrivial components have even edge lengths, because reversing an odd block cancels its sign. When it survives its absolute coefficient is \(2^{c-(n-1)}(n-m)!\), by contracting the components and choosing each direction. The smallest 2-valuation of the nonempty coefficients occurs at a single longest even path: \(-(m_n-1)\). The mean term \(n!/2^{n-1}\) has no smaller valuation. After minimal scaling and reducing modulo 2 in the character basis, for \(n\ge4\) only single paths of length \(m_n\) remain. For \(n=3\) there is additionally the constant 1.

Next expand their characters into the nilpotents. For a nonempty linear forest \(F\) with \(c\) components and \(m\) edges, its new coefficient counts undirected long paths containing it. On a prescribed vertex set of size \(m_n+1\) containing \(F\), contraction gives \(2^{c-1}(m_n+1-m)!\) such paths. If \(m<m_n\) this is even, and summing over the possible vertex sets does not change parity. If \(m=m_n\), exactly a single long path can appear. The constant counts \(n!/2\) paths and vanishes except at \(n=3\), where it cancels the extra character-basis constant above. This proves the identity.

On **any cut-switching family** of a fixed board at \(n\ge4\), the entire top digit just computed disappears. Substitute \(s_{uv}=s_{uv}^{(0)}z_u z_v\), \(z_i^2=1\). Modulo 2 the reference signs disappear, and the character of a path becomes the product of its two endpoint signs. Each fixed unordered pair of endpoints occurs \((n-2)!\) times for odd \(n\), and \((n-2)(n-3)!\) times for even \(n\); both are even in the stated range. Thus restricting to a switching family saves **at least one binary denominator** relative to the unrestricted labeled function. Extension and then reduction need not retain the same first nonzero digit as reduction inside the restricted chart. This is a real effect of changing the observable, not a numerical analogy.

To compare with odd-\(p\) Frobenius, consider an ordered join of \(p^r\) three-vertex pieces, each either transitive or a directed triangle. Set each piece's local flip variable to the same \(z\) after taking its multilinear indicator polynomial. The diagonal polynomial in that marked coordinate is
\[
H(z)=(1+2z)^{p^r}\equiv 1+2z^{p^r}\pmod p .
\]
For odd \(p\), its Hasse derivatives of orders \(1,\ldots,p^r-1\) at zero vanish, yet the endpoint boards have heights \(1\) and \(3^{p^r}\). No absolute, size-independent cutoff in jet order can read every such synchronized change. This is a finite analogy for why first detectable Frobenius orders and bounded-versus-unbounded observations deserve separate hypotheses. It is not a proof of the IAS perturbation theorem.

## 3. Equivariant descent: the tame average, the wild square, and the impossibility of a third independent swap

A cut replaces edge signs by \(s'_{uv}=\epsilon_u\epsilon_v s_{uv}\). On any spanning tree one can prescribe all directions by propagating the vertex signs, uniquely modulo a global sign. A cut class is an affine space over \(\mathbb F_2\) with \(n-1\) free vertex-sign bits; on the full tournament orientation space, there are \(2^{\binom{n-1}{2}}\) different classes. An oriented spanning tree normalized by this rule chooses one representative per class. This is a literal chart atlas, but not a recipe for reading a Hamilton count after forgetting the representative.

**Odd-order relabeling.** If an odd-order group \(G\) stabilizes a labeled cut class, the affine barycenter over \(\mathbb F_2\) of its orbit gives a fixed representative. The number of such representatives in that class is \(2^{o-1}\), with \(o\) vertex orbits: invariant differences of representatives are cuts, and averaging any vertex-sign vector representing such a cut gives an invariant one representing it. There are \(2^e\) fixed tournaments over all classes, with \(e\) the number of unordered-pair orbits, since an odd stabilizer cannot exchange the two endpoints. Hence there are exactly \(2^{e-o+1}\) stable labeled classes.

For the previously studied [Singer–Frobenius clock](../moore_chanpak_primitive_pell_20261207/README.md) on \(N=q^2+q+1\) projective labels, the action on difference steps is \(d\mapsto qd\) modulo sign. The number of fixed unordered nonzero steps is \(f=(\gcd(q-1,3)-1)/2\): the minus case contributes none because \(\gcd(q+1,N)=1\). Other step orbits have size three, so \(e=((N-1)/2+2f)/3\). For \(N=7,21,57\) the stable-class counts are **2, 16, 1024**, each with its unique fixed representative. Fixed representatives do not imply realizability at those path totals.

**Involution.** No involution can fix a tournament, since it reverses the arc on a swapped pair. If an involution fixes a vertex, it cannot even stabilize a cut class: normalize all arcs outward at that root, and uniqueness of the normalization would make it fix the representative. For a fixed-point-free involution \(g\) on \(2a\) labels, a stabilizing cut must satisfy \(\epsilon_v\epsilon_{g(v)}=-1\) on every pair. Those equations suffice to consistently propagate orientations along all size-two edge orbits, and impose no further restrictions on the matched edges themselves. There are \(2^{a-1}\) possible cuts and \(a^2\) unordered-pair orbits. For a given stabilized tournament its cut is unique, so division by \(2^{2a-1}\) gives exactly \(2^{a(a-1)}\) stabilized cut classes. The obstruction is visible in the signed permutation lift: its square is \(-I\), even though the projective permutation squares to the identity.

**Rank-three no-go.** The signed lifts of all relabelings stabilizing a cut class form a central \(\{\pm I\}\)-extension, because each cut is unique up to global sign. Suppose the stabilizer contained an elementary abelian rank-three group. Choose lifts \(U,V,W\) of three independent elements. Every lift of each nonzero element must square to \(-I\). Since any pair projects to a commuting pair and its product is again nonzero, the lifts must anticommute: commuting would give \((UV)^2=+I\). But the square of the product of three pairwise anticommuting lifts squaring to \(-I\) is \(+I\), contrary to independence. Thus **no cut class can retain three independent binary translation symmetries**, including the free 8-point translation group. Rank two is possible: on the quaternion basis \(1,i,j,k\), left multiplication by \(i,j\) commutes with right multiplication by \(i+j+k\). The latter is a skew matrix with all off-diagonal entries \(\pm1\), so defines a tournament. The two commuting projective involutions come from quaternion lifts. This puts the old \(Q_8\)/Klein-four example and the proposed eight-slot extrapolation on opposite sides of an exact obstruction; it is not Bott periodicity and does not ban arbitrary eight-bit encodings.

In these examples, **existence of local charts**, **compatibility after an overlap change**, and **existence of a canonical or invariant choice** are sharply different assertions. Their separation is what transfers from the IAS reading; no tournament argument here carries out geometric local uniformization.
