# Even and odd tournament orders: central cuts and the arrangement behind the buckets

**Results.** The parity split has two different center geometries. An odd path has one central site; deleting it projects onto an even tiling after repairing one chord. An even path has two central sites; deleting either gives **an ordered pair of odd tilings with a shared exterior and independent central spokes**. This yields an exact Gram formula for paired count buckets and a tensor formula for their single-flip transitions. Blue parents have sharply different behavior in the two directions. Separately, the two- and three-slot counts of a tournament determine different parity information: three slots recover the order mod 4, which is exactly the phase governing global converse on the physical flip cube. None of these statements identifies a count bucket with an isomorphism class.

Use the repo's [line and slot conventions](../metagraph_slot_parity_matching_factor_20261202/README.md), [orbit-refined parity](../metagraph_orbit_refined_parity_20261208/README.md), [Walsh sheet forms](../metagraph_walsh_sheet_forms_20261208/README.md), [merged-bucket atlas](https://github.com/eliottcassidy2000/math/commit/64c294db27f19f4423c3e498fd483e39589ddca1), [Ferrers center mark](../square15_ferrers_singer_syndrome_20261209/README.md) and [fixed-count order switches](../chanpak_return_ring_order_intervals_20261209/README.md). The odd-cycle basis is [Grinberg–Stanley](https://arxiv.org/abs/2307.05569).

## 1. Name the operations; do not join the wrong graph

A path tiling is a tournament with a named Hamiltonian path \(0\to1\to\cdots\to n-1\), up to the canonical ordering by that path. Bits \(x_{ij}\) are on chords \(j-i\ge2\), with 0 meaning forward orientation. Write \(\phi\) for changing every free bit (the traditional complement **line**); \(\tau\) sends chord \((i,j)\) to \((n-1-j,n-1-i)\) and induces converse on the classes of tournaments. A line is blue when both endpoints are fixed by \(\tau\), otherwise black. A **physical flip** changes one edge, not \(\phi\). We distinguish order parity, the parity of a cube-bit vector, fixed/paired presentations under converse, and the always-odd ordinary Hamiltonian count \(H\).

In the full labelled physical flip cube the orientation sign \(\epsilon(T)=\prod_{i<j}(2A_{ij}-1)\) changes on every single flip. Under relabelling it is multiplied by the sign of the permutation (each unordered pair appears once, and reversing the order of that pair negates its factor). Tournament automorphisms preserve \(\epsilon\), hence are even. Quotienting physical flips by **even** relabellings gives the canonical bipartite double cover of the weighted ordinary class flip graph: each named class has one lift per sign, and every edge goes to the opposite sign, with the same number of flips to a given target class on each side. Use directed transition multiplicities for a fixed representative; loops within an ordinary class lift to cross-edges. This formula does not identify the physical flip cover with the repo's converse-folded \(\phi\)-line graph. Full converse changes \(\epsilon\) by \((-1)^{n(n-1)/2}\); the free-chord \(\phi\) changes free-bit parity by \((-1)^{(n-1)(n-2)/2}\).

### Within a parity track: grow by two without repairs

Delete the two endpoints of the named Hamiltonian path at order \(n+2\). The retained path at order \(n\) needs no bridge repair, and both the actual complement and the reflection descend unchanged. The shell has \(2n-1\) free chords: one fixed under reflection (joining the endpoints), and \(n-1\) reflected pairs. Every old complement line has exactly \(2^{2n-1}\) lifts. An old blue line has \(2^n\) blue lifts and \(2^{2n-1}-2^n\) black lifts; an old black line has only black lifts. In the standard folded ledger, the newly black lifts above a blue line group into \((2^{2n-1}-2^n)/2\) two-line bundles. This supplies the same exact recursion within the even sequence and within the odd sequence; crossing between the sequences is the step that requires the marked central comparison(s).

## 2. Odd order: one center, one repair, one projection

Let \(N=2r+1\), \(r\ge2\), with center \(c=r\). Deleting \(c\) produces the shorter posited Hamiltonian path iff the bridge \(e=(c-1,c+1)\) is forward. Call this the open face \(x_e=0\). The other bits lost are the \(2r-2\) free spokes at \(c\), paired by reflection. Outside \(c,e\) all remaining free chords are read unchanged. Thus the projection to order \(2r\) has uniform fibre \(2^{2r-2}\). It commutes with reflection. Over a fixed smaller tiling it has exactly \(2^{r-1}\) fixed lifts, and over a nonfixed one it has none.

The real full complement exchanges the two faces. To project a line, keep the open face and use the **patched complement** \(\psi=\phi\) followed by one physical flip of \(e\). This commutes with \(\tau\), preserves the open face and projects to the smaller \(\phi\). Each patched pair \((x,\psi x)\) is a square with two real complement lines and two \(e\)-flips: the four are \(x,\psi x,\phi x,\phi\psi x\). Each projected line has \(2^{2r-2}\) patched lifts. A smaller blue line has \(2^{r-1}\) blue patched lifts; a smaller black line has none. The local repair is necessary; silently deleting the center in both ends of the real complement line would make one supposed path invalid.

## 3. Even order: two centers, shared exterior, independent spokes

Let \(N=2r+2\), with adjacent centers \(a=r,\ b=r+1\). The two possible deletion bridges are \(e_L=(a-1,b)\) and \(e_R=(a,b+1)\). Reflection exchanges them. The open face for **both** deletions sets the two bits to zero. Delete \(a\) to get \(u\), delete \(b\) to get \(v\), in each case compressing the ordered path labels. Both children have size \(2r+1\), and the survivor becomes their center. They have exactly the same free exterior \(O\) (all comparisons outside their center); their two spoke words \(s,t\), each of length \(d=2r-2\), are independent.

Conversely any such pair \((u,v)=((O,s),(O,t))\) reconstructs the even parent uniquely: retain the exterior, attach each center with its own decoded spokes, set the old path arcs and the two bridges forward, and orient \(a\to b\). The two duplicate center-adjacent requirements are precisely the old path edges and the bridges, so there is no hidden compatibility condition. If desired, all remaining even tilings are recovered by carrying both bridge bits as a 4-state register, toggling the bridges to open before decoding. The patched complement (flip all except the two bridge bits) acts on both children by their full complements. Parent reflection acts as
\[
 (u,v)\longmapsto(\tau'v,\tau'u),
\]
where \(\tau'\) is odd-child reflection. In particular the even parent is fixed exactly when \(v=\tau'u\).

**Asymmetry of blue.** An odd fixed parent in §2 necessarily gives a fixed even child. But an even fixed parent need not give either odd child fixed. Its outside word must be fixed and its second spoke word is determined by reflecting the first. For each fixed outside word half-tiling counts give \(2^{2r-2}\) ways to choose the first spoke word, only \(2^{r-1}\) fixed. Thus a fraction exactly \(2^{-(r-1)}\) of fixed even parents in the open face have individually fixed odd children. The others are genuinely cross-paired **as path presentations**. They need not even have self-converse underlying tournaments: at \(N=6\), lexicographic free-bit mask 258 is fixed, but projects to size-five masks 1 and 32, distinct converse classes, each with \(H=3\). For an arbitrary, nonfixed even parent those two counts can differ: mask 1 has children of counts 1 and 3. And the vertical position is not a function on unmarked classes: at \(N=5\) masks 5 and 17 are isomorphic and both allow center deletion, but their center-deleted counts are 5 and 3. Keep the path mark precisely where the vertical move reads it.

## 4. Arrangement theorem: make a bucket a row, not a replacement for the board

Let \(B(O,s)\) be any child bucket, e.g. \(H\), the whole slot polynomial, or the class. For each exterior \(O\) let
\[
 k_O(\alpha)=\#\{s:B(O,s)=\alpha\}.
\]
The co-occurrence count of child bucket labels at the two ordered deletions of an even open parent is the integer **Gram matrix**
\[
 G_{\alpha\beta}=\sum_O k_O(\alpha)k_O(\beta).
\]
No randomness assumption was used; the reconstruction is a bijection. Thus \(G\) is symmetric PSD, and for any real bucket score \(f\), the normalized quadratic form is \(\mathbb E_O[(\mathbb E_s f(B(O,s)))^2]\). If \(B\) is converse-invariant, the fixed-parent contribution is **diagonal**, since \(v=\tau'u\), and its explicit diagonal read is \(\sum_{O=\tau'O} k_O(\alpha)\). The full arrangement is not determined by the marginals \(\sum_O k_O\).

The same coordinates give a complete transition ledger for the **single flips staying inside the open face**. Define \(L_O(\alpha,\beta)\) as the number of directed single-spoke flips within exterior \(O\) taking bucket \(\alpha\) to \(\beta\). For adjacent exteriors \(O,O'\) define \(X_{O,O'}(\alpha,\beta)=\#\{s:B(O,s)=\alpha,\ B(O',s)=\beta\}\): the spoke assignment is held fixed on this flip. On ordered bucket pairs the transition matrix (counts of directed incidences) is exactly
\[
 \sum_O [L_O\otimes \operatorname{diag}(k_O)+\operatorname{diag}(k_O)\otimes L_O]
 +\sum_{O\to O'}X_{O,O'}\otimes X_{O,O'} .
\]
The second sum uses directed single-bit flips of the common exterior. A center-spoke flip updates one child and holds the other; an exterior flip updates both. The two bridge flips go to other sheets of the 4-state register, so are deliberately excluded here. This is a weighted bucket quotient, not a claim that the buckets are equitable for visits by an individual tourney.

At \(N=6\) with \(H\) buckets \(1,3,5,9,11,13,15\), the exact \(G\) has determinant **75,264**, so this is a full-rank seven-label arrangement, not a single product of marginal counts. \(G_{13,15}=G_{15,13}=12\), while the blue restriction has no off-diagonal entries. The replay checks the Gram formula and the entire conditional transition tensor against raw flips on this face.

Even complete *individual* counts still do not determine local transitions. At **odd 5**, two strongly connected classes with the same score multiset, trivial automorphism group, and identical slot polynomial have \(H=9,R_2=84,R_3=411\), but have respectively zero and two flips to \(H=3\). At **even 6**, a matching pair with \(H=17,Q=224,R_3=1449\) has respectively one and zero flips to \(H=1\). At **odd 7**, a matching pair with \(H=27,Q=564,R_3=5001\) has respectively one and zero flips to \(H=73\). The pairs are not converse copies. Since the degree is \(n\), the leading coefficient is 1, and the other supporting exponents have the same parity as \(n\), those three evaluations determine their full slot polynomials at these orders. These exact witnesses locate the needed information in the **arrangement**, not in a more precise value of the same one-vertex count.

## 5. The arithmetic residue that can see order parity

For any nonempty tournament let \(R_j\) be the ordered \(j\)-slot path-cover count as in the return-ring note, with empty slots allowed. Slot-coloring the odd-cycle packs gives
\[
 R_j=\sum_{\mathcal P}2^{|\mathcal P|}j^{n-\sum_{C\in\mathcal P}(|C|-1)}.
\]
Every exponent has parity \(n\); the empty pack furnishes the degree-\(n\) monic term. In strong odd order \(n\), the lowest possible exponent 1 is realized by Camion's Hamilton cycle, and its coefficient is exactly twice the number of directed Hamilton cycles. In strong even order \(n\ge4\), the lowest exponent is 2 (use the \(n-1\) cycle from [Moon's pancyclicity theorem](https://doi.org/10.4153/CMB-1966-038-7)); its coefficient is twice the number of \((n-1)\)-cycles plus four times the number of spanning packs of two odd cycles. This is a separate even/odd difference alongside the geometric center split.

Because \(2\equiv-1\bmod3\), \(R_2\equiv(-1)^nH\bmod3\). The recent 24/25 packet example shows \(H,R_2\) can agree **exactly** across parities. But the empty term and the weight of every other pack give
\[
 R_3\equiv 3^n H\pmod{16}.
\]
Indeed equal-parity powers of 3 agree modulo 8, and every nonempty pack carries an additional factor of 2. Since \(H\) is odd, division by \(H\bmod16\) gives one of \(1,3,9,11\), in order for \(n=0,1,2,3\bmod4\). This recovers not just the even/odd label but the phase of both complements in §1. More precisely, modulo 32 two-or-more-cycle packs disappear from the **difference** \(R_3-3^nH\); singleton packs contribute 16 exactly for lengths \(3\bmod4\). Hence \(R_3/H\equiv 3^{n+4C}\pmod{32}\), where \(C\) is the parity of the number of individual cycles of length \(3\bmod4\). With that one extra marked bucket this recovers \(n\bmod8\). The arithmetic and the path-center geometry are different observations with consistent order phases.

Run [replay.cjs](replay.cjs) for the finite contact witnesses and transition ledger. The center reconstruction, reflection, tensor formulas and modular identities are all-order proofs, not census extrapolations.
