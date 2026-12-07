# 14, 42, and the refinement obstruction to signed Chan–Pak growth

**Scope.** This is a continuation of [the signed 3/11 construction](../chanpak_signed_doubling_3_11_20261207/README.md). It supplies an exact obstruction to transferring Conway refinement, and a finite sharp escape-and-return result at 467. Chan–Pak's all-height assertion is still open; the point is to identify a real induction move and the obstruction it must pay for. The literal assertion “every odd parent has both children” is false at 3 and 11 because 7 and 21 are forbidden outputs. The four orphaned targets \(13,15,41,43\) still have ordinary witnesses.

## 1. What Conway's proof actually refines

I read the [repository](https://github.com/gaearon/conway-refinement/tree/860ddaf65f944ef5ec1ee8d4fb20a3d05457b217) at its pinned main head **860ddaf6**, its [proof guide](https://gaearon.github.io/conway-refinement/), the Challenge/Solution interface, and the core refinement, Hahn primality, and germ files. I did not independently rebuild Lean. The [provenance note](https://github.com/gaearon/conway-refinement/blob/main/PALOMAR-PROVENANCE.md) reports comparator agreement and reliance only on the standard three Lean axioms, and distinguishes kernel verification from specialist review of the identification. The earlier [L'Innocente–Mantova paper](https://pubblicazioni.unicam.it/bitstream/11581/481005/1/LM2024.pdf) states what was conjectured.

There are two different jobs. The first-principles statement uses numeric well-founded games with quotient equality, and recognizes omnific integers by Conway's cut \(x=\{x-1\mid x+1\}\); the theorem includes zero and nonzero elements. The proof transports this cut-defined subring to a signed bounded-support Hahn-series integer part, with real negative-exponent coefficients in the series parameter and integer constant term. Its algebraic hinge is **primality**: \(a\mid bc\) in the ring must split as \(a=a_1a_2\) with \(a_1\mid b\), \(a_2\mid c\) in the same ring. The four-factor equivalence is proved explicitly in the divisibility module. The hard work is that the factors remain inside the object: translated truncations and the ideal of supports bounded strictly away from 0 give a germ algebra and polynomial presentation; the GCD result on the Archimedean strata is passed through regrouping and completeness at limit strata. The declared induction rank in the general primality proof is the ordinal order type of the support's Archimedean classes. This is not a finite prime-factorization proof in disguise.

The \(\pm1\) in Conway's cut specifies two order bounds and a **simplicity** condition, not an arithmetic averaging operation. The \(\pm1\) in Chan–Pak is an exact gain on an integer path count. The appropriate transfer is the proof obligation “show that the factors or moves remain in the constrained object,” not a substitution of one \(\pm1\) for the other.

## 2. The same 315 forces both missing cells

Let \(S=\{H(T)\}\) be the positive odd tournament path counts. Ordered join multiplies \(H\), so \(S\) is a cancellative commutative multiplicative monoid. Its internal divisibility is \(a\preceq_S b\) iff \(b/a\in S\), not ordinary divisibility. The six sides in
\[
 315=3\cdot105=5\cdot63=9\cdot35
\]
all have actual witnesses. Comparing the first and second products forces the unique refinement grid
\[
 \begin{pmatrix}1&3\\5&21\end{pmatrix};
\]
comparing the second and third forces
\[
 \begin{pmatrix}1&5\\9&7\end{pmatrix}.
\]
Rows and columns are multiplied. In each case the upper-left cell must be 1 since the indicated first factors are coprime; all other cells are forced by cancellation. Thus 3 and 5 are atoms but **not prime in \(S\)**. For instance 5 divides \(9\cdot35\) internally since the quotient is 63, but cannot divide 9 or 35 internally. This is a failure of the exact pre-Schreier step that makes the Conway proof work, even if Chan–Pak is true.

**315 is the least common product with a nonrefinable comparison.** For \(ab=cd\), write \(g=\gcd(a,c)\), \(A=a/g\), \(C=c/g\), so \(b=Ct,d=At\). All ordinary integer refinements are
\[
 (g/s,\ As,\ Cs,\ t/s),\qquad s\mid\gcd(g,t).
\]
At products at most 315, comparisons with \((1,N)\) are trivial; every other factor is at most 105. The included 51 small witnesses certify every odd value through 105 except 7 and 21, excluded by the [all-order gap proof](../chanpak_cech_perfect_seams_20261122/GAP-BOUNDARIES.md), so this is a complete finite comparison and uses no spectrum hypothesis. The exact tests find precisely the two failures above through 315. By contrast the two outer factorizations \(3\cdot105\) and \(9\cdot35\) refine as \(\bigl(\begin{smallmatrix}3&1\\3&35\end{smallmatrix}\bigr)\).

At the level of **actual ordered joins of tournament components**, a different refinement works: the strongly connected components form a unique ordered word. Two cuts of that very word have a common subdivision at the union of their cut points. No replacement of an SCC by a different tournament with the same path count is supplied by that fact. Conway succeeds on the quotient that interests him; the path-count quotient here has lost exactly the information needed to make the analogous transfer.

## 3. Recovering the 14 / 42 and 3 / 10 / 4 / 11 threads

- The [June Lonely Runner CRT note](../../../07-reflections/lrc-n14-metagraph-crt-proof-s524.md) actually contains \(\{3,10\}\) and \(\{4,11\}\) as adjacent residue pairs in the \(14=2\cdot7\) clock. It explicitly did not prove the common safe time. The [November Chan–Pak boundary note](../chanpak_cech_perfect_seams_20261122/GAP-BOUNDARIES.md) later used a shifted count chart. Put its two readings on the same **additive** grid:
\[
 \begin{pmatrix}3&10\\4&11\end{pmatrix},
 \qquad \text{row sums }13,15,\quad \text{column sums }7,21 .
\]
Thus the two columns are missing tournament counts but the two rows are the attainable arithmetic children \(2\cdot7\pm1\). This is not an implication of realizability under transposition. Doubling this exact grid gives columns \(14,42\). Its determinant is \(-7\), retaining the residue stride.
- More generally for odd \(p,k\) the unique grid with column sums \(p,kp\) and a \(+1\) difference down each column has row sums \((k+1)p/2\pm1\). Its parent is \((k+1)p/4\), odd integral exactly for \(k\equiv3\bmod8\). Thus **3 and 11** give valid odd parents \(p,3p\), while **7 cannot** in this symmetric grid: it centers at the even parent \(2p\). To restore an odd parent to that sevenfold grid one must change its total column sum by at least 4. Separately, for fixed odd parent \(h\), the difference between taking the \(\pm1\) child before and after scaling by an odd \(k\) is exactly \(\pm(k-1)\), i.e. magnitude 6 at sevenfold. This is a quantitative carry, not a free interchange of moves. Changing the source by two moves its sevenfold rail by fourteen.
- The user's earlier [14+14+42 = 70 history at the restored Fano point](../micro_macro_descent_atlas_20261205/FANO-42-COLLATZ-AND-AFFINE-MOORE-SPECTRUM.md) is a different precise decomposition under \(\operatorname{PSL}_2(7)\): two equianharmonic orbits and one harmonic orbit. Its 42 is also a live matching size \(49-7\) in the separately conditional [projective Moore owner-strip model](../micro_macro_descent_atlas_20261205/FORTY-TWO-385-OWNER-STRIPS-AND-HISTORY.md). Those marks explain what a count loses, not why every required cut gain is attainable. In the aliquot branch \(\sigma(20)=7\cdot6=42\), as in the [affine/projective 400 study](../micro_macro_descent_atlas_20261205/ALIQUOT-20-PROJECTIVE-400-AND-FERMAT-32.md); it is a literal divisor product, not either of those graph counts.
- Other retained \(+1/-1\) roles are the [triangular \(T_{20}=2T_{14}\) consecutive-leg construction](https://github.com/eliottcassidy2000/math/commit/41a4049c0b8d42c7bab83b5fda30bda8ed8fe844), the [Collatz return-as-divisibility reading](https://github.com/eliottcassidy2000/math/commit/f115523639b0661ff1139de29e0ce96eb9a0d203), and the [old seven-site Hamiltonian closure bit](https://github.com/eliottcassidy2000/math/tree/8e8e84c004a68133d663feadb43ffeece856829e/05-knowledge/results/seven_vertex_tiling_gaps_paley_flags_20261130). They respectively preserve a consecutive metric pair, a signed affine branch, and an actual edge. None provides an omnific simplicity selector for tournament displays.

## 4. A valid replacement for a refinement argument: the cut-poset charge

Fix a tournament \(T\) with \(h=H(T)\). An apex beats exactly the vertices in an out-set \(A\). Let \(W_{ij}\) sum \(H(T-V(P))\) over all simple directed paths \(P\) in the core from \(i\) to \(j\) using an even number of vertices. Set
\[
 G_T(A)=\sum_{i\in A,\ j\notin A}W_{ij},\qquad H(T+\text{apex})=h+2G_T(A).
\]
This follows from the [odd-cycle partition formula](https://arxiv.org/abs/2307.05569): each added odd cycle is an apex plus one such even old path, and can be completed by arbitrary old disjoint odd-cycle packings. Both signed children are now the neighboring integer capacities \((h-1)/2,(h+1)/2\), not a factorization of their counts.

For two cuts, the set grid formed from \(A\setminus B,B\setminus A,A\cap B,V\setminus(A\cup B)\) is a **real** Boolean-lattice refinement. Its numerical correction is exact:
\[
G_T(A)+G_T(B)-G_T(A\cap B)-G_T(A\cup B)
 = W(A\setminus B,B\setminus A)+W(B\setminus A,A\setminus B).
\]
Each cross pair contributes at least one through the unique tournament arrow (the two-vertex even path), so this correction is at least \(|A\setminus B|\,|B\setminus A|\). Thus every incomparable pair has a genuinely positive correction: the height gain is submodular but not a valuation that would be preserved by an unmarked refinement. This fits the [old port-word refinement](../port_word_refinement_20261019.md) and [poset future-state theorem](../session88_symmetry_certificates_20261028/archive/poset_future_state_theorem.md): named data and overlap terms survive where scalar rank does not. A local monotone staircase through the two neighboring capacities would suffice; submodularity itself does not give the required unit steps.

## 5. An exact 3-flip handoff at the 467 parent

The prior session gave separate presentations of 467 with signed children. Here the whole smallest-order case is classified. Normalizing a known Hamiltonian path lets us enumerate the \(2^{21}\) 8-vertex spine fillings. No parent occurs on 7 vertices (hence none on fewer by adding source vertices). The 467 fiber has **15,878** spine presentations, in **34** isomorphism classes. All automorphism groups here are trivial: they act freely on the Hamiltonian paths, so their order divides both 467 and \(8!\). Testing every apex cut gives:

| 467 class type at order 8 | Count |
|---|---:|
| neither signed child | 26 |
| 933 only | 2 |
| 935 only | 6 |
| both | 0 |

The two minus classes form one converse pair and the six plus classes three converse pairs. This is an exact \(1:3\) in the converse-merged fiber, not an assumed universal ratio. No sequence of neutral flips at height 467 joins the minus and plus components. Even padding a minimal board with one universal source or sink does not make both children available on one board. Since 467 is prime, every nonstrong 9-vertex realization of 467 consists of a strong 8-vertex realization plus just such a singleton: strong components multiply, only count 1 could pad, and no nonsingleton strong component has count 1.

Nevertheless one can physically leave the level and return with the sign changed. Start at the 8-vertex tournament with row masks
\[
(202,116,9,18,37,77,156,62).
\]
Adding an apex with out-mask 127 gives 933. Instead flip \(\{2,4\},\{2,5\},\{1,5\}\), in that order on the old core, reading
\[
467\ \xrightarrow{+2}\ 469\ \xrightarrow{-8}\ 461\ \xrightarrow{+6}\ 467 .
\]
The final row masks \((202,84,57,18,33,75,156,62)\) now take out-mask 16 to 935. Exhaustive reachability over the isomorphism classes in each height band \(|H-467|\le 0,2,4,6\) reaches respectively 4, 6, 6, and at least 11 classes starting in the two minus classes, and first reaches a plus class at radius **6**. Thus 6 is an exact minimal repair excursion at order 8, even for an arbitrarily long sequence of single arc reversals. Three flips are also shortest across all excursions: a separate exact test of all one- and two-edge differences modulo relabeling finds none, while the displayed route takes three. This is a true commutation failure of “hold the parent fixed” versus “recover the parent after a marked repair.” It gives a testable next question: find a reproducible return map from one signed port class to the other for general \(h\), and bound the auxiliary height and cut data used. It does not yet give such a map uniformly.

**Replay.** Run `python replay.py` for the 51 small witnesses, minimal 315 arithmetic test, margin grid, and direct subset-DP check of the named 467 detour. Compile `c++ -O3 -std=c++17 census.cpp -o census && ./census` for the full smallest-board classification, converse and neutral graphs, one-vertex padding, and exact minimal-radius search. Finite computations are not used to infer an all-height theorem.
