# BSD joint volume as tournament structure: exact color decomposition, replication, and marked fifth vertex

## Source and scope

The [December 19 proposed BSD rank proof, pp. 509–515](https://www.alphaxiv.org/abs/2612.birch-and-swinnerton-dyer-rank-conjecture.pdf) has a literal graph construction. Definitions 8.9–8.14 assign restriction factors to vertices and directional profiles to edges, with reversal conjugating their mixed degree. Effective widths subtract incoming profile masses. Theorem 8.21(iii) in the zero-background positive cone expresses centered volume by a squarefree coefficient of det(I+diag(u)D)^r for quaternionic Hermitian D, r the analytic rank. The paper's later Theorem 15.1 additionally requires arithmetic return/comparison hypotheses and a positive Gram margin to extract rational points. We read those sections, not audited the entire manuscript. Below the algebraic statements are unconditional; identifying them with arithmetic volumes is conditional on the manuscript's theorem.

## 1. The exact vertex-color dictionary and replication

For integer r≥1 and positive semidefinite Hermitian D, put
V_r(S)=[prod_(i in S)u_i]det(I+diag(u)D_S)^r.
The determinant uses the Moore determinant for quaternionic matrices, via diagonal congruence. Its principal-minor expansion is sum_(B⊆S)det(D_B) prod_(i in B)u_i. In the quaternionic case expand det(diag(1/u)+D_S) in the diagonal by the Schur complement, then multiply by prod u. Hence
V_r(S)=sum_(f:S→[r]) prod_(a=1)^r det(D_(f^-1(a)))
      =sum_(partitions π of S) (r)_(|π|) prod_(B in π)det(D_B).
Here (r)_k is the falling factorial; empty minors are one. This is vertex partition into determinant blocks, not arbitrary edge coloring.

Since the one-block coefficient is r, subtract all other partitions and divide by r to recover det(D_S) recursively from the joint volumes on its subsets. For PSD Gram matrices V_r>0 iff the vectors split into r independent groups; positivity of one volume need not prove full independence.

An exact finite repair relates to, but is different from, the manuscript's block blowup (8.6). Repeat each vector r times, giving Gram D⊗J_r. Any nonzero term must assign the r copies of each vector to distinct colors. Every color then contains all original vectors once, whence
V_r(D⊗J_r)=(r!)^|S| det(D)^r.
Thus one replicated volume detects dependence exactly even if the unreplicated volume is positive. This does not construct the arithmetic sections.

## 2. Skew tournament volume and the tetrahedral threshold

For tournament sign matrix S=A−A^t take D=I+i t S over C. It is PD for |t|<1/(n−1) by the row-sum bound. The two-site volume is r²−r t²; three-site volume r³−3r²t². Every tournament agrees at both orders. On four vertices:
det(D)=1−6t²+Pf(S)²t⁴,
V_r(K4)=r⁴−6r³t²+r[3(r−1)+Pf(S)²]t⁴.
Indeed the only t⁴ contributions in the color decomposition come from the three two-pair partitions and the full four-block.

The 64 labeled tournaments on four vertices split by Hamiltonian paths and Pfaffian square as follows (enumerated six signs and 24 permutations):
| Class | H | Pf² | Labeled count |
|---|---:|---:|---:|
| transitive |1|1|24|
| directed triangle with source |3|9|8|
| directed triangle with sink |3|9|8|
| strong |5|1|24|
The 16/48 split of the old Pfaffian atlas is thus the exact four-site volume distinction, of size 8r t⁴, while all pairs and triples agree. Pure imaginary coupling does not distinguish H=1 from H=5.

## 3. One marked fifth vertex recovers every named arc from triple volumes

Adjoin vertex 0 with D_0j=w_j=ε exp(iθ_j), D_j0=conj(w_j), and keep D_ij=i t S_ij on original vertices. Diagonals one. Pick all θ_j distinct in (0,π), ε,t positive and sufficiently small for positive definiteness. Rational phases are possible using the rational circle parameterization. On {0,i,j} the color decomposition gives
V_r = r³−r²(2ε²+t²)+2r Re(w_i (i t S_ij) conj(w_j)).
The last real part is −ε²t S_ij sin(θ_i−θ_j), never zero. Thus its sign exactly recovers the arc after subtraction of the known constant. One marked fifth vertex separates all 64 labeled four-vertex tilings, including the converse pair. Generalizes to every n. Without the marker, conjugation/converse preserves all principal determinants.

## 4. Toward the arithmetic construction

The proof separates scalar energy (8.2), joint cut volume (8.5), and arithmetic return/extraction (15.1). Replication repairs volume-versus-rank ambiguity, and phase-marking repairs the invisible orientation in pairwise norms. Neither replaces arithmetic core cuts, interpolation, positive primitive realizations, or comparison of reductions. This specifies what relational information a discrete gluing model should keep.

Corollary 16.1 claims a triangular weighted prime-power formula with quadratic coefficient r/2 and bounded remainder after its explicit linear term. This meets our integrated RH prime-area/dilation-filter work, but the elliptic trace measure is signed and different from the ordinary prime measure. No universal RH inequality follows.

## Archive paths used
- [Collatz first-drop partition matroids](https://github.com/eliottcassidy2000/math/commit/681f819623e1e44178c7d0fc4c229e1fe66451c1): independent groups rather than one total.
- [Odd/even tournament Pfaffian atlas](https://github.com/eliottcassidy2000/math/commit/db01969c8ef7eda376f1e765aeb98c9dcd244c65): tetrahedral sign defect.
- [Same-Gram Pasch trade](https://github.com/eliottcassidy2000/math/blob/ba7518d266b3fd5511750d8630625d4e088dd922/research/hypergraph-pasch-trade-pairwise-gram-frobenius-marked-cokernel.md): marked higher interaction survives invisible pair marginals.
- [Rank-two Berggren Mordell model](https://github.com/eliottcassidy2000/math/blob/ba7518d266b3fd5511750d8630625d4e088dd922/01-canon/theorems/THM-3620-berggren-fixed-107-mordell-rank-two-and-local-collision.md): test local overlap, rank and explicit extraction separately.
