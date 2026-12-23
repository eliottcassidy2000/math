# 000199: Exact restriction spectrum of tournament cyclic-triangle parity

Cyclic traversal 11/223. Source [Ajtai–Linial optimal](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000199-ajtai-linial-optimal). Read abstract/introduction, teams and nations Boolean formula example, spectral sample lemma and first induction steps. Standalone finite Boolean restriction geometry, not a coin-flipping protocol, no attempt to extend its attack theorem.

## General quadratic restriction law
Let f be quadratic on F2^E with alternating polar A, and mark a variable subset S. Fix all outside variables T uniformly, leaving S free. If A[S,S] is nonzero, every restricted polynomial is nonconstant, because at least one quadratic coefficient survives. If A[S,S]=0, the restriction is affine with linear coefficient vector A[S,T]y+ell_S. Hence the probability of a constant restriction is either zero (incompatible ell_S) or 2^(-rank A[S,T]). In the compatible case write this probability p. Every nonconstant affine restriction is exactly balanced; so if beta=E(-1)^f, the constant-zero and constant-one probabilities are (p+beta)/2 and (p-beta)/2. This includes both rank and affine phase information. The cases with nonzero internal polar need not be balanced but have no constant restrictions.

## Named tournament parity
Take x the independent fair arc bits relative to the transitive board of K_n, n>=3, and f the parity of its cyclic-triangle count. In the archive's exact factorization A=B^TB for vertex-edge incidence B over F2, and beta=2^(-floor((n-1)/2)). Since the off-diagonal polar coefficient equals one precisely for incident edges, the free arc set S has a constant restriction with positive probability iff it is a matching.

For a matching of k edges, each row of the cross polar is the incidence of unqueried edges to its pair of endpoints. If at least one vertex is unmatched each row has a singleton column (edge from that pair to an unmatched vertex), so rank=k. If the matching is perfect, every unqueried edge between pair blocks contributes the sum of the corresponding two coordinate vectors. Those columns span the even-sum space of rank k-1. The affine compatibility condition in the perfect case holds: the linear coefficient of arc ij is j-i-1 modulo2, and summing it over the matching gives n(n-1)/2-k=2k(k-1) mod2 =0. Therefore
    p = 2^(-k) for 2k<n,
    p = 2^(1-k) for 2k=n,
    Prob(constant zero or one) = (p ± 2^(-floor((n-1)/2)))/2.
For any mark containing two incident arcs, both constant probabilities are zero. In particular with a maximum matching, every constant restriction is 0; all the bias is localized to that matching's hidden affine consistency event. This is an exact odd/even cutoff: on n=5 the two-pair matching gives 1/4 constant zero and no constant one; on n=6 the two-pair matching likewise gives 1/4 const zero, but completing it to three pairs keeps the same constant probability. The extra matched pair is not an extra independent affine condition.

Independent exhaustive finite replay: all 116 matching subsets through n=3..6, every outside assignment and every free completion until first value change, 1,385,994 table tests, all formulas exact.

## Archive roots and peer connection
- [Marked tournament triangle parity spectral support](https://github.com/eliottcassidy2000/math/blob/main/research/kaczynski-tournament-triangle-parity-spectral-cut-read-packing.md) supplies the precise B^TB and scalar beta identities; our restriction law recovers the hidden affine compatibility event, not merely the average.
- [Ten-label Hamming matching replacements](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ten_label_matching_hamming_20261018n.md) makes a named pair structure into a code. The perfect matching here loses exactly one independent parity condition and distinguishes odd vs even board size.
- [Petersen seam code](https://github.com/eliottcassidy2000/math/blob/main/research/m05-petersen-tournament-seam-code-and-seven-point-torsion-repair.md) has precise loss under common switches; the present marked matching spectrum distinguishes the edge-bank restriction from pooled sign averages.
- Hadamard's pinned triangle polar-rank tariff and Fermat's 199 read-once formula examples are complementary. Here every free subgraph containing incident arcs has a fixed nonzero leading coefficient, while matchings have only affine residual variation. Cauchy's paired-sign parity observation (188) also exhibits the single lost rank on a completely paired carrier.

Next 200.