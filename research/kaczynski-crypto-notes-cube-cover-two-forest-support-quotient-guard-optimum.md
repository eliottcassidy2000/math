# From the essential cube cover notes to two-forest support and optimal quotient-guard exponents

2026-12-23. First source-depth reading of the public Anthropic crypto-notes mathematical tranche. The source results are distinguished from the two derived consequences below. No attack development or cryptographic implementation work is involved.

## Sources read

- [000217 hypercube slicing lower bound](https://github.com/anthropics/crypto-notes/tree/main/notes/000217-hypercube-slicing-lower-bound): full mathematical text in intro, idea, proof, parity and logarithm sections. The argument weights cube vertices by a product of random powers of hyperplane distances. Parseval bounds squared relative influence by four times degree; even multiplicity crossings hidden by the product are detected by dividing one factor, and the small-spread exceptions are injectively matched to high-influence quotients using Cauchy–Schwarz/midpoint convexity. This gives the stated nearly linear slicing lower bound and depth-two parity wire bound. Last section shows the logarithm is inherent for their two particular guard constraints.
- [000218 cube essential cover size](https://github.com/anthropics/crypto-notes/tree/main/notes/000218-cube-essential-cover-size): complete mathematical sections intro, grow and two. Uses an essential cover's missing face to grow a crowded set and proves minimum ceil(n/2)+1.
- [000214 list 1-2-3 conjecture](https://github.com/anthropics/crypto-notes/tree/main/notes/000214-list-1-2-3-conjecture): read introduction, forms/counting theorem, twice, uses, main proof route. Uses determinant/permanent splitting and a protected row to survive coefficient cancellation with two spare values per condition minus one. Characteristic zero is essential. Bibliographic and ancillary code/Lean audit not yet completed; no independent replay of their formal proofs claimed.

## 1. Every essential cube cover has a two-forest support representation

Let m hyperplanes be an essential cover of the Boolean n-cube over characteristic zero. For each variable take its support, the nonempty set of the m equations whose coefficient of that variable is nonzero. Regard these n distinct variable labels as hyperedges on the m equation vertices.

**Stronger than the size bound:** for every nonempty set R of equations, the number of variable supports wholly contained in R is at most 2|R|−2. Thus no variable is private to a single equation; the full support hypergraph is (2,2)-sparse with respect to contained hyperedges. The variable labels can be partitioned into two forests after choosing two equation endpoints from each support. At the exact even minimum n=2m−2 these forests are both spanning trees. At n=2m−3 they are one spanning tree and one spanning forest with two components.

Proof of the inequality: start from the complement J of R. Since the cover is essential, a cube vertex misses every equation of J whenever J is proper. Freeze all variables in N(J) at that vertex, where N denotes the union of variable supports of the chosen equations. The remaining equations cover the remaining face. The source's crowded-set lemma produces a nonempty subset K of remaining equations involving at most 2|K|−2 NEW variables. Enlarge J by K and repeat, always choosing a fresh missing vertex for the enlarged proper set. Eventually all equations are included. If the process takes r>=1 stages, then
  n−|N(J_initial)| <= 2|R|−2r <=2|R|−2.
The left side counts precisely the variables wholly supported in R. This is the source's growth mechanism started at an ARBITRARY set rather than just one largest crowded set. It gives a whole support inequality, not just a global count.

Forest representation: pad with 2m−2−n dummy hyperedges having all m vertices as support. The resulting hypergraph has exactly 2m−2 edges and the same proper-set sparsity. We show by induction that each hyperedge can be reduced to an ordinary pair of distinct vertices, with the resulting multigraph splitting into two spanning trees.

If a proper vertex set S of size between 2 and m−1 is tight (contains exactly 2|S|−2 hyperedges), recurse inside it and on the contraction of S. The contracted hypergraph inherits sparsity: for a set containing the contracted vertex, subtract the 2|S|−2 internal edges from the corresponding original bound; otherwise the old bound applies unchanged. Lift each selected pair incident to the contracted vertex to any vertex in its original support within S. Combining the outside tree with the inside tree of its same color gives a tree spanning the original vertices.

If no proper nontrivial tight set exists and a hyperedge has more than two vertices, replace it arbitrarily by two of its members. The only proper-set counts that increase are those that contain that pair but not the former support; they had integer slack at least one, so sparsity persists. Repeat or use the tight-set contraction. The recursion terminates at ordinary loopless multigraphs satisfying e(R)<=2(|R|−1). Nash-Williams' forest-decomposition theorem gives two forests, which must both be spanning trees because total size is 2m−2. (Primary reference: C. St. J. A. Nash-Williams, [Decomposition of Finite Graphs Into Forests](https://doi.org/10.1112/jlms/s1-39.1.12), 1964.) Remove the dummy edges to recover the promised two-forest representation, including the odd-minimum one-edge deficit.

### Weighted grids and grouped conditions

For arbitrary finite coordinate lists let c_i be the spare-value count (list size minus one); allow each equation j a finite forbidden-value set of size t_j. Suppose the grouped cover is essential and uses every variable with c_i>0. The general counting criterion (214, Corollary forms(a)) says that no satisfying assignment can exist only if some nonempty K has c(N(K))<=t(K)+|K|−2. The same arbitrary-complement growth proves, for every nonempty equation subset R,
  sum_(variables supported wholly in R) c_i <= sum_(j∈R) t_j + |R| −2.
In the one forbidden value case this is again two-forest sparsity, now on c_i copies of variable labels. It records where spare capacity can really lie, not merely total capacity.

Near equality also explains why a proper crowded set cannot occur at a minimum-size even/odd cube cover: continuing it adds at least two more units of global deficiency. More generally each growth stage consumes two deficiency units. No coefficient classification or efficient search for an uncovered cube vertex follows just from this support theorem.

## 2. Exact optimal degree for the quotient-guard experiment

The 217 note requires a distribution nu on nonnegative exponent vectors k=(k_1,...,k_m), with
  p=Pr(all k_g>0)>=1−eps,
  nu(k)<=r nu(k−e_g) for every all-positive k and g,
where r>1 (their r=2, eps=1/64). They prove that the expected degree conditioned on positivity is Omega(m log m). The exact minimum conditional expected degree, allowing arbitrary dependence and finite support, is the following simple closed expression.

Set alpha=eps/[m(1−eps)]. Let J be the smallest positive integer for which alpha sum_{j=1}^J r^j >=1. Put
  f_j=alpha r^j for 1<=j<J,
  f_J=1−alpha sum_{j=1}^{J−1} r^j,
  f_j=0 above J.
Then the minimum conditional mean of sum_g k_g is exactly m sum_j j f_j.

Lower bound: let z_g be the probability of the face whose only zero is g. These faces are disjoint, so sum z_g<=eps (or more sharply <=1−p). By iterating the shift inequality along coordinate g, Pr(all-positive AND k_g=j)<=r^j z_g. Averaging all m conditional marginals gives a probability distribution q_j with
  q_j<=r^j*(1−p)/(mp)<=alpha r^j.
Its minimum mean is obtained by filling each cap from the smallest j upward, exactly f, by elementary transfer of mass from any later occupied position to an earlier unsaturated position.

Attainment: on all-positive vectors put mass (1−eps) product_g f_(k_g). On the face with only zero at g put mass (1−eps)alpha product_(h≠g) f_(k_h), and assign zero to vectors with multiple zeros. These faces have total mass eps. The ratio constraints hold because f_j<=r f_(j−1) for j>=2 and f_1<=r alpha. The conditional law on positivity is the desired product, while the unconditional law deliberately excludes double-zero faces. The exact optimum is thus achieved by a dependent reservoir distribution even though the conditional positive coordinates are independent.

For r=2, J=ceil(log2(1/alpha+2))−1 and the conditional mean is
  m [ J−2 alpha(2^J−J−1) ].
In particular it is m log2(m/eps)+O(m) for fixed eps, with exact leading coefficient 1. This rules out removing the logarithm through a better correlated choice of exponent distribution under these SAME one-step closure constraints; changing the proof mechanism, e.g. requiring only a chosen local quotient, is a different question. It also gives a compact exact optimizer rather than an order-only lower bound. The independent truncated geometric law of the note is not being claimed incorrect; our objective is the conditioned degree under their specified two constraints.

## Source-to-archive joins

- Two-forest support is a direct tournament dictionary: the prior n-vertex/n−1-edge abstract Pythagorean legs become two spanning trees in the tight even shell and a one-edge forest defect in the odd shell. It also echoes the actual Petersen marked-tree and nine-clock pairing comparisons.
- The permanent cancellation cost of one extra copy and the protected row is the same formal problem as the earlier K4 mixed direction missed by two lattice reductions; it gives an explicit list-support count, not a mere numerical coincidence.
- The quotient product P hides an even sign-crossing exactly like the Rule90/tournament XOR endpoint shadow. Division retains a named crossing. Its exact guard optimizer connects the prior MRB shared-guard mixture (conditional law and exceptional atom must be separated) and the adaptive bit-budget work. This is a subproblem about choosing the comparison frame, not a proof of RH or absolute shtuka.

Next source tranche: modulo orientations and cubic bisection (215–216), then the partition-rank note (211) for arithmetic tensor geometry and the mathematical undecidability/automorphism-tower related notes (142,181,191). Coverage ledger is by source section, not a claim that the entire 223-note corpus has been read.
