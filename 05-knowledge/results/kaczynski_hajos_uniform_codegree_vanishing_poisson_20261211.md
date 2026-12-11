# Hamilton-mate codegrees vanish uniformly with the active port count

2026-12-11. [Hadamard's nonsingleton Hall bound](hadamard_hajos_nonsingleton_hall_codegree_20261211.md) asks how much two matching types can overlap in Hamilton mates. First use [common-port contraction](kaczynski_hajos_common_port_contraction_overlap_20261211.md); let s be the number of remaining edges per type, so the residual matchings A,B have no shared edges. For a uniformly chosen Hamilton mate Q of A, the following statements are uniform over B:

* The conditional probability that Q is also a mate of B is at most 5/8 at every s≥2 and is at most (4+o(1))/log s as s→∞. Thus active types with increasingly different edges have asymptotically negligible normalized codegree, regardless of the total number of common ports before contraction.
* More structurally, for any fixed J, the counts of alternating cycles of B∪Q of half-lengths 1,...,J converge jointly to independent Poisson variables with means 1/(2j). A doubled shared edge counts as a cycle of half-length one.

The 5/8 upper bound is not asserted sharp; the conjectural universal upper bound 1/2 remains distinct. This is a result about fixed types and their matching partners, not a general Hajós decomposition.

## Forced matching edges and the first uniform improvement

Write d_s=2^(s−1)(s−1)! for the number of Hamilton mates. A specified set of k<s disjoint edges of Q has probability zero if it closes a private alternating cycle with A; otherwise it has probability d_(s−k)/d_s, by contracting the paths along A. In particular for k=1,2 the respective upper values are 1/[2(s−1)] and 1/[4(s−1)(s−2)]. Since A,B share no edges, all s single-edge events for edges of B have the displayed nonzero probability. The first two inclusion-exclusion terms imply

    Pr(Q contains some B-edge)
      ≥ s/[2(s−1)] − s/[8(s−2)]
      = 3/8 + (s−3)/[4(s−1)(s−2)]        (s≥3).

Any such Q fails the B Hamilton test. At s=2 the exact shared-mate fraction is 1/2. Before common-edge contraction this improves the two-type union lower bound to 11d_r/8 at every total count r.

## Small cycles reduce to a uniform sparse selection

A half-length j cycle on a prescribed j-subset of B edges has d_j possible internal Q matchings, with d_1=1. Use any ordered collection of cycle lengths j_1,...,j_t with total k<s. Distinct cycles must use disjoint B subsets. Among a uniformly selected k-subset of B edges, the chance that its vertices contain both endpoints of some A edge is at most k(k−1)/(s−1): each A edge joins endpoints from two distinct B edges. If no A edge is entirely internal, the forced Q edges cannot close a cycle with A, independently of all the chosen internal matching patterns. Thus the ordered factorial count has expectation between 1−k(k−1)/(s−1) times and one times

    (s)_k / product(j_i!) · product(d_(j_i)) · d_(s−k)/d_s
      = [s/(s−k)] · product(1/(2j_i)).

The same calculation covers repeated cycle lengths by counting ordered distinct cycles, i.e. falling factorial moments. For fixed k the two bounds converge uniformly to the same product. The uniqueness of Poisson factorial moments (jointly by the corresponding generating functions) gives the fixed J limit.

## A growing cutoff gives a quantitative upper bound

Let L=floor(sqrt(s)/log s), C the total number of B-cycles with half-length at most L, and H=(1/2)sum_(j≤L)1/j. The single-cycle calculation gives

    H − O(L²/s) ≤ E C ≤ H + O(L/s).

The two-cycle upper bound yields E[C(C−1)]≤H²[1+O(L/s)]. Therefore

    Var C ≤ H + O(L/s + H L²/s + H² L/s) = H+o(1).

A Hamilton mate of B has C=0. By Chebyshev its probability is at most (1+o(1))/H=(4+o(1))/log s. All error estimates used only the count of internal A edges in a random chosen B subset, so they are uniform in the residual alternating partition. The logarithmic rate is only an upper bound; it does not rule out faster decay.
