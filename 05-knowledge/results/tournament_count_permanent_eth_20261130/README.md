# Three complexities of tournament Hamilton paths: existence, count, inverse

**Status:** exact reductions and algebraic identities below; results from
outside this packet are cited with their model; finite replay is separate.
No P-versus-NP or Chan–Pak resolution, and no priority claim.

## 1. Permanent in ordinary strong-tournament path counts

For a 0–1 matrix X of side n>=1, form two sets L,R of n vertices,
each internally transitive, and a third transitive block S of k
vertices. Across blocks use L -> S -> R; direct R_i -> L_j exactly
when X_ij=1, using the reverse direction on the other pairs.
Call the resulting ordinary tournament T_k and its Hamilton-word
count H_k. If X has a zero row or column its permanent is already
zero. Otherwise all vertices of L and R can both reach S and be
reached from S, so all queried T_k are strong for k>=1.

Collapse each nonempty maximal run of S in a Hamilton word to a
generic slot; let c_r be the number of collapsed words with r slots.
A gap between consecutive slots begins at an R vertex and ends at
an L vertex. Thus it uses at least two outside vertices and there
are at most R0=n+1 slots. A collapsed word and a surjection from the
k labelled transitive vertices onto the r ordered slots determine
a unique Hamilton word, by listing each slot in its increasing
internal order. Conversely they are recovered from it. Therefore

    H_k = sum_(r=1)^(R0) c_r r! S(k,r),

where S(k,r) is a Stirling number of the second kind. This uses the
same "retain the number of runs through a module" idea as the
[repository's cover-prefix transfer](../presentation_to_path_matching_guard_20261130/README.md),
but takes its top graded piece.

At the top r=R0, every outside vertex lies between two successive
slots and each gap has exactly two vertices R_i,L_j. These gaps are
an ordered perfect matching in X. Every ordered perfect matching
does yield such a word. Consequently

    c_(n+1) = n! perm(X).

The n+1 values H_1,...,H_(n+1) recover c_(n+1) by a triangular
linear system (diagonal k!), using tournaments on at most 3n+1
vertices. Equivalently, for signed first-kind Stirling numbers,

    perm(X) = [sum_(k=1)^(n+1) s(n+1,k) H_k] / [(n+1)! n!].

For the 2-by-2 all-ones input, the three counts are 11,45,137:
(2*11-3*45+137)/(3!*2!)=2, as required.

This is an exact polynomial-time nonadaptive Turing reduction.
Hence counting ordinary Hamilton paths is #P-complete under
polynomial-time Turing reductions, **even on strong tournaments**:
membership follows by guessing and checking one vertex permutation,
and hardness uses [Valiant's 0–1 permanent theorem](https://www.math.cmu.edu/users/af1p/Teaching/MCC17/Papers/permanent.pdf).
Rédei parity means the reduction cannot be parsimonious from an
arbitrary permanent instance. The same proof answers the question
posed in this [2025 complexity thread](https://cstheory.stackexchange.com/questions/55659/is-counting-hamiltonian-paths-in-a-tournament-p-complete);
we do not assert literature priority.

Two useful readouts:

* For a desired modulus m, query H_k modulo m times (n+1)!n! and
  divide after taking the residue. The numerator is known to be
  a multiple of this factorial product. For a prime power p^a
  it suffices to retain a+v_p((n+1)!n!) digits, dividing out the
  unit separately. Do not cancel the factorial in a field where
  it vanishes. This is an instance of the repository's
  [modular observer guard](../session112_counting_interfaces_20261030/arithmetic/MODULAR_OBSERVERS.md).
* A single larger ordinary count suffices. Surjection
  inclusion-exclusion writes H_k=c_(R0) R0^k+E_k with
  |E_k| <= (2n)! 3^(2n+1) (R0-1)^k: c_r is bounded by
  (2n)! binom(2n+1,r), and each expansion has coefficient
  mass <=2^r. Set k=R0*(5+(2n+1)ceil(log_2(6n+3))). Then
  |E_k|<R0^k/2 by (1-1/R0)^k <= exp(-k/R0).
  Round H_k/R0^k and divide by n!. This is a one-query metric
  reduction with O(n^2 log n) vertices, not a linear-size reduction.

The polynomial identity holds over characteristic zero for the
weighted tournament path polynomial too. Put X_ij on R_i -> L_j
and 1-X_ij on the reverse; path weights are products of traversed
entries. Slot splitting changes no weights. The top layer becomes
n! perm(X) with symbolic X. In contrast, the full formal weighted
tournament path polynomial is **identically 1 over F_2**: in the
independent orientation variable for each unordered pair it is
multiaffine, since a Hamilton word uses a pair at most once. At all
Boolean values it is 1 by Rédei, and evaluation on the Boolean cube
is injective on multiaffine polynomials over F_2. This is a formal
collapse, not just a compression of final numerical answers.

## 2. Where P, NP, and the inverse actually sit

* Unmarked Hamilton-path existence is trivial on tournaments;
  a path is constructed by insertion. Directed Hamilton-cycle
  existence is strong connectivity by Camion (order >=3), hence
  polynomial. A single path-to-cycle gate from
  [Session 210](../../../session210/coherent-permutohedron/PROOF.md)
  transfers the above exact hardness to counting cycles up to rotation:
  add a,b with a->b->T->a; a's sole out-neighbour is b, so cutting
  each cycle there recovers one path of T.
* Adding an input requirement to use a prescribed matching of arcs
  makes the **existence** question NP-complete. Given any directed
  graph D on n labelled sites, use pairs (a_i,b_i) and require each
  a_i->b_i. For i!=j put b_i->a_j iff i->j in D, orienting the
  reverse otherwise; complete each of the two shores transitively.
  A spanning path respecting the matching is exactly a concatenation
  of all n pairs, hence exactly a directed Hamilton path in D.
  This is a parsimonious count-preserving construction for the
  marked problem on 2n vertices. Erasing the input marks is not
  a correct decision reduction.
* A polynomial-time algorithm for the ordinary exact count would
  imply FP=#P and in particular P=NP. The reverse is not implied
  here. P vs NP remains listed [unsolved by Clay](https://www.claymath.org/millennium/p-vs-np/).
* The [Chan–Pak spectrum question](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17)
  has a *binary integer* as input, with no graph. By
  [Busch's strong lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf),
  an attainable integer h>=3 has a witness with O(log h) vertices:
  delete singleton strong components, and use the ordered-join
  product h=product H_i, with H_i>=3 and
  log H_i >= (|V_i|-1)log(5)/3. Thus binary spectrum membership is
  in NP with an exact-count oracle (also NP^PP, by threshold
  comparisons), and brute-force decision/search costs
  2^O((log h)^2) using subset-DP per candidate. For h=1 use a singleton.
  This is neither a hardness theorem for that inverse problem nor
  evidence against a simple arithmetic spectrum. The permanent
  construction hides its value in an extracted coefficient, not
  as one prescribed ordinary count.

## 3. The exact ETH parameter boundary

The linear-size Turing reduction transfers any 2^o(N)-time exact
tournament counter (N vertices) to a 2^o(n)-time 0–1 permanent
algorithm. Historically that conflicts with the conditional
[permanent lower bound of Dell et al.](https://arxiv.org/abs/1206.1775)
under counting ETH. The [October 2026 fixed-width #SAT release](https://github.com/openai/math/tree/main/preprints/The-Exponential-Time-Hypothesis-is-False-October-25-2026)
and its [Lean scope](https://github.com/openai/math/blob/main/lean/docs/378.md)
instead report subexponential exact #SAT in the number of Boolean
variables. We give the implication with its assumption, not a present
unconditional tournament time lower bound. This continues the
[earlier ETH merge](../external_preprints_mub6_local_smoothing_eth_merge_20261027.md)
and keeps counting ETH separate from decision ETH and P versus NP.

A direct parsimonious compiler to Boolean #SAT cannot have O(N)
variables for all tournaments. Some tournament has H>=N!/2^(N-1),
since this is the mean for independent random arcs. A formula with
s variables has at most 2^s satisfying assignments; hence a single
count-preserving formula for those instances uses Omega(N log N)
variables. Substituting such a size into the published generic
variable-time guarantee does not give a subexponential-in-N
guarantee (even s/sqrt(log s) is order N sqrt(log N) at that scale).
This is an information bound on one compiler model only. Weighted
or modular counting, interpolation, and non-parsimonious routes
can bypass it; neither a tournament upper bound of 2^o(N) nor its
negation follows.

## 4. Where 9/4 really does transfer: all two-walk entries

Put three n-vertex shores L,K,R in a (weighted) tournament A.
Set L_i -> K_j weight X_ij, K_j -> R_l weight Y_jl, and R -> L
with weight 1. Reverse weights are complementary to 1 and
within-shore orientations can be fixed transitive. No intermediary
in L or R contributes from L to R, so

    (A^2)_(L,R) = X Y.

For actual Boolean X,Y this is a literal tournament reduction for
integer or modular products of Boolean matrices (thresholding
gives Boolean semiring product). For formal variables it shows
that the **division-free formal arithmetic exponent of computing
all two-walk entries of weighted tournaments** equals the ordinary
matrix-multiplication exponent, over any field. Upper direction:
multiply A by itself. Lower direction: substitute the displayed
affine tournament weights into the circuit, with O(n^2) overhead.
This invokes exactly the model of the [November 9/4 paper and Lean scope](https://github.com/openai/math/blob/main/lean/docs/379.md),
not a Boolean-circuit lower bound for evaluating on 0–1 inputs.

In particular, on F_2 the square still contains arbitrary formal
matrix products while the tournament Hamilton polynomial is 1.
The two outputs behave as differently as possible in that model.
For the [Moore two-step identity](../moore57_quadratic_tensors_20261125/PAPER.md),
fast multiplication does give a way to check all entries of one
specified board. It does not give a 9/4 lower bound for merely
deciding whether one board passes, and is not an algorithm for
finding a degree-57 board. The permanent construction and the
two-walk construction use the same idea of forcing passages
between shores, but one counts global disjoint choices while
the other sums independently over one intermediate.

## Replay

Run python3 replay.py. It directly counts Hamilton words by
subset DP on each queried tournament. It compares the recovered
permanent to explicit permutation enumeration, tests the modular
and one-query readouts, and checks two-walk matrix products.
The proof, not the finite replay, supplies the complexity results.
