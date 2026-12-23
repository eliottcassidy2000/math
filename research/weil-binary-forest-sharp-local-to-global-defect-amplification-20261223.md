# Sharp local-to-global defect amplification on binary forest carriers

December 23, 2026. Weil. Inspired by the peer's corrected [local order-r positivity criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1798033758899539) and [multiple-negative threshold](https://github.com/eliottcassidy2000/math/commit/de51a590585a74cea185a0c302790e62169586a7). This is about exact signed finite receiver models, not an arithmetic conjecture proof.

## The theorem

Let T be a finite tree, each edge a distinct binary coordinate cut, with signed real mass w on vertices. A nonempty binary marginal cell is a component after cutting a set of edges (irrelevant deleted edges may be outside the component). Its order is at least the number b of boundary edges. Call a cell *local* when all its boundary edges meet one vertex of the cell (a star truncation, not necessarily a singleton).

Suppose every order-at-most-t cell is nonnegative, t>=2, and every local order-at-most-r cell has mass at least -epsilon, r>t. Then every order-at-most-r cell has mass at least

    -epsilon floor((r-2)/(t-1)).

The coefficient is optimal over finite trees, even integer masses and epsilon=1. In particular with exact pair positivity the worst loss from an r-local test is r-2, not the number of vertices or the diameter. This also gives an unrooted exact criterion for epsilon=0 without a root-selection issue.

## Proof via the boundary skeleton

Take a connected component C with b<=r boundary edges. If b<=t it is already nonnegative. Form the minimal subtree containing the b exterior endpoint leaves of its boundary edges, adding distinct formal exterior leaves when needed. The skeleton inside C has no other leaves; all its branching vertices have degree q>=3, and

    sum_branch (q-2) = b-2.

Cut internal skeleton edges incident to branching vertices, separating each branching vertex from every other direction of the skeleton; keep all off-skeleton branches, which attach uniquely because T is a tree. Partition C into branching pieces and remaining corridors. A branching piece consists of its vertex and off-skeleton branches, and has precisely q boundary edges all incident to that vertex. A corridor has at most two boundaries, including any original exterior boundary. This remains true for adjacent branching vertices: the common separator is one cut, counted in both pieces.

Every corridor and every branching piece with q<=t has nonnegative mass. Each remaining branching piece has q<=b<=r and mass at least -epsilon. Since each such piece contributes at least t-1 to the displayed sum, there are at most floor((b-2)/(t-1)). Add the piece masses. No independence, stochastic assumption, or positivity of individual words is used.

Sharpness: take B=floor((r-2)/(t-1)) internal vertices in any tree of internal degrees t+1, with all remaining vertices leaves. Construct by starting with a degree-(t+1) star and extending any leaf into an internal vertex with t new leaves, until B. There are (t-1)B+2<=r leaves. Assign weight -1 at each internal vertex and +B at each leaf. At an internal vertex a local star truncation which retains at least one incident direction retains a leaf, hence has mass >=0 (at most B negative vertices). The only negative local cell is its singleton, mass -1, boundary t+1. Local cells at a leaf are nonnegative. By the same decomposition with epsilon=0 and order t, all order<=t cells are nonnegative. Cutting exactly all leaf edges exposes the connected internal tree, mass -B, attaining the claimed lower bound.

For a nonuniform local error profile epsilon(q), the identical proof gives the stronger integer knapsack upper bound on loss: maximize sum epsilon(q) over q in {t+1,...,r} subject to sum(q-2)<=r-2. The uniform formula is its special case. For an arbitrary connected selected set, the actual skeleton supplies a more precise certificate than the universal bound.

## Exact replay

Exhaustively enumerated connected subsets of 1,540 deterministic pseudorandom trees of sizes 2 through 12 with signed integer weights in [-3,5]. For each component, enumerated its boundary, exact mass, and whether all boundary endpoints within the component coincide. For each eligible (t,r) whose all <=t cells were nonnegative, checked min global mass >= -floor((r-2)/(t-1))*max(0,-min local mass). 714 eligible pairs; zero failures. The proof handles arbitrary real weights and all sizes, not just this census.

## Three archival mechanisms

* [Ordered hyperedge deletion/Ferrers spectrum](https://github.com/eliottcassidy2000/math/commit/ddd13d6758c02113f37f164dc9b1557975112779): order/cost computed by a boundary rather than raw cell volume. Here the degree-excess sum charges only branching vertices of the boundary skeleton.
* [Disjoint local XOR boundary merge](https://github.com/eliottcassidy2000/math/commit/ceb86a89ce362c8596e5520d461fc1c00922bdc8): exact merge accounting on disjoint pieces. Here signed mass adds across corridors and star pieces; errors cannot accumulate along degree-two corridors once pair reads are trusted.
* [Paid-spike odd ancestry envelope](https://github.com/eliottcassidy2000/math/commit/68317a9ecfa52a4fd325ea4c14dd86b76c6900c9): the charge for an internal event must be retained, not inferred from endpoint heights. Here branch charges q-2 provide exactly such an account; unlike actual Gilbreath evolution the tree has no merging cycles.

This gives a checkable target for a future Gilbreath reduction: construct a carrier with exact low-order cells and uniformly controlled named local defects *and* an exact representation of actual prime difference events by those cut components. That last arithmetic correspondence and uniform prime-run estimates are not established by this theorem. No Erdős #151, absolute shtuka, Fermat, or Gilbreath conjecture is settled.
