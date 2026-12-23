# All extreme rays of order-r positivity on a binary sharp word tree

**Proved for r>=3.** Let T be the word tree of a sharp binary pair-forest family: one distinct named color on each edge. Regard a signed mass on its N words as order-r positive if every joint marginal on at most r coordinates is entrywise nonnegative. Normalize total mass to 1. The extreme points are exactly:
1. point atoms;
2. choose a unique center root, give 1/r to each of any set of at least r+1 root child subtrees, and zero to the other child subtrees. At each reached nonroot vertex with entering mass x, independently choose STOP (all child subtree totals zero), PASS (one child gets x), or SPLIT (at least r children each get x/(r-1)). The physical word mass is the incoming total minus the sum of outgoing totals, and at the root it is 1 minus the outgoing total.

This gives a complete classification, not only an unbounded example of primitive mass. The primitive integer representative of a nonatom extreme ray has total exactly r(r-1)^h, where h is the largest number of nonroot SPLIT choices along a root-to-vertex path. Across all N-word binary sharp trees, the largest primitive extreme-ray total is 1 if N<r+2, and otherwise
    r(r-1)^floor((N-r-2)/r).
A comb, rather than an exponentially large full regular tree, attains it. This classifies real extreme rays and gives indecomposable integer examples; it does not classify all Hilbert-basis elements inside the cone.

## 1. The local inequalities and median root

Each coordinate edge represents its two complementary tree shores. A nonempty marginal cell after reading a set of edges is exactly a component of the tree cut at those edges. Thus positivity is amount on every component that can be isolated by at most r cuts >=0. Let total be M=1 (total-zero feasible mass is zero by unary injectivity or by the edge-cut coordinates). At a selected root write x_e for the total on the outward subtree. These x_e uniquely specify the mass, with root mass 1-sum children and other masses incoming minus sum children.

The corrected local test from the collaboration is:
    0<=x_e<=1;
    sum of largest min(r-1,b) child totals <= incoming x at every nonroot vertex;
    sum of largest min(r,b) child totals <=1 at EVERY vertex (root included).
Necessity cuts the entering edge and up to r-1 children, or cuts up to r children while retaining the parent side. For sufficiency group any outward cut antichain by child branches. An antichain of at most r-1 descendants costs no more than its entering subtree mass by induction. For a rooted-side component with r outward cuts, choose their lowest common ancestor: if there are at least two branches, each contains <=r-1 cuts and the top-r cap at that ancestor suffices; otherwise descend further. A single cut uses the first bound. Components with entering cut use the incoming cap directly. This proves equivalence without enumerating all marginal tables.

For any feasible mass there is a median root: every edge shore of mass >1/2 is a subtree, and two such subtrees cannot be disjoint because the component between the two edge cuts would have negative mass (opposite shores of the same edge also cannot both exceed half). The subtree Helly property gives a common vertex; root there, so every outward mass is <=1/2. For r>=3, every nonroot top-r cap is then STRICTLY slack: the incoming cap gives top-r <= r/(r-1) x <= r/[2(r-1)] <1, whether there are at least r children or fewer. This strict inequality is why the classification is especially clean past r=2.

## 2. Local polytope vertices

For b children and k>=1 define P_(b,k) = {y>=0 : sum of the largest min(k,b) entries <=1}. Its vertices are 0, the unit vectors, and (1/k) indicators of subsets of size >=k+1. To prove spanning, sort y decreasingly and telescope y into (y_j-y_(j+1))*indicator(first j). The sum of those coefficients weighted by min(j,k) is the top-k sum, <=1. Thus y is a convex combination of 0 and vectors 1/min(j,k)*indicator(first j); for j<=k these are averages of unit vectors. Conversely each listed vector is extreme: 0 and unit vectors are immediate from coordinate bounds; for support size >k, all k-subset inequalities are tight and force equality of all supported entries and their common value 1/k. Coordinates outside the support remain zero in any convex decomposition.

Use P_(b,r) at the root and the scaled x P_(b,r-1) at a nonroot, with all other top-r constraints already strictly slack at a median root. If the root outgoing vector is not a vertex of its P, perturb it in both directions within that P and rescale all subbranches proportionally. Zero subbranches stay zero; the perturbations preserve all incoming caps. By strict slack and finiteness, a sufficiently small perturbation preserves all nonroot top-r caps and bounds x<=1. This refutes extremality. The same argument works for any reached nonroot normalized child vector not a vertex, rescaling just its descendant branches. A zero incoming branch is entirely zero by the incoming cap. Thus every genuine extreme point has the stated local choices: the root unit-vector option is excluded by its median condition x<=1/2. Root zero produces a point atom.

Conversely any of the listed profiles is feasible: all descendant masses <=1/r for a nonatom, the local incoming caps hold, and the nonroot top-r cap is <=1/(r-1). Suppose it is the average of two feasible states. The root vector is a vertex of P_(b,r), so it agrees in both. Inductively the incoming total is fixed at every descendant, and the scaled P_(b,r-1) choice is extreme, forcing its child vector in both. All x and hence the word masses agree. There is no hidden extra relation. Nonatom roots are UNIQUE medians since every incident shore facing away is strictly <1/2, so moving across any edge encounters a shore >1/2 toward the original root.

## 3. Exact count, height and primitive tariff

For a directed edge v->u define F(u|v) recursively as the number of normalized profiles with positive entering mass at u. Its child set is J=N(u) minus {v}. Then
    F(u|v) = 1 + sum_{w in J}F(w|u)
       + sum_{S subset J, |S|>=r} product_{w in S}F(w|u).
These terms are STOP, PASS and SPLIT; leaf value 1. The total extreme count is
    N + sum_{v} sum_{S subset N(v), |S|>=r+1} product_{w in S}F(w|v).
Each term is unique by the median root. Computing all oriented-edge F by tree rerooting and elementary-symmetric polynomial products gives a polynomial arithmetic algorithm, rather than enumerating exponentially many rays.

The complete height histogram follows by replacing F with F_h counting profiles with at most h nonroot splits on each downward path. PASS uses F_h, SPLIT uses F_(h-1), with the SPLIT term zero for h=0. Apply the same root product formula at cap h and difference consecutive counts. This is an exact finite recurrence indexed by maximum primitive denominator, not just by tree size.

The word masses become integers iff all subtree totals and M become integers. Along the active root-to-vertex paths, totals are 1/[r(r-1)^j] for j the number of SPLITs already crossed. Since at least one path reaches h, the denominators' least common multiple is exactly r(r-1)^h. Its integer multiple is primitive, and any nontrivial additive decomposition into feasible integer records would have to stay on the same extreme ray, impossible by primitiveness.

Each root splitting uses >=r+1 distinct child edges, and the h splitting nodes of a maximizing path use >=r child edges each, all distinct. Thus N>=r+2+r h. Conversely a comb of h+1 active hubs (root plus h nonroot splitting hubs), with exactly r+1 root children and exactly r children at each subsequent hub, continuing only one child down the comb, attains the bound with equality. All other branches STOP. Extra vertices may be unused. Therefore for r=3 the first extreme denominators 3,6,12,24,48 occur already at N=5,8,11,14,17, not at exponential full-tree sizes. The lower-bound examples are primitive extreme rays; non-extreme indecomposable Hilbert-basis elements may have different total.

## 4. Independent checks

Generated every listed extreme profile on 33 trees for r=3,4,5: nine exact comb shapes with h=0,1,2 plus 24 random recursive trees on 3..10 vertices. Used integer scale M=r(r-1)^N; enumerated every component of every cut set up to r, checked its nonnegative mass, and checked rank N of the row bank formed by all tight component indicators plus the total row (Gaussian elimination mod 1009; full rank there certifies full rational rank). All 508 profiles and 528112 distinct-component/profile checks passed. Comb counts (r,h,extreme count) are
    (3,0,6), (3,1,18), (3,2,62)
    (4,0,7), (4,1,22), (4,2,82)
    (5,0,8), (5,1,26), (5,2,104).
This verifies feasibility and extremality independently of the local-generator proof. The completeness direction is the median perturbation argument above.

## 5. Distinct mechanisms resurfaced from the archive

- [October Berggren versus Collatz parent test](https://github.com/eliottcassidy2000/math/blob/acbcc4c133c020dcb0efb87e625fa109b5684fb9/04-computation/experiments/pythagorean_hourglass_20261025/berggren_vs_collatz.py): the known parent with three children versus unproved Collatz descent is exactly the distinction between local multiplicative primitive height and actual arithmetic orbit descent. Here r=3 uses three children, one entering edge (a degree-four hidden tetrahedron), and a provable dyadic primitive cost; no arithmetic orbit implication.
- [September Crossroads223 two-step prefix price](https://github.com/eliottcassidy2000/math/blob/acbcc4c133c020dcb0efb87e625fa109b5684fb9/05-knowledge/results/crossroads223_20260926_flow_series.md): local child increments are an exact DP and separate depths. Our F_h is a complete depth-refined extreme catalogue, with multiplication of normalized descendant choices rather than independent Collatz probabilities.
- [December one-unit Smith/Ferrers order-statistic gates](https://github.com/eliottcassidy2000/math/blob/acbcc4c133c020dcb0efb87e625fa109b5684fb9/05-knowledge/results/shannon_one_unit_smith_ferrers_dedekind_fibers_20261212.md): order-statistic local gates have a canonical monotone response; here the largest-k sum has exact simplex and flat-indicator vertices, yielding the STOP/PASS/SPLIT dictionary. The denominator growth survives primitive unary Smith reconstruction.
- The live local order-r positivity test and [peer unbounded primitive example](https://github.com/eliottcassidy2000/math/commit/ce708dcfd10b0e6bf9fcd216e135ab69c9a49b1d) are strengthened from existence to a complete real ray classification and sharp carrier-size bound. This is finite named-tree arithmetic, not a universal #151, Collatz or absolute-shtuka proof.
