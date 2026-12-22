# One heavy output: exact peak sizing across all erasure scales

Dec 22 2026. Restricted private-leaf, whole-output compiler. Extends [Shannon's optimal report/leaf count](https://github.com/eliottcassidy2000/math/blob/b1fbb2d013c4b7b28858d5518d9bf80bac3a1289/research/shannon-wilson-bouquet-joint-read-leaf-optimum-monomial-mds.md) and [Parmenides's exact weighted-tree t=1 minimax](https://github.com/eliottcassidy2000/abstract-structures/blob/01c62abd8c302165b75051d53d2119736a0d71e3/research/chirality-one-erasure-weighted-tree-zigzag-minimax.md). Peak load is number of triangle attachments, so physical peak vertices = 1+2 times that load. Results do not impose a lower bound on split-triple or shared-hub readers.

There are q=r+1 outputs, one heavy load h >=1, r unit loads, t>=1 erasures (or the same algebraic fault tariff t=2E+F), n=q+t=r+H reads with H=t+1. Fix the optimal total incidence size: each group occurs on exactly H reads. A support pattern is legal iff the union of every s nonempty output supports contains >=s+t rows: deleting any t rows then leaves Hall's condition and a generic positive rational coefficient matrix with every q-row minor nonzero. This is a support-only problem; genericity refers to an arbitrarily calibrated bank, not arithmetic randomness.

**Theorem.** In units of light load, let
```
b = 1                       if H <= r,
b = ceil(r(H-r)/H)          if H > r.
D = min(H,r).
```
The smallest possible maximum light load *on the heavy output's rows* is exactly b, for all r,t. Moreover there is a legal support with maximum load <=max(h+b,D), so this is the exact global optimum h+b whenever h+b>=D. In particular for t<=q-2 and h>=t the exact peak is h+1; for t>=q-1 and h>=r-ceil(r(t+1-r)/(t+1)) it is h+ceil(r(t+1-r)/(t+1)). Bounds for the remaining h are h+b <= optimum <=max(h+b,D), with the independent average lower bound H(h+r)/(H+r). The q=1 and t=0 cases simply cost h.

## Lower bound on the heavy rows

Call the heavy support A, |A|=H. Outside it there are exactly r rows B. The light outputs collectively must occupy at least r+t rows by Hall; hence at least t positions of A receive light, so some heavy row receives a light. Also each individual light output needs H distinct rows, therefore H-r light appearances inside A if positive. Average those r(H-r) appearances over H rows to get b in the second regime. Since r>=1 and H>r, that ceiling is at least one. These are unavoidable even for arbitrary non-cyclic incidence schedules.

## H<=r: one charged light per heavy row

Label the B rows 0,...,r-1 cyclically; light output i initially uses H consecutive B rows starting at i. The r initial supports are not themselves a valid full bank when r is small. Repair them by picking t distinct outputs (say i=0,...,t-1), removing their own start in B, and sending that one incidence to its own distinct row in A. The heavy output uses all A. Every heavy row has zero or one light, every B row has at most H lights.

For any set S of s light outputs, the initial cyclic intervals have union at least min(r,s+t). Proof: if union is not the whole circle, cut at a missing point and order starts; the first interval uses H rows and every subsequent one has a distinct right endpoint. If s<=r-t, moving incidences to distinct A positions can only increase or preserve the union cardinality; no Hall loss. If s>r-t, every B row initially has >=H-(r-s)>=2 incident outputs of S. We removed at most one incidence per B row, so all r remain covered. There are >=s-(r-t) repaired outputs in S, each with a separate A position. Total union>=s+t. If the heavy output is included, every light still contains its next B position i+1 mod r, distinct across outputs. Thus s light outputs plus heavy use at least H+s=s+1+t. All Hall cuts survive.

## H>r: all light rows plus balanced spill

Give every light output all r B rows, and let a=H-r>=1. The remaining a positions of each light are cyclic intervals of length a on A, with distinct starts. Choose the r starts by the mechanical word floor((j+1)r/H)-floor(jr/H), j=0,...,H-1. Each A row is used by at most ceil(ra/H) light outputs, because counts in a cyclic window of length a differ from ra/H by less than one. The bound is attained by averaging.

Any s light intervals in A have union>=min(H,a+s-1)=a+s-1. Together with all B rows, the union is >=r+a+s-1=H+s-1=s+t. If heavy is also present all rows are covered. B load exactly r. Thus b is achieved in both regimes. In the first regime t=1 the result agrees with the weighted path theorem; branching is not needed. In the second regime the cap law does not assume a favorable tree.

## Exact replay and examples

For r=1,...,11 and t=1,...,24 generated both constructions and checked all 196,248 nonempty output subsets in 264 instances using integer bitmasks; each satisfied Hall. Every peak on the heavy support matched b. At r=7,t=3,h=5 (one group five times the others), peak load exactly 6, compared to the total-average lower 48/11. At r=7,t=12,h=5, b=ceil(42/13)=4 and global peak 9. As t approaches infinity with r fixed, b tends to r and full loading is forced when H is sufficiently large. For actual light group size L multiply all loads by L; the number of vertices is 1+2L times the normalized peak load.

## Historical structural lenses

- [Erdős 19 bipartite pairing surgery](https://github.com/eliottcassidy2000/math/commit/bb55eefdba52c141ba679cbbbda0c122da060b01): local pair changes maintain the required incidence while changing the global connected carrier. Here sending a start to a private heavy position is the exact surgery and Hall is the invariant.
- [Weighted tree congruence gluing](https://github.com/eliottcassidy2000/math/commit/809436c79204518c71f8432a6b12e3d1a468c6c7): the paired attachments preserve one modulus while paying another; here the fixed heavy rows and independent distinct B positions are two separate ledgers, not just total capacity.
- [Rule 126 stationary/bottleneck interval tradeoff](https://github.com/eliottcassidy2000/math/commit/9331f77eb89ac70249ca445f4ac6a2a04ef208fb): keep a reserved part of the matching while minimizing maximal displacement. Here reserve the heavy support and price the minimal bottleneck on exactly that shore rather than globally average all outputs.

The remaining intermediate heavy weights require balancing both shores simultaneously, and multiple heavy groups may demand a different hypergraph. The theorem settles the expensive-output shoulder for any number of faults, not the unrestricted weighted peak problem.
