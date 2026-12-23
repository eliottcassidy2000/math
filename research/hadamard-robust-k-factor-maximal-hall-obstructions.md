# Robust perfect-matching seam: exact maximal Hall obstructions for k factors

Read the mathematical matching and deficient-set opening of [note 153](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000153-matching-monotone-exponential/README.md), without developing its table-lifting construction. This is a pure bipartite graph theorem for a binary square tournament seam, not a general monotone-circuit lower bound.

Let X be an n by n binary board. Interpret 1s as available bipartite edges. A k-factor means k disjoint perfect matchings (equivalently a spanning k-regular bipartite subgraph). Assume 1<=k<=n. Standard max-flow min-cut with source and sink capacities k gives exactly the conditions
 e(S,T)>=k(|S|+|T|-n)
for all left S and right T, where e counts available edges. Integral flow gives a k-regular graph; Hall and successive matching deletion decompose it into k matchings.

We characterize all maximal false boards (no k-factor, but adding ANY one absent edge gives one). These are the unique minimal monotone CNF obstruction clauses.

## Classification

**Type I: deficient star.** One vertex has degree k-1; all absent edges are incident with that one vertex. If k=n a single absent edge gives this type with two equivalent names.

**Type II: bounded-degree Hall rectangle.** All absent edges lie in a rectangle S x T of dimensions a,b, both >=k, a+b>n. Write R for the available edges INSIDE it and d=a+b-n. Conditions are:
- |R|=kd-1.
- Each row and column of R has degree at most k-1.
- Each row of R has degree at least max(0,k-(n-b)); each column at least max(0,k-(n-a)).
All edges outside the rectangle are present. The lower bounds are exactly global minimum degree k. The upper bounds imply every row and column in the rectangle has an absent edge, so its two named shores are recoverable intrinsically.

These types are disjoint, exact and exhaustive.

## Proof of necessity

If some vertex degree is below k, every missing edge must touch it: otherwise adding that edge would leave the defect. Its degree must therefore be exactly k-1 for a maximal false board. This proves Type I.

Otherwise all degrees are >=k, but a Hall rectangle violates the displayed inequality. Every missing edge must lie inside it, since adding an outside edge could not fix its violation. Its shortfall is exactly 1. A rectangle with |T|<=k cannot violate: e(S,T)>=k|T|-(n-|S|)|T|>=k(|S|+|T|-n). Similarly for |S|<=k. Thus a violating rectangle has both dimensions >k (the weaker >=k in the statement is harmless; the remaining conditions exclude equality). Remove any rows or columns without missing entries; if the dimension on the other side is >=k, the deficit does not decrease, since a full removed line had at least k edges. The size cannot fall to <=k during this process by the preceding observation. The final shores are exactly the supports of the missing entries. If any row or column of R has degree >=k, removing it also does not decrease the deficit. But that row or column contains missing edges, so adding one there would still leave the smaller violated rectangle. Contradiction. This proves upper bounds and remaining classification.

## Sufficiency

Type I is missing k-factor by degree; adding any absent edge gives degree k at that site and a full graph away from it. Choose k complete matchings through those k named edges, for example by relabeling the columns and using k cyclic shifts.

For Type II, its own cut deficit is 1. Every cut with one dimension <=k is nonviolating by global min degree. For any other rectangle U x V, remove rows outside S while |V|>=k (every removed line is full, so deficit cannot decrease). If the remaining row count is <=k, the new cut is nonviolating, hence so was the original. Otherwise remove columns outside T similarly. We have reduced to a subrectangle of S x T. Removing any row/column from S x T reduces deficit by at least 1 since it has at most k-1 available entries in R. Hence a proper subrectangle is never violating. It follows that any violation in the original board has to contain S x T (the reduction cannot end in a proper subrectangle). Adding any missing edge in S x T repairs all such violations simultaneously, since every original deficit was <=1, and no nonviolating cut gets worse. Max-flow confirms the k-factor.

## Exact normal-form counts

The minimal monotone CNF puts a clause for each maximal false board, containing exactly its absent cells. Necessity: each maximal false board must falsify some clause; that clause must include every absent cell or else one could add an omitted absent cell and still falsify it, contradicting maximality. Thus the classification gives an exact enumeration recipe at every n,k.

Type I count=2n C(n,k-1), except k=n where it is n^2 (the missing cell counted from both shores). Type II sum over a,b of C(n,a)C(n,b) times the number of a by b 0/1 boards with kd-1 ones and the prescribed row/column degree intervals. All their clauses have length ab-kd+1. For k=1, R is empty, d=1, and one recovers the ordinary Hall rectangle count C(2n,n+1) (n>=2), including stars. For k=2, R is literally a matching of size 2d-1, subject to the stated lower degrees; all rectangular counts are elementary falling-factorial/binomial products. At n=4,k=2 there are 32 stars and 96 interior obstructions: choose two 3-of-4 shores, then a 3-edge matching among them, 16*6=96. Total 128 clauses; stars have width3, squares width6. There are no other obstructions.

## Exact replay

Enumerated EVERY board for n=2,3,4 and each k<=n, tested all Hall cut inequalities, then every one-cell addition; independently compared the classification in both directions. Counts by k:
- n=2: 4,4.
- n=3: 15,18,9.
- n=4: 56,128,48,16.
For each (n,k) the complete 2^(n*n) Boolean boards were verified, 263712 boards counted across parameter pairs. Results are exact and do not claim an improved general circuit bound.

## Archive connections
- [Transitive corner formula normal forms](https://github.com/eliottcassidy2000/math/commit/c0c87672fc4b00b7481d7d1b62f98638abcb60b3): a prime obstruction is a physically named subset rather than an aggregate count; here the full cut certificate is intrinsic.
- [Complete cross-bank rectangle splitting](https://github.com/eliottcassidy2000/math/blob/64c64f71c9245db5301ffb2a231ae264b88dc951/research/ramanujan_erdos600_full_cross_rectangular_page_capacity_20261213.md): the rectangle must preserve actual row and column names and degrees, not merely area.
- [Rooted regular deletion cut](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/research/rooted-tournament-score-one-defect-and-regular-deletion-cuts.md): a one-unit degree defect is a real seam and fixed-shore requirement.
- Gauss's exact star pin capacity and Erdős's shared middle load polynomials are complementary: local degree deficits versus simultaneous global matching completion.
