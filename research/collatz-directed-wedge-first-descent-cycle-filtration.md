# The directed wedge filtration, with exact Collatz descent seams

Start from the [archived eighth-wedge coordinates](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md) and the [stabilized address and finite-wheel obstruction](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/collatz_stabilized_address_wedge_and_sliding_width_20261209.md). Retain the exact table label m=4n+ε, not just the modular spelling. Its central square recovers the marked n, and the next table label is 3^b(m+ε)/2. The new ingredient is a directed rather than unoriented comparison rule.

## Exact cycle-length filtration on the same wedge

On the N=h+2 chronological vertices 0,…,h+1, orient each consecutive arc forward and every other arc backward. This tournament skeleton is a choice of comparison directions, not a claim that table entries are independent products. The wedge cell (a,b), 1≤a≤b≤h, names the backward edge b+1→a−1. Its shortest possible directed return has length **b−a+3**, attained by the consecutive path from a−1 through b+1. Any return must make up the backward displacement b−a+2, and every forward edge advances by exactly one.

The fundamental cycles form an integral cycle basis: each contains exactly one distinct backward edge; once those coordinates are prescribed, the remaining flow on the forward path is unique. In fact the cycles of length ≤L generate exactly the sublattice on edges at backward distance ≤L−1. They cannot use a longer backward jump at all. Thus triangles read the diagonal of the wedge, quadrilaterals add its first off-diagonal, and pentagons add its second off-diagonal. The number of independent invisible channels after all cycles through L is binom(N−L+1,2), for 3≤L≤N. This applies to affine transport too: gauge each chronological vertex using the ordered product along the path; a single backward edge can carry an arbitrary remaining return. No small closed walk can test a mark on an edge it does not enter.

In contrast, if the first-to-penultimate shortcut is provided as an independently certified directed arc, a triangle can check the same endpoint. It is compressing an ordered block, not proving the block or its sign for free. In the ordinary reciprocal comparison model, rooted triangles enforce consistency. Neither fact contradicts the directed length hierarchy here.

## A literal pentagon and signed margins on both rails

On the plus rail the word 1100 means n=3+16q and
    n → 5+24q → 8+36q → 4+18q → 2+9q.
On the minus rail it means n=13+16q and
    n → 19+24q → 28+36q → 14+18q → 7+9q.
Here q≥0 and the symbol 1 uses (3n+ε)/2. Each has its **first** strict drop at step four. Attach the actual strict-comparison return as endpoint+1 versus the original marked seed. The exact slack is 7q on the plus rail and 5+7q on the minus rail. At plus q=0 the slack is exactly zero, so increasing only that return's threshold by one changes the verdict but changes no directed triangle or quadrilateral in the five-vertex board. A pentagon sees it. All intermediate contacts are literal Collatz branches; a deliberately wrong closing threshold is a test fault, not a second actual orbit.

More generally, on a fixed length-k parity cylinder n=r+2^k q, each prefix slack n−1−T^j(n) is affine in the *same* q. If the plus coefficient 3^{s_j}/2^j exceeds one, its slack is negative for every positive lift. If it is less than one, the slack increases strictly with q. Hence rows whose **first drop is at j** inside the cylinder form a single interval of q's (possibly empty or unbounded): intersect the final lower bound with all earlier upper bounds. Mark the quotient once instead of choosing a new residue lift for each time. Given these exact finite certificates, a lookup for the landing value m<n can be appended by induction on n; collecting such certificates for every positive integer remains the open step.

## Unbounded literal horizons on infinitely many complete cylinders

Choose s≥1, put k=min{j:2^j>3^s}, t=k−s, H=2^t, G=2^k−3^s. Write the start n=2^s u−1 with u the positive integer in the residue 3^(−s) mod H. It follows the word 1^s 0^t. At every earlier prefix the coefficient exceeds one and the intercept is nonnegative, so there is no strict drop. The exact final formula is
    T^k(n)=(3^s u−1)/H,   n−T^k(n)=(Gu−(H−1))/H.
Since Gu≡−1 mod H and Gu>0, this difference can never be negative. If it vanishes, the same integer closes a cycle with one odd run and one even run. Steiner's 1-cycle theorem excludes it except at n=1, s=1; see the discussion of the proved 1-cycle case in [Simons–de Weger, Acta Arithmetica 117 (2005)](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/117/1/82263/theoretical-and-computational-bounds-for-m-cycles-of-the-3n-1-problem). Thus every member n>1 of every displayed cylinder has literal first-descent time exactly k. Even without invoking the 1-cycle theorem, replacing u by u+H always yields strict descent, so there are infinitely many first-drop seeds at each such horizon by elementary arithmetic.

The long return consequently is not a contrived arbitrary parity word: even this restricted family has unbounded literal time. A fixed-size triangle or pentagon can still encode one by accepting certified macro-edges. It then has to carry the exponent, affine carry and the integral representative through that macro-edge.

## What Moore degree adds

The length-L return itself is a degree-two cycle. A two-edge cut in such a single rail cannot correct one edge fault: the same report could come from either of two cut words at distance two. A 3-edge-connected second-rail geometry, including Petersen, gives three edge-disjoint routes for a marked comparison (by the edge form of Menger's theorem) and can correct one wrong report by majority *if* the physical reads have genuinely separate fault sources. This separates two claims: the longer cycle makes a new directed comparison visible; the extra degree gives redundancy for the comparison. Neither supplies the missing height bound for arbitrary Collatz starts. Compare the [paired pentagon read budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/deff99fd3cae69c09f61dea39972062c625a5fe6/concepts/curvature-and-duality/paired-pentagon-interval-break-exact-read-budget.md).
