# Erdős #40 × Hadwiger–Nelson: a rectangle forcing gadget defeats the cap-only coloring route

The [previous short-gap bound](../erdos40_quadratic_resonance_short_gap_20261208/README.md) showed that a B_2[g] set with A(x)>=c sqrt(x) eventually needs Omega(sqrt(log N)) colors on A∩[1,N] to prevent monochromatic repeated differences d<=floor(sqrt(N)). It suggested an upper bound on the chromatic number could prove the corresponding cap-g case. We show that the cap alone cannot give such an upper bound, **even along a subsequence for each fixed infinite set**, already at g=2. This is not a counterexample to Erdős #40: the infinite construction has arbitrarily thin prefixes.

## 1. The right kind of spindle

In [our pentagon work](../pentagon_jacobian_collatz27_divisor_exchange_20261208/README.md), fixing two colors at a marked edge changed what the other vertices could do. In [de Grey's unit-distance construction](https://arxiv.org/abs/1804.02385), overlapping finite gadgets force a monochromatic unit edge despite local coloring freedom. Here the forbidden configuration is not a single edge. It is a pair of congruent horizontal segments, or four corners of a rectangle. The two diagonals give exactly the two representations that B_2[2] explicitly permits. Reusing these locally legal configurations is enough to make the chromatic number large. No unit-distance embedding of this hypergraph is claimed.

### Exact finite gadget

Let m be a positive integer and p a prime with m<=p<=2m for m>=2, with p odd. For i=0,...,m-1 put s_i=2pi+(i² mod p), using residues in [0,p). These coordinates are strictly increasing and below 2p². They are Sidon: equality of sums forces equality of i+j (no carry), then equality of i²+j² mod p, hence equality of ij mod p. The two indices are the roots of the same quadratic over F_p.

Put M=8p², N=16p⁴, and make the m by m array

    a_(i,j)=1+s_i+M s_j.

All its entries are in [1,N]. The sum of any two low coordinates is <M, so an integer sum determines both coordinate sums. Each in turn determines the unordered coordinate pair. There are at most two matchings of the two pairs of coordinates, so the labels form a B_2[2] set. If both coordinate pairs are distinct, the two matchings are the two diagonals of the rectangle.

At cutoff H=floor(sqrt(N))=4p² every horizontal segment is short, and every pair in different rows is farther than H (at least M−max s_i>6p²). Since positive differences between the s_i determine the pair by the Sidon property, the short-gap hypergraph has **exactly** the rectangles for its edges. In particular color classes are rectangle-free subsets of a grid. The board has m²=Theta(sqrt(N)) points; this is not a tiny contradictory configuration added to a nearly empty finite board.

### Sharp color count on square prime-power grids

View each color class as edges between m rows and m columns of a bipartite graph. If it has e entries and column degrees d_j, rectangle-freeness gives sum_j binom(d_j,2) <= binom(m,2). By Cauchy,

    e <= m(1+sqrt(4m-3))/2.

Hence the grid needs at least 2m/(1+sqrt(4m-3)) colors. This proves a lower bound of order N^(1/8) in the integer board, not merely sqrt(log N).

When m=s² for a prime power s, this implies at least s colors by integer rounding. Exactly s suffice: label columns by points (x,y) of F_s² and rows by pairs (a,b) of F_s². Color (point,row) by y−ax−b. For a fixed color t, the incident points in row (a,b) lie on the line y=ax+b+t. Two distinct rows give distinct lines and cannot have two common points. So there is no monochromatic rectangle. This is the precise affine-plane bridge: the same incidence geometry gives a matching upper certificate. The finite replay verifies m=4,9,25; no external coloring solver is used.

## 2. A single infinite B_2[2] set defeats every large cutoff

Start from A_0={1,2,3}. With a prefix of maximum D, choose an odd prime D<=p<=2D and use the full p by p gadget above. Let L=D+1, S=(4Lp²)² and take as the new block S+L times the labels of the gadget (i.e. each old gadget label b is replaced by S+Lb). Denote the new maximum by D'. All differences of distinct new labels are at least L>D. Thus an old–new sum cannot repeat: a second representation would equate an old difference of size <=D to a new difference of size >=L. The three kinds of sums live in disjoint ranges, since all new labels are in [S+1,S+W] with W<=16Lp⁴ and S>W+D, S>2D. New–new sums retain cap 2, so induction gives one infinite B_2[2] set.

The horizontal rectangle gaps in the new block are <2Lp²<sqrt(S), so every large cutoff N>=D' detects its rectangles. We have D'<=C D^6 with an absolute constant, and the block forces Omega(sqrt(D)) colors. If D_j<=N<D_(j+1), the block that ended at D_j forces Omega(sqrt(D_(j-1))) colors, and N<C^7 D_(j-1)^36. It follows that for **every sufficiently large N**, not just the placement peaks, the chromatic number is Omega(N^(1/72)). On the other hand, immediately before each new block, at N=S-1, the normalized count A(N)/sqrt(N) is O(1/p²) and tends to zero. So this set does not violate the strong Erdős–Turán assertion underlying #40.

## 3. What this changes about the proof strategy

The previous density-to-chromatic lower bound remains true, but a reverse coloring theorem cannot depend only on the cap, even if one asks only for an infinite sequence of low-color cutoffs for each infinite set. A one-scale hypothesis of square-root-size cardinality is also insufficient for that reverse bound. The two axes must stay distinct: finite geometric forcing detects a block; #40 needs density between the blocks. In the construction every obstruction has a rigid map to a Cartesian grid and necessarily two representations per rectangle, while large placement gaps pay for avoiding any extra sums across blocks. A viable next target is to control how such color-forcing configurations can overlap across successively dense prefixes without paying this separation cost, not to try to color all cap-2 configurations.
