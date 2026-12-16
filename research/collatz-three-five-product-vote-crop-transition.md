# A physical three-to-five fault transition at the hidden merger crop

For the [same-radius family with an unknown lift scale](https://github.com/eliottcassidy2000/math/blob/8a84f86fba0cdec22cdedfa5b81c7cb62f00b99b/research/collatz-unknown-merger-scale-adaptive-bit-lower-bound.md), the exact crop R hides G disjoint bands. Known scale costs one noiseless bit; unknown scale costs Theta(G). The all-zero adaptive tariff in the [one-bit fault model](https://github.com/eliottcassidy2000/math/blob/e3346d3d4650a495406b4431989df251f8d3fea3/research/collatz-hidden-scale-adaptive-one-bit-error-exact-budget.md) is 2G for G>=3. Here the error is instead a whole *product report*: any number of bits at one integer product can be corrupted together. Transposed sites share that fault.

The least added radius u giving O(log G) bit probes, retaining the same promised actual two-history Collatz family and not being given k, is:

| Whole-product faults allowed | Plus rail: minimum u | Minus rail: minimum u |
|---|---:|---:|
| 0 | 1 | 2 |
| 1 | 2 | 2 |
| 2 | 2 | 3 |

At those apertures O(log G) is sharp even without faults. Thus the required independent votes really do jump from three to five when the error radius goes from one to two, but one must also have enough cells that *locate* the scale. In particular, having nine available products is not by itself enough to give fast two-fault reading on the minus rail.

## Carry and borrow turn a hidden band into a threshold query

Use the disjoint eleven-bit bands at even scales k spaced by 12, discarding any k<4. Set J=max(k)+11, R=3*2^J as in the common-radius construction. The central residue d is the specified background (2^J−1 on plus, 1 on minus) modified only within the active band. Its lower k bits are, respectively, all ones or the integer 1. The two labels differ by 12*2^k within that band. Their block values and their differences lie away from both ends of the eleven-bit range (even after adding or subtracting one inside the block).

At a cell of product P=(R+A)(R+B) write P=R²+R(A+B)+c, c=AB. For u<=3 all informative products have A+B>=0: if the sum of the factors is <=2R−1 the product is <=R²−R+1/4<m, since the construction has d<R/3. Conversely the products with A+B>=0 and |A|,|B|<=u wrap exactly once for both histories, because their central deficits are larger than 9 and smaller than R/3, while P<2m. Thus the low J bits there are those of d+c, since R is divisible by 2^J.

- Plus: c>0 carries through the trailing ones into the active band. All separator bits below that band become zero and those above remain one; querying a separator therefore compares the unknown k with a chosen cut in the ordered scale list.
- Minus: c<=−2 borrows through the low word 1 into the active band. All separator bits below that band become one and those above remain zero.
- In the other cases (c<=0 on plus, c>=−1 on minus) the shift stays in the low k-bit word, and the bits in the active band do not change. Call these neutral products. Their ordinary common locator bits and class bit k+2 still work.

We use separators above the lowest few bits, so the fixed small c does not affect the separator before a carry or borrow. All new products still distinguish the two histories only *inside* their own active band. Once that band is known, reading its bit k+2 at the central product decides the class, or use its unchanged version at a neutral product. The acceleration is a threshold search on the scale, not a change in either orbit.

## The physical product count gives the sharp thresholds

At u=1 the informative products are R²−1, R², R²+R and R²+2R+1. Their c values are −1,0,0,1. Thus plus has one locating product ((R+1)²), while minus has none. At u=2 the nine distinct products correspond to ordered offsets A<=B with A+B>=0. The c values are:
```
(A,B)     (-2,2) (-1,1) (-1,2) (0,0) (0,1) (0,2) (1,1) (1,2) (2,2)
c           -4     -1     -2      0     0     0     1     2     4
```
Hence plus has three locating and six neutral products; minus has two locating and seven neutral ones. At u=3 minus gains at least one more locator, e.g. (R−3)(R+3). Existing products remain available.

For e faults, binary-search the scale independently at e+1 locating products. The at most e+1 resulting candidates include the true scale, since at least one of these product oracles is honest. For each candidate check a common band locator by majority at 2e+1 distinct neutral products; this tells which scale is actually present. Then read the chosen class bit by majority at those neutral products. With e<=2 this is O(log G) total individual bit queries, since each locating product uses logarithmically many separators and validation is constant size. The displayed site counts give every upper bound in the table.

Conversely, if at most e locating products are present, the adversary can replace all their answers by a common transcript using e whole-product faults. At every neutral product the answers outside the active band agree with a fixed background, independently of which active band was chosen. All unwrapped products are constant. Therefore the same untouched-band argument as at R forces Omega(G) probes, even adaptively (and a uniform hidden scale proves the bounded-error version). This gives the aperture lower bounds. At any successful aperture <=R+3 the two histories within a scale still disagree only on bits in their own band, at *every* site: the common shift cannot borrow beyond the top of the band. Each internal node of a decision tree can thus be the first separation for at most one scale. A depth-q tree separates at most 2^q−1 scales. With the uniform scale and a fair label, the randomized average error is at least (1−(2^q−1)/G)/2. This proves Omega(log G) at the fast apertures.

## The exact geometric analogy, and where it stops

Binary gluing on a connected skeleton can be priced by the same independent-contact principle. Mark one vertex with a fixed bit, assign bits on the others, and read their XORs on edges. If two inputs differ on a vertex set S, the changed reports are exactly the cut of S. The distance is the minimum nonempty cut; correcting one error needs distance three and correcting two needs five. This is an edge-XOR registration model, different from [Euler's hidden-token incidence model](https://github.com/eliottcassidy2000/math/blob/17df12c2ebf80a7335e961da47b51931f0c575dc/research/petersen-five-pair-carry-read-geometry.md).

This gives a precise Moore and Platonic comparison. The degree-two diameter-two Moore pentagon has cut distance two, the cubic Petersen cut distance three. For Petersen take the smaller side of a cut (at most five vertices). With fewer than five the induced graph is a forest by girth five, giving cut at least three; on five vertices at most five internal edges are possible (any extra chord creates a short cycle), giving cut at least five. A singleton attains three. For a Platonic skeleton, a minimal cut is dual to a shortest cycle in the planar dual; hence tetrahedron, cube, octahedron, dodecahedron and icosahedron give distances 3,3,4,3,5 respectively. Only the icosahedral chart crosses the five-contact threshold. The plane-to-space count is separately the exact change from 1/p+1/q=1/2 (three regular flat tilings) to 1/p+1/q>1/2 (five regular convex types). The two threes and fives describe different invariants, not identifications of Petersen spokes with solids.

There is also a literal 3-to-5 perspective count inside the arithmetic crop: the ordered boundary diagonal i+j=2u has three positions at u=1 and five at u=2, in coordinates i=R+u−x, j=R+u−y. Reflection pairs positions giving the same physical product. Thus three or five *views* by themselves are not three or five independent votes. The two-fault table above is where the independence and locator budgets are both counted, rather than assumed from a matching number.

Archive bridges: [marked ramified precision](https://github.com/eliottcassidy2000/math/commit/7b8787b0eae60110eb4879d02ce655249e1165bd) keeps the active digit rather than flattening it; [joint Kummer comparison](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) motivates testing a joint boundary instead of independent marginal selectors; the [Petersen/Bott comparison](https://github.com/eliottcassidy2000/math/commit/8ee13e71f68aed5d2cf78c50dd4e42897061bfed) distinguishes a lifted geometric clock from the marked integer read needed to price it. This is a fault and aperture theorem for the finite merger family, not a descent proof.
