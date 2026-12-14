# A radial Sierpiński staircase for Gilbreath's hidden-label cooling budget

The useful transfer from the archive is an **exact weighted count on a marked board**, not a claim that knowing the shape or the prime residues proves the conjecture. Geometric lattice counts price addresses; signed Pascal correlations price cooling at those addresses. The two errors can be isolated exactly.

Archive starts: the [period-36 Sierpiński cover and cellular clock](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan_sierpinski_78557_signed_gate_rule90_ternary_register_20261213.md), [Pollock odd circle shells](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/pollock_gauss_circle_gap_spectrum_20261129/README.md), [the disk boundary metagraph](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/gauss_disk_two_metagraphs_20261208/README.md), [marked norm sections for simplex, sphere and cube](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/simplex_sphere_cube_geometry_20261009.md), and [the marked square/triangular transport](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/quarter_traces_matrix_tiling_transport_20261209/SQUARE_AND_PRODUCT.md). The new board uses the [exact hidden-label lane quotient](https://github.com/eliottcassidy2000/math/blob/41303ba9edf0cdede3f2c84c0d3fb2f1eac7e2db/research/heraclitus_gilbreath_hidden_label_exact_tail_and_tiling_majority_20261214.md), not the unmarked tournament quotient. A common numerical count of slots gives no identification of their marked arithmetic transitions.

## 1. Exact center and error on any shape

Hide the first M reversed prime labels, with M a power of two. The contribution to Pascal coefficients is one common free flip per lane u mod M. Choose four aligned banks and let s_0(u),...,s_3(u) be their signs after zero-filling the hidden labels. These signs are known from the older labels, up to the common lane flip. On a set of lanes A, let P_A be the sum of the six pair products and Q_A the sum of the fourfold products, each over A. The guaranteed paid-driver count is exactly

    F(A) = (5|A| - P_A + Q_A)/4.

For one lane put z=Σs_i. Its cost is 2−|z|/2, and the pair and fourfold products are (z²−4)/2 and respectively +1,−1,+1 at |z|=4,2,0. This proves the identity and certifies attainability by the lane flips. For two banks the cost is (1−s_0s_1)/2. If the lower and upper strict triangles of the square are read separately, the retained diagonal must be included to obtain the whole-square count. Folding it away or identifying upper with lower without transporting the same addresses changes the observer. Additional adjacency marks can create tied-run bridge penalties, but the formula here is for the unmarked lane quotient.

With only the aggregate pair moment, the sharp convex lower envelope in real lane proportions is
```
F(A) ≥ max(|A| − P_A/6, |A| − P_A/2).
```
Both supporting lines pass through the strict lane; the first also touches the unanimous lane and the second the tied lane. The possible integrality rounding is separate. At P_A=0, **even all six individual pair moments do not determine the floor**: uniform odd-product columns give every pair moment zero and cost 1 per lane; uniform even-product columns also give every pair moment zero but cost 3/2. Both are literal finite panels by taking each of the eight signs in the parity class once. On the same geometric disk or the same marked staircase with equal repeats, these have identical geometric count and pair statistics.

In a centered lattice disk D_R contained in the address board, put E(R)=|D_R|−πR². Then the exact analogue of separating area and discrepancy in the Gauss circle problem is

    F(D_R) = (5/4)πR² + (5/4)E(R) + (Q_(D_R)−P_(D_R))/4.

A better circle estimate only bounds the middle term. The signed last term is a different arithmetic question; Huxley's [primary discrepancy paper](https://academic.oup.com/plms/article-abstract/87/3/591/1452590) concerns lattice points versus area, not these prime-dependent weights. The same decomposition is valid for a lattice section of a spheroid, a simplex, a cuboid, or a Young staircase with its own main term. No circle exponent is claimed.

## 2. Sierpiński support makes high correlation sometimes cheap

Write an order as high mask v and low lane u. Its sign is a parity read on the Cartesian product of their downsets in the binary subset lattice. For a product of bank signs over a high-mask set B, all repeated taps cancel. The physical support is

    (symmetric difference over v in B of {a : a ⊆ v}) × {b : b ⊆ u}.

If B is a complete bit cuboid with fixed one bits H and independent variable bits J, disjoint from H, its surviving high masks are exactly J ∪ W for W⊆H. For any variable bit absent in a prospective tap, that bit can be chosen two ways and cancels; if present, the choice is forced. Thus the product across the entire four-bank face uses **one** high block (per low Pascal support), but the pair of opposite corners of an r-bit cube uses 2^r−1. Moment order and raw prime-label reading cost are different. This is the literal Sierpiński triangle mechanism, not an analogy to divisibility of k·2^n+1.

For arbitrary even bank count B, the exact symmetric Walsh expansion of f(s)=(B−|Σs_i|)/2 has only even degrees. Its constant is the fair-bit mean. For every specified 2r-subset, r≥1, the coefficient is

    (-1)^r / 2 · Pr(sum of B−2 fair signs = 0)
                    · binom((B−2)/2,r−1) / binom(B−2,2r−2).

Indeed averaging |Σs_i| times the first two signs gives 1 exactly when the remaining sum is zero, and 0 elsewhere. Conditional on that event the remaining signs are equally balanced; their symmetric moments are the coefficients of (1−x²)^((B−2)/2) divided by the binomial multiplicity. Every even degree through B is nonzero. Hence all proper-subset marginals still admit parity-conditioned competitors with different exact costs, even though a high-degree moment may use few physical taps on a face.

## 3. The new board: a Sierpiński staircase with a radial collar

On a binary square with marked lane u=256i+j, 0≤i,j<256, the strict triangle j<i is a Young staircase. Keep only j⊆i to get the Pascal staircase. It has 3^8−2^8=6,305 cells. Intersect it with an annulus around the unsigned corner (0,0); this is the **radial Sierpiński staircase**. Neither a smooth disk site count nor the full fractal cardinality determines its paid minority mass, but the same exact pair/fourfold observer prices the intersection.

At prime 7,754,081 hide the newest 65,536 labels. Use the highest four aligned banks (orders 262,144 to 524,287); for two banks use the highest two. Center (x,y)=(i−128,j−128) except in the explicit unsigned rows. The table records exact floors on the selected lanes, not a claim that they constitute the entire moving tail:

| Address shape | Lanes | Pair P | Fourfold Q | Four-bank floor | Two-bank floor |
|---|---:|---:|---:|---:|---:|
| square | 65536 | 96 | -208 | 81844 | 32712 |
| upperYoung | 32640 | 4 | 60 | 40814 | 16330 |
| disk | 50617 | -118 | -107 | 63274 | 25303 |
| spheroidSection | 25309 | 252 | 7 | 31575 | 12587 |
| simplex | 4160 | 62 | -46 | 5173 | 2099 |
| cuboid | 24257 | 78 | 9 | 30304 | 12095 |
| annulus | 19200 | -52 | -20 | 24008 | 9638 |
| Sierpiński staircase (unsigned) | 6305 | -84 | -53 | 7889 | 3178 |
| Sierpiński disk wedge ≤255 (unsigned) | 4505 | 2 | -83 | 5610 | 2265 |
| Sierpiński annular collar (unsigned) | 3001 | 46 | -55 | 3726 | 1552 |

The centered cuts are: strict upper triangle x<y, disk x²+y²≤127², spheroid section 4x²+y²≤127², simplex x,y≥0 and x+2y≤127, cuboid |x|≤63 and |y|≤95, annulus 100²<x²+y²≤127². The unsigned collar uses 128²<i²+j²≤255². To reproduce: sieve odd prime labels through 7,754,081, reverse, zero the first 65,536, and apply the standard in-place subset XOR (high half XOR low half in each bit dimension). Query the four bits at orders 4M+u,5M+u,6M+u,7M+u. A column with h ones contributes ((4−2h)²−4)/2 to P, (−1)^h to Q, min(h,4−h) to the four-bank floor, and the XOR of the last two bits to the two-bank floor. Every displayed row was checked by direct minority counts and by the formula.

## 4. A sharp countertest for the arithmetic Sierpiński cover

The [primary covering-system paper of Filaseta, Finch and Kozek](https://people.math.sc.edu/filaseta/papers/SierpinskiEtCoPap5.pdf) and the repository's period-36 proof record Selfridge's divisor cover for K=78,557. Its seven exponent residues r mod d, in prime order 3,5,7,13,19,37,73, are

    0 mod 2; 1 mod 4; 1 mod 3; 11 mod 12; 15 mod 18; 27 mod 36; 3 mod 9.

Direct modular multiplication verifies all residues; modulo 36 there are 23 singly covered addresses and 13 doubly covered, no gaps. **The same fixed divisor bank is compatible with every prescribed dyadic sign tape.** Fix e≥2, choose arbitrary odd residues r_n mod 2^e represented in [1,2^e−1], and take
```
a_n = r_n (K·2^(E+sn)+1),    E≥e, s≥e.
```
All terms remain divisible by the fixed bank and are larger than its primes. They realize exactly r_n mod 2^e. They are strictly increasing because K·2^(E+s(n+1))+1 > (2^e−1)(K·2^(E+sn)+1). A finite starting prime prefix can be left unchanged by taking E sufficiently large. Thus a finite arithmetic divisor cover alone cannot force any binary Sierpiński lane statistic, even for strictly increasing covered integers. This is a synthetic composite control and does not contradict possible prime-specific covering arguments. The reusable idea from the Sierpiński number is to certify **address coverage**; the missing proof is to show genuine consecutive-prime correlations fund the actual last-hot tail.

## Scope

This gives exact filters and countertests for a geometric proof route: a shared lane address, a geometric lattice term, and a correctly priced signed correction. It proves neither Gilbreath nor any stronger Gauss circle bound. A viable next analytic target is the signed correction on a band selected by the *actual* last-hot address while the number of hidden recent labels grows.
