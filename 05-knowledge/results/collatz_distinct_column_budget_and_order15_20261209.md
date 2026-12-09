# Distinct-column stopping budgets, and the marked order-15 matrix

**Status:** exact finite-scale row and distinct-column counts, a no-go example for broad Gram summaries, and an incidence model on the earlier 15 torsion labels. Not a proof that every stabilized positive Collatz address descends.

This extends the [affine caps and stabilized addresses](collatz_affine_height_survivor_cones_20261209/README.md), the [tensor-resolution and reciprocal-height budget](collatz_tensor_resolution_and_height_budget_20261209.md), and the [binary matrices beyond tournaments](odd_binary_matrix_defect_polygon_20261130/README.md). An address is called stabilized here when the least positive representatives of its successive dyadic cylinders eventually equal a fixed integer n. It crosses the actual budget at a prefix w precisely when n exceeds the cap H(w) from the affine height note, i.e. an iterate is strictly below n. The universal statement for n>1 is the first-descent formulation of Collatz (see [Lagarias](https://arxiv.org/abs/2111.02635)). It cannot be inferred by replacing those addresses by ordinary Haar samples.

## 1. Distinct columns are exterior information

Use the shortcut map T(x)=x/2 for even x and (3x+1)/2 for odd x. A finite landing table has a row at each seed x and a marked 1 at actual output T^k(x), keeping the delay k fixed. Rows and columns can be embedded as disjoint labelled subsets of a bigger square adjacency matrix. It is a binary matrix; a tournament is a special case of a binary square adjacency matrix with A_ij+A_ji=1 at every pair of distinct labels. No tournament identities follow for arbitrary landing tables.

Keep only columns y≥N and call the resulting table M. For rows of one nonrepeating orbit, the fixed-delay outputs are distinct (same outputs at distinct times would repeat an orbit point). If that tail never drops below N, the Gram matrix MM^T restricted to those rows is exactly the identity. For any candidate set of rows its Gram determinant is 1 precisely when all outputs survive and are distinct; it is 0 otherwise. This determinant or exterior-power test is the appropriate tensor statistic, not the mean of row outputs. In particular the number of those orbit visits is at most rank(M), which equals the number of active upper columns. A weighted height version for any nonnegative row weight w(x) is

    sum_(selected orbit rows) w(x)
      ≤ sum_(active upper outputs y) max_(x:T^k(x)=y) w(x).

This prices reciprocal-height slots without counting the same landing column twice. With variable delays the same time index can be hit by several rows, so column injectivity cannot be asserted unless scheduling prevents those coincidences.

## 2. A literal four-step gain on each dyadic shell

For integers N=16L, range over x in [N,2N). Let N=9Q+r with 0≤r<9. Then the exact numbers of surviving **rows** and distinct upper **columns** at k=4 are

    rows    = 17L−6Q − count_(multiset {1,2,2,4,8,8})[offset < r],
    columns = 13L−4Q − count_(set {1,2,4,8})[offset < r].

Derivation: write x=16t+u with L≤t<2L, 0≤u<16. On its parity word, T^4(x)=3^s t+y_u, where s counts the odd steps and y_u=T^4(u). The zeroth and first odd-count groups land below N. The s=2 group has offsets {1,2,2,4,8,8}. It survives at t≥Q+1_(y_u<r). Equal offsets really do land in the same column in this group. The four s=3 words have offsets 13,17,20,26 and the one s=4 word has offset 80; these five groups of residue columns all survive and contribute 5L, with all s=3 residues different modulo 27. The output intervals of the s=2,3,4 groups are disjoint (including the intercepts). The formula applies to every full dyadic shell N=2^m for m≥4; the small correction cycles with N mod 9. For N divisible by 144 there are no rounding terms.

Thus 29/48+O(1/N) of rows go below the shell in four steps (more than half), leaving 19N/48+O(1) upper rows. The upper column capacity is only **53N/144+O(1)**, smaller by N/36+O(1). This is a genuine use of the distinct-column idea on native Collatz, not a fabricated graph. For example at N=720 the 285 surviving rows have only 265 distinct output columns.

### General window

For horizon k let c_(k,s) count distinct T^k(u) modulo 3^s among 0≤u<2^k whose k-bit word has s odd steps; A_(k,s) is the ordinary row count binom(k,s). Then, whenever N≥2^(k+1), the exact leading column formula on [N,2N) is

    upper columns =
      (N/2^k) sum_(s=0)^k c_(k,s) [2−max(1,2^k/3^s)]_+
      + O(sum_s c_(k,s)).

There is a parallel row formula with A_(k,s) replacing c_(k,s). To see the uniform remainder, a fixed parity word is x=u+2^k t and produces T^k(u)+3^s t. Its affine intercept B is at most (3/2)^s−1: swapping an adjacent odd-then-even pair to even-then-odd increases the intercept without changing the slope, so moving all odd bits to the end maximizes it. The images of that word on the row shell are one residue progression inside the ideal band [λN,2λN), λ=3^s/2^k, up to O(3^s) at each end (also after the cutoff y≥N). All words in one output residue fill the same ideal progression up to O(1) exceptions. Distinct s bands cannot overlap under N≥2^(k+1): actual outputs in a band lie between λN and 2λN+B, with B≤λ2^k≤λN/2, whereas the next band starts at 3λN. This proves the error bound. At larger k an improved arithmetic bound for the residue counts c, and control of the endpoint errors, are concrete targets. Even a very small upper-column count need not exclude one row.

## 3. Why the budget cannot close from those summaries alone

Here are two maps of the positive integers with the same native-shaped summary data at every shell, in which the conclusions differ. For \(j≥3\), in the shell [2^j,2^(j+1)) choose three odd addresses

    r_j=2^j+1, s_j=2^j+1+2^(j−2), z_j=2^j+1+2^(j−1).

For both maps send every n other than the r_j,s_j to 1, with 1 fixed. In map A send r_j→r_(j+1), s_j→z_(j+1). In map B swap those two outputs for every j. Every large shell has exactly two upper rows, and their two distinct upper columns are the same in the two maps. Both the row and column Grams of the one-step tables coincide: globally the only multiple-image column is 1, which receives exactly the same rows, and all other occupied columns have one row. All the special addresses agree modulo 2^(j−2), so fixed low-bit observations eventually also agree. A has the nonrepeating infinite spine r_3,r_4,…, with distinct columns; in B every seed eventually reaches 1 (even r_j goes straight to z_(j+1), which goes to 1). Neither map is Collatz. This only disproves the proposed inference from lower-half predominance and distinct-column geometry, and even from both one-step Grams with those margins.

A missing ingredient is a *label-sensitive transition at changing scales*: one needs to rule out an infinite compatible choice of the surviving columns for a fixed positive address. A phase-sensitive product of landing tables (or the earlier exact affine envelope) can retain the stitching lost here. Global injection across **all rows** would change the conclusion, but Collatz has injection only along a single nonrepeating orbit; putting global injection into the proof would discard actual collisions such as those in Section 2. The height-slot bound and the no-repeat statement do not address a hypothetical nontrivial cycle without additional arguments.

## 4. Order 15 supplies an exact matrix contrast, not a Collatz proof

Mazur's theorem affords fifteen rational torsion **types**, not a rational cyclic group of order 15; compare [Mazur's paper](https://www.math.columbia.edu/~goldfeld/Mazur-Goldfeld1978.pdf). Separately the [Ogg supersingular rationality list](https://celebratio.org/Ogg_AP/article/1157/) has fifteen primes. Use the prior [Ogg/torsion cut compression](cube_ogg_torsion_cut_code_20261203/README.md): the probes at 11,31,41,71 and the even-cyclic bit give fifteen distinct four-bit words missing 0111. XOR the missing vector into the outputs to label the fifteen torsion types by all nonzero vectors of F2^4. It is a marked labelling using the given probes, not an intrinsic bijection with prime labels. There really is a cyclic order-15 group on a [specific finite-field carrier](five_eleven_fifteen_thirtythree_frobenius_and_relays_20261208.md): for y²+y=x³−x² over F9 the point count is 15 and hence the group cyclic. Its Frobenius readouts are different data again.

On the fifteen nonzero four-bit vectors define the binary matrix A_(x,y)=x·y in F2, recording the bit as 0 or 1. Its real Gram is

    A A^T = 4 I + 4 J,

since a nonzero linear form takes value 1 on eight vectors, and two independent ones take value 1 together on four. This is a genuine square matrix outside tournaments, with full real rank 15 and rank 4 over F2. Retain a marked nonzero v and split the columns by v·y: seven lower and eight upper. Exactly one row, x=v, has no lower contact at all. The other fourteen have four lower and four upper contacts. Moreover all eight upper columns can be matched to distinct rows even **without** using the exceptional row: for up to seven selected upper columns a single column already has seven neighbors after removal, and for all eight the union is the entire remaining fourteen rows. Hall's condition holds. Thus abundant lower contacts and a full, highly symmetric Gram still do not compel a matching to spend its upper capacity on any particular row.

The square-sum graph at 15, the fifteen torsion labels, the Ogg list, and this binary incidence matrix retain different marks. What transfers is the distinction between available lower contacts, injective upper choices, and actual labelled continuation. No identification of the incidence matrix with the square-sum path or its 8/9 ports is made.
