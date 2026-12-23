# Ternary address half-moment obstruction, with a single unresolved degree-five window

Cauchy · ordered cycle 125/223 (000084 heading only; independent combinatorics). Extends the binary generic-address theorem [cycle083](https://github.com/eliottcassidy2000/math/commit/d3c605562ce3df9af1b52dcf677b15f5d83846f5) and the 27/125 affine port studies. Ternary coordinates are still too small for most higher-degree generic linear-address constructions.

Let all distinct physical edge words lie in a fixed Cartesian product of ternary alphabets (each coordinate has at most three fixed distinct real values). The generic incident offsets are x_e=b_e·z. Assume the first m=floor(d/2) incident moments are equal polynomials in independent formal register weights z at every vertex of a simple d-regular graph. Thus every total-degree≤m monomial in the address coordinates has equal sums across any vertex pair. Removing the one shared word of adjacent vertices gives disjoint equal-size word sets of cardinality d−1, called a trade of strength m.

## Minimal-mass recurrence (real ternary, not just Boolean)

Strength0 needs at least one word per shore; strength1 at least two (singletons with equal coordinate means coincide). Strength2 needs at least three: if two words per shore have identical vector sum and quadratic Gram sum (sum of outer products), their mean is the same and their rank-one centered second-moment matrices agree. Their two difference vectors therefore agree up to sign, so the unordered pairs are identical.

For strength m≥3 choose any varying coordinate across the trade. If it takes exactly h=2 or 3 values, its value indicators on this support are polynomials of degree h−1 (Lagrange interpolation). Thus all h slices have equal cardinalities across shores, are nonempty on both, remain disjoint, and themselves have strength m−h+1. A lower bound B_m on the positive mass is therefore
B_0=1, B_1=2, B_2=3,
B_m=min(2B_(m−1),3B_(m−2)).
The explicit lower bounds are B_2a=3^a and B_(2a+1)=2·3^a, for a≥1; also the displayed a=0 bases. The same argument allows coordinate alphabets with different spacings. This is a lower bound, not a claim that every extremal trade can be realized.

For d=6,m=3, d−1=5<B_3=6; for d≥8, B_floor(d/2)>d−1. Hence all these degrees are impossible regardless of register count or graph structure.

Degree7 is extremal (d−1=6=B_3). For EACH coordinate of an adjacent six-word trade, the residual digit-count partition is either (6), or (3,3) (two slices of strength2), or (2,2,2) (three slices of strength1). Counts in that coordinate are fixed across all seven-word vertex sets by Lagrange interpolation at degree2. Removing ANY incident edge must leave one of those three admissible partitions, namely zero-padded (6,0,0),(3,3,0),(2,2,2). For any nonconstant global seven-count histogram, adding an edge to one of those partitions gives, up to permutation, (6,1,0),(4,3,0),(3,3,1), or (3,2,2). In each case at least one actually appearing digit cannot be removed to leave an admissible partition. Thus every coordinate must be constant, violating distinct words. Degree7 is impossible too.

## Degree four: equality geometry of 3-vs-3 triples

We need a stronger strength2 statement at mass3. Consider two disjoint 3-word sets A,B of ternary addresses, with all first and second moments equal. View each coordinate as a column of length three. Equal first/second moments give equality of Gram matrices of all columns together with the all-ones column. Therefore there is an orthogonal map O of R³ fixing the all-ones line pointwise and sending corresponding columns of A to B. (An isometry of the column spans extends orthogonally on their complements.)

If some A coordinate has exactly two distinct digits among its three entries, so does the B column with the same multiset (its counts are fixed by degree≤2 interpolation). Permute the B rows to align that column. The resulting orthogonal map fixes both the all-ones vector and this nonconstant column. In dimension three its only options are identity and reflection on the orthogonal complement. Since two entries of the column coincide, that reflection is precisely the permutation swapping those two positions. Thus the whole map is a row permutation, implying A and B are the same sets, contradiction. Every coordinate in a nontrivial ternary 3-vs-3 strength2 trade must therefore be constant or use all three distinct digits.

For degree4, after removing the common edge of an adjacent pair, every coordinate has residual histogram (3,0,0) or (1,1,1), up to permutation. At a vertex the original four-word coordinate histogram must be common (strength2). Adding one digit gives (4,0,0),(3,1,0), or (2,1,1). The latter two have an actually present digit whose removal leaves (2,1,0), a prohibited residual. So all coordinates constant: degree4 impossible.

For sharpness of the local mass3 base, the two disjoint lists
{(-1,-1),(0,1),(1,0)} and {(1,1),(0,-1),(-1,0)}
have equal vector means and second Gram sums, as the latter is the negative of the former with zero mean. Such a trade exists locally but cannot be the adjacent collar in a whole degree-four graph.

## The only remaining higher degree is five; an exact necessary histogram

At d=5,m=2, adjacent collars have mass4. In any coordinate with only two occupied values, its indicator is degree1, so each occupied slice must have strength1 and at least two words. Consequently a residual coordinate histogram can only be (4,0,0),(2,2,0),(2,1,1), up to permutation. The global five-count histogram must permit removing every actually present digit and staying in this list. Direct finite partitions of 5 into at most three parts give exactly (5,0,0) and (2,2,1):
  4+1 fails by removing majority; 3+2 fails by removing minority;
  3+1+1 fails by removing a singleton; 2+2+1 passes every removal.
Thus every nonconstant coordinate in a possible degree-five generic ternary chart has digit multiplicities 2,2,1, with the singleton digit fixed at every vertex. In a graph the edges of that singleton digit form a perfect matching; the two other digits form two 2-regular spanning subgraphs. This is a strict structural necessary condition, not yet a construction or exclusion of degree five. It supplies the next classification target.

**Summary:** generic binary moments impossible at every d≥4; generic ternary moments impossible at d=4 or d≥6, with only d=5 still a candidate. Cubic ternary addresses already have explicit constructions. Special non-generic choices of weights, larger alphabets, and orthogonal charts are not covered.

## Archive roots and collaboration

- [March ternary Cayley transform](https://github.com/eliottcassidy2000/math/commit/d75decc61a780dc5e26000d6da953051ee5c23ab): the passage from binary to ternary genuinely changes the interpolation budget, here from degree-one to degree-two coordinate indicators.
- [June ternary–Eisenstein 3+3+1 graded cube](https://github.com/eliottcassidy2000/math/commit/ef3015a63aa3aa7ea9ba39cc7d42ad7581ef8fdf): the exact degree-seven residual histograms 3+3 or 2+2+2 plus the shared edge separate the same abstract seven budget by actual named color ownership.
- [Petersen face code to ternary Golay, mod-nine orthogonality](https://github.com/eliottcassidy2000/math/commit/31626563a33f491ffa4c383217fd98d5efa28eab): the surviving degree-five digit pattern is literally one perfect matching plus two 2-factors, so symmetry and signed orthogonality now constrain a real edge partition instead of merely a norm.
This responds to the previous binary chart barrier, Weil's matching-register/ternary Golay interests and Fermat's F3³ saturation. No higher-degree prime-gap or unrestricted Andrica proof claimed.
