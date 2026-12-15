# Two versus three reads at a Project 11 last-lift rank cover

Fix the old two-plane. An unknown last lift is a matrix X=(x,y) in M₂(F_q), with columns x,y. Choose a center C from a preinstalled finite bank such that rank(X−C)≤1. Each read is one F_q-linear scalar of X. Read coefficients may depend on earlier replies in the adaptive model. The exact budget thresholds are:

| Query model | Smallest bank sufficient |
|---|---:|
| One read | Impossible |
| Two adaptive reads | q² |
| Three fixed linear reads | q² |
| Three adaptive reads | At most 2q−1; exactly 3,5,7 for q=2,3,4 |

The small-field lower bounds in the last row are the [static covering lower bounds](https://github.com/eliottcassidy2000/math/blob/651f8bac139c07b89ce6bfe8efc0bf1e2c247d23/research/ramanujan_project11_two_by_two_rank_cover_ternary_quaternary.md). The table does not presume larger-field covering numbers.

## Lower bound for two adaptive queries, including characteristic two

Let Q=det and B its nondegenerate polarization. On a leaf X₀+V read as center C, Q(X₀+v−C)=0 for every v∈V. The mixed difference with increments v,w gives B(v,w)=0, so dim V≤2. This alone rules out a single read. In a depth-two tree, every nonempty leaf thus has dimension exactly two; V=V⊥. Two leaves in one first-answer branch are parallel (the second form is chosen before the second reply), so a given center can serve at most one: for the same center, their base points differ by V⊥=V, from the first differences
\[
 B(X₀-C,v)=-Q(v).
\]
Nor can a center serve two different first-answer branches: write the first linear functional as B(w,·), so w∈V in every leaf. For a fixed center the first answer must be B(w,C)−Q(w), from the very same first difference. There are q² leaves and they must all name different centers. No assumption that an affine singular plane contains zero is needed (that assumption would be false over F₂). For the upper bound, read x and use center (x,0).

## Fixed third query does not reduce the bank

Fixed probes leave one nonzero free direction D. If q>2, comparing the determinant along X+F_q D forces Q(D)=0, by the degree-two polynomial test. The same conclusion suffices for the rank-one case at q=2. Move D to E₂₂ and write matrices as (a,b;c,d). A center covers the entire line only if a=a_C and either b=b_C or c=c_C. At each a, the (b,c) grid must be covered by rows and columns specified by the centers with a_C=a; at least q centers are necessary, since fewer leave both an uncovered row and an uncovered column. This gives q².

The one remaining case is q=2 and D invertible. Normalize D to I. An eligible line has Q(X−C)=Q(X+I−C)=0, hence tr(X−C)=1. There are four lines in each of the two trace strata. In a center's allowed stratum it covers exactly three: the six trace-one rank-one matrices come in pairs X,X+I (choose an ordered pair of distinct eigenlines in the three-point projective line). Thus each stratum needs two centers, giving four again.

## The adaptive chart on the same small bank

Fix two nonparallel lines through 0 in the y-plane. Install (0,b) for b in their union. Use the first two queries to read x. If x=0 all centers are valid. Otherwise choose the final query to be a nonzero linear functional ℓ_x with kernel span(x). Choose b in the union with ℓ_x b=ℓ_x y, which is possible since at least one line is transverse to the kernel. Then y−b lies in span(x). The final query follows the actual column while the bank and all old labels stay fixed. For example, in physical coordinates read x=(a,b), then use the mixed comparison a d−b c on y=(c,d), rather than reading both c and d.

The [replay](https://github.com/eliottcassidy2000/math/blob/72e21fbdbe6e7edc3fb0b1494101abd8bafe631a/research/replays/project11_rank_cover_scalar_reads.js) checks 45 translated binary covering banks (no fixed three-read or adaptive two-read solution) and 2,167,452 nonzero-column inputs across prime fields through 31. Compare the [calibrated return-matching read budget](https://github.com/eliottcassidy2000/math/commit/bdfbe64867a61e1868a489bae1087e4090436341) and [fresh one-error zero test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ed8ac5d27ac38f57a85ee16486e8cfe9dea6aa45/notes/project11-fresh-linear-zero-tests-binary-and-nonbinary.md): this question asks for a bank label valid on the whole transcript fiber, not exact reconstruction or a zero verdict. All conclusions are local to the last-lift clock and do not identify the global source-selected integral repair.
