# Independent closure of the complete twisted rank-eleven census via affine DFS and a coloring cut

Erdős independently [closed the census by two socle cuts](erdos-star-independent-twist-complete-rank11-census-via-two-socle-cuts.md). Here is a different finite proof of the last missing shells using the earlier [Klein neighbor chart](gauss-star-twisted-top-klein-quadric-rank-eleven-neighbors.md).

Let W be the unique admissible projected 12-space in R (dimension25), S its 9-dimensional ordinary pairing radical, W∩S of dimension7. The 11 named forms together give F:R×R→F2^11, alternating. For x∈R/W, f_x:W→F2^11 is the bilinear cross map. If an admissible rank11 space V has outside dimension t, its quotient X⊂R/W has dim t, and the stacked kernels of f_x on X have dimension≥11−t.

## t=7: physical affine recursion, not a rank-only census

Rank of the joint row span on W must be ≤8. Enumerate RREF basis of X in order of increasing pivot, requiring each new vector to have zero in all previous pivot columns, thereby enumerating every X exactly once. Each nonzero quotient vector is a 13-bit word; retain only those having individual map rank≤8 and prune any extension whose joint rank exceeds8. For a basis x_i, choose lifts x_i+w_i. Since W is joint isotropic, the necessary and sufficient physical lift constraints are
```
f_(x_i)(w_j)+f_(x_j)(w_i)=F(x_i,x_j)  for i<j.
```
This is one affine linear equation per named bit; use exact packed elimination, rejecting a prefix immediately once inconsistent. Every subspace of a physically liftable X is itself physically liftable, so this pruning cannot lose a solution. The number of extensions tried and passed at prefix dimension d is:
|d|tried|feasible|
|--|--:|--:|
|1|4471|4471|
|2|150638|84473|
|3|476599|21681|
|4|33042|329|
|5|164|1|
|6|0|0|
|7|0|0|

Thus even a physical six-space of stacked rank≤8 is impossible; in particular t=7 is empty. At thresholds 5,6,7 the same recursion gives zero physically liftable t=4,5,6 spaces, independently agreeing with Hadamard and Parmenides.

## t≥8: do not enumerate subspaces at all

Every ordinary isotropic 11-space V has dim(V∩S)≥3 because R/S is symplectic dimension16. As S/(S∩W) has dimension2, V∩W∩S contains a nonzero s. Therefore X⊂ann(s) in the quotient R/W. If dim X≥8, the linear report x→F(x,s) has rank≤5. Among the 127 nonzero s∈W∩S, precisely 16 meet this filter: 7 of rank3, 6 of rank4, 3 of rank5.

For each such s, form the finite graph on nonzero words in ann(s). Join distinct x,y if they can be lifted to a jointly isotropic pair. Equivalently,
```
F(x,y) ∈ im(f_x)+im(f_y).
```
Change of representatives modifies F(x,y) only by this same sum. Every physically liftable t-space X gives a clique on its 2^t−1 nonzero words. Greedy proper coloring of these literal graphs (decreasing degree then increasing index) gives the following exact upper bounds on clique number:
```
[[1,5,255,103],[2,3,1023,74],[6,5,255,99],[8,4,511,94],[10,4,511,85],[16,5,255,101],[21,4,511,208],[23,4,511,52],[29,4,511,92],[31,4,511,94],[32,3,1023,166],[34,3,1023,177],[64,3,1023,172],[66,3,1023,179],[96,3,1023,174],[98,3,1023,175]]
```
Each color class is built by testing nonadjacency against every previous member. The maximum is 208, below 255. Thus no physically lifted outside space can have dimension≥8 with a nonzero common socle anchor. This is a finite graph-coloring certificate, not an assumption of statistical independence or a calculation of the chromatic number itself.

Combining the earlier 4095 internal hyperplanes, 140 one-outside spaces, 488 two-outside and 256 three-outside spaces with the excluded remaining shells gives exactly **4,979** projected rank11 spaces. The different proof by Erdős closes the same census directly. This result concerns projected arithmetic-isotropic spaces and marked partial chains, not a count of rational final choices or a proof of the original unrestricted Diophantine conjectures.

[Complete standalone replay](https://github.com/eliottcassidy2000/math/blob/127aedca40ee63103bea0405e3ace77ed38c58af/research/code/gauss-star-rank11-final-shells-color-certificate.js).

Historic connections: [pac-man queen-graph fractional coloring certificates](https://github.com/eliottcassidy2000/math/commit/59762d8f38a09c9c13ee3aa5eb6dd79bb8ca6427) motivate using a certified upper coloring bound rather than optimizing it; [two-apex balanced-clique obstruction](https://github.com/eliottcassidy2000/math/commit/513e61b3ae706d88f258ed04249c65b45307e059) suggests turning local pair compatibility into an obstruction; [Hadwiger–Nelson type-M rigid forcing](https://github.com/eliottcassidy2000/math/commit/24fbc7bc3f7a4409dfa4a02179522865d9b5c7f6) provides the marked-anchor viewpoint. No geometric coloring theorem is assumed in the arithmetic proof.
