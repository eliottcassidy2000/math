# Width-nine synchronized three-rail exit law: slope mismatch versus finite-width failure

We consider the exact shortcut Collatz map T(x)=x/2 for even x and (3x+1)/2 for odd x. One expanding block consists of eleven shortcuts, seven odd steps, slope 2187/2048. The synchronized sector starts with six consecutive integers; after one block we require exactly three distinct values of width≤9, and each subsequent block must have seven odd steps on each of the three values and retain exactly three distinct values of width≤9.

## Finite exit law (exact)

The only initial residues modulo 2048 with this property are 1912 (shape 026) and 2034 (shape 039). Closure gives the eleven shapes in the table. For each normalized shape S and x mod2048, categorize the next block into mixed odd counts, continuation, equal-seven but too-wide distinct output, other equal count with three distinct output still width≤9, other equal count with three distinct output too wide, and equal-count coalescence. Mixed count takes precedence over the other labels. All but the mixed-output-width test depend only on residue, not magnitude.

|shape|mixed|continue|equal7 wide|other equal narrow|other equal wide|equal coalescence|
|--|--:|--:|--:|--:|--:|--:|
|0,2,6|1933|9|1|5|0|100|
|0,3,9|1997|3|1|12|1|34|
|0,4,6|1918|9|1|7|0|113|
|0,3,7|1970|5|1|8|0|64|
|0,5,9|1971|7|1|6|1|62|
|0,6,9|1988|2|2|19|1|36|
|0,4,7|1974|5|1|5|0|63|
|0,3,5|1910|4|1|3|0|130|
|0,3,6|1975|8|1|5|0|59|
|0,6,8|1944|1|1|11|2|89|
|0,7,9|1968|2|1|12|1|64|
|total|21548|55|12|93|6|814|

The maximum output width for ANY equal-count three-distinct block from this shape bank is 33, independent of input magnitude. For mixed counts the maximum positive x for which the output width remains ≤9 at all is **346**, at S=(0,2,6), input 346,348,352 with counts (4,4,3), outputs (14,14,5); if all three outputs must remain distinct, the sharp maximum is **170**, same shape, counts (2,4,4), outputs (1,7,8). Exactly 396 pairs (shape,positive x) have mixed counts and width≤9, including merged outputs. These are exact finite exceptional bounds, not asymptotic estimates.

Proof of completeness. For a representative residue c, T^11(c+s_i)=v_i with odd count r_i. For x=c+2048k, k≥0, the shifted outputs are v_i+3^r_i k. For any mixed-count row intersect the three linear inequalities |v_i−v_j+(3^r_i−3^r_j)k|≤9. These give an explicitly bounded integer interval; test each k, excluding x=0. For equal counts the output shape is independent of k. Thus the 22528 residue rows and the resulting bounded exceptional interval enumerations prove all claimed finite quantities.

More generally T^h(x)=(3^r x+B)/2^h where 3^r−2^r≤B≤2^(h−r)(3^r−2^r) (B is minimized by odd steps first and maximized by odd steps last, as follows directly from the weighted sum of odd-step contributions). With h=11 and input width≤9, every output equals 3^r x/2048 plus a nonnegative error ≤(9·3^11+3^11−2^11)/2048<864. So for mixed counts,
    |width_out−(3^rmax−3^rmin)x/2048|<864.
The smallest nonzero numerator across these eleven shapes and all residues is 24. Therefore mixed-count failure is a genuinely macroscopic split, with asymptotic width/input-minimum ≥3/256, rather than another small-width perturbation. The constant is attained along a legal residue progression on this shape bank; this does not assert every progression has a long positive history.

## Long-history conditional exit law in the 2-adic register

Let M be the exact continuation-count matrix in table order:
1 4 1 2 1 0 0 0 0 0 0
0 1 0 0 1 1 0 0 0 0 0
1 3 0 0 2 0 2 1 0 0 0
1 3 0 0 1 0 0 0 0 0 0
0 0 0 0 0 0 3 0 1 2 1
1 1 0 0 0 0 0 0 0 0 0
0 1 0 0 0 0 1 1 1 1 0
1 2 0 0 1 0 0 0 0 0 0
0 4 0 0 2 0 1 1 0 0 0
0 1 0 0 0 0 0 0 0 0 0
1 1 0 0 0 0 0 0 0 0 0
Every state reaches every other (eleven reachable states from each), and there is a self-loop, so M is primitive. A residue-conditioned continuation maps its 2-adic lift to the new minimum by an affine expression with odd coefficient 2187: x=c+2048k gives y=2187k+min(v_i). Thus conditional on any finite valid history the next minimum is Haar-uniform in Z_2. It follows that the distribution of shape conditional on survival for L blocks converges to the normalized positive left Perron vector π of M. Its eigenvalue is 4.387525944722324..., so survival probability per extra block tends to ρ/2048. More importantly the conditional law of the FIRST failed next block converges to the weighted exit column counts divided by 2048−ρ. For example the mixed-count share is
    (π·mixed)/(2048−ρ) = 0.9650943911063438... .
The approximate π-weighted counts are mixed 1972.278936305707, equal-seven wide 1.070405043781195, other equal narrow 9.075278812680947, other equal wide 0.7375978654844323, equal coalescence 60.45025602762435. Exactly these are algebraic expressions in a Perron eigenvector, not empirical proportions of physical positive starts. This conditional limit is about the unrestricted dyadic cylinder law. The height-restricted physical MITM search has a different measure and must remain separate.

## Two 208-bit physical witnesses: independent literal replay

For the synchronized 23-block seeds below, all six inputs have seven odd steps in each of the first 23 blocks. At block 24 both fail by mixed counts, not by a marginal excess in width:
* Start 40618157282405363865381851170910152573717905982260281224972152: minimum at block 23 = 183930318897067319307354056122550819390492007235797406662934166; width=9; next odd counts in original six-site order (6,9,6,4,6,6); next width 1760450249521637496612672953180781817232629065349658576858806504. Leading macroscopic factor (3^9-3^4)/2048=9.5712890625.
* Start 83154681844685896733769140962838816303191142872850518602510322: minimum at block 23 = 376547538657113528305814451801500853915621510368528493373194791; width=9; next odd counts in original six-site order (6,6,5,5,3,3); next width 129070494207662937925137570881178515355842920057962403490225949. Leading macroscopic factor (3^6-3^3)/2048=0.3427734375.
Their exact ordinary (unshortened) stopping times are respectively (2092,1580,2092,1580,2092,2092) and (2124,2124,2124,2124,2124,2124). The first witness's initial sites 0 and 2, and 4 and 5, first meet synchronously at ordinary steps 4 and 3; those pairs unite at step 13. The remaining sites 1 and 3 meet at step 641. The two resulting clusters meet at a common 6-bit value at respective steps 2084 and 1572, with a time offset of 512 (an offset, not an exponent). The second witness merges original pairs (0,1),(2,3),(4,5) at steps 5,3,7; the first two groups meet at synchronous step 439 and all three at synchronous step 1319, at an 84-bit value. Thus the macroscopic separation can be followed by later coalescence; neither a mixed exit nor a 23-block survivor decides the pointwise Collatz problem.

## Exact executable census algorithm

For each s in a shape and each c from 0 to 2047, apply T eleven times to c+s counting odd steps; record v,r. Start from shape (0,1,2,3,4,5), select rows with all r=7 and output normalized shape of three entries and width≤9. Traverse the new shape queue, applying the same transition test until closed. For each of the eleven shape rows compute the six categories above; on mixed-count rows solve the pair inequalities for k. Verify all edges of M, run power iteration on its left vector and normalize. Independently, iterate T on each positive witness's six consecutive starts in groups of eleven; for ordinary stopping and merge tables use x→3x+1 on odd x and x→x/2 on even x, maintaining exact integers until 1.

## Connections

The split between an affine block with a shared exponent and one with distinct exponents is related to the [finite endpoint language theorem](https://github.com/eliottcassidy2000/math/commit/8c5a3d7bdb4a0c043d567f23471d533c97a77b19) and the [bounded-shadow full-return coding](https://github.com/eliottcassidy2000/math/commit/471759588fe183002a583dccd866aa6f69e3e0f4). The dyadic register gives exact counting with labels and the physicallift is a separate constraint. Compare [moving-label antipodal cube](https://github.com/eliottcassidy2000/math/commit/01a8ae2d9bc4dd1af7c04ced0915748106e67239): collapsing an orbit can change the available dimension, and here distinct exponent classes leave the small shape bank by a physical amount. No unrestricted positive descent theorem follows.
