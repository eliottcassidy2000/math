# On a five-term parabola progression the three carries certify the whole board

[Shannon's three-carry syndrome](https://github.com/eliottcassidy2000/math/commit/eaa35eb444455738cf6c046586cea13267851634) identifies which four-site deletions of a five-term progression fail. It did not assert that checking the subboards certifies the *full* ten-cell board. In this specific parabola chart it does: **the full five-site absolute-difference board has ten distinct positive entries iff none of its three potentially failing four-site subboards fails**. Consequently its exact limiting pass probability is **25/108**, before any selection of a sparse host or any prime filter.

## Only a small folded triangle remains

Use the chart of the previous two-pattern result: q prime, q≡7 mod 120, X(t)=32qt+[t²]_q, and t,t+d,…,t+4d in the permitted interval with d>0. Let R_i=[(t+id)²]_q. The four leading gaps all exceed 31q. They are distinct since their low digits modulo q are consecutive values 2td+(2i+1)d², i=0,…,3, with nonzero pair differences. No later magnitude exceeds 2q: already the first folded row is formed by taking absolute values of

    R_i−2R_(i+1)+R_(i+2),   i=0,1,2,

and nonnegative absolute differencing never increases the maximum. Dividing by q, the three signed inputs are c+a_i, where c=[2d²]_q/q belongs to (0,1) and a_i lies in {−2,−1,0,1}. Because q is odd and c has denominator q in lowest terms, the three absolute values are distinct iff the three a_i's are distinct. Equality of adjacent signed inputs is a zero of the respective adjacent 4-AP carry; equality of the outside inputs is the zero of the skip-middle carry. Thus any failed subboard forces full-board failure.

## Sufficiency, including all deeper comparisons

For three distinct entries a_i, the six small cells form the full absolute triangle on |c+a_0|, |c+a_1|, |c+a_2|. Reflection c↦1−c, a↦−1−a, and reversal of the three positions reduce its possible ordered input patterns to

    (0,−2,−1), (−2,−1,0), (−2,0,−1),
    (1,−2,−1), (−2,−1,1), (−2,1,−1).

On each open quarter of (0,1), every one of the six cells is affine in c: the first two difference signs can only change at a half-integer, and the sign of their difference can only change at a multiple of 1/4. All intercepts are integers. Slopes have absolute value at most 1 on the input row, 2 on the next row, and 4 on the single final cell. A nonidentically-zero cell or cell difference has a rational zero of denominator at most 6, since there is only one slope-four cell. Therefore neither 17-denominator samples nor the actual prime-denominator c in this chart can hit such an isolated equality.

At the four samples 2/17,6/17,11/17,15/17 every one of the six patterns has six distinct positive cells. This tiny exact check rules out *identities* in each quarter; the denominator argument then rules out any isolated equality in the prime chart. Replay in integers: for each tuple above and each numerator u in {2,6,11,15}, take inputs |u+17a_i|, append the next two absolute differences and their absolute difference, and assert positivity and set size six. The minimum separation is positive in all 24 checks. In particular no extra deeper coincidence is hiding behind the passed subboards.

By the cited syndrome law exactly the zero-failure mass 25/108 passes the full board. Direct enumeration at q=153607 gives 2,789,088 passing boards among 11,517,600 progressions, agreeing exactly with the number whose three four-site tests all pass. This conclusion is for a five-term parameter progression; it does not say that arbitrary five-site configurations are certified by their four-site deletions, and it makes no claim about the leading prime-2 wall.