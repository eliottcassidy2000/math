# The integral two-set projection excludes 775–777 survivors at 51 moves

For an assumed degree-57 diameter-two Moore graph, the [two-set spectral screen](https://github.com/eliottcassidy2000/abstract-structures/blob/de1e669c7d8b67b17b485d521d0a7b0de6f15489/abstract-concepts/moore57-two-set-spectrum-and-51-pin-overlap-profile.md) leaves a putative 51-pin repair only if all pins are moved, the survivor count is at most 777, and no vertex shares more than 12 moved neighbors. Keeping the integer-valued coordinates of that same projection excludes **775, 776, and 777**. With the independent [pentagon occupancy floor](https://github.com/eliottcassidy2000/math/blob/87166b479c96505316047a2dd455b1ae567df10f/research/moore-ferrers-pentagon-occupancy-integer-degree-screen.md) this leaves 716–774 survivors at budget 51. The number of pins is still conditionally between 51 and 56; this is not a construction.

## The exact square budget

Let M have the 51 moved centers, F the f survivors, and W the remaining vertices, namely the union of open moved neighborhoods. Set t_w=|N(w)∩M| for w in W, and d_F(v)=|N(v)∩F|. Then

    |W|=3199−f,   sum_W t_w=2907,   sum_W t_w²=5457.

Indeed the first moment is 57*51 and each pair of movers has one common neighbor, adding 51*50 to the second moment. Write S=sum_F d_F(v), which is even. Put B=A+8I−J/50, where B²=15B. The compression to the two indicators gives B inner products

    <M,B M>=51*349/50,  <M,B F>=−51*f/50.

Rather than discard the resulting Schur residual, scale it by 349:

    y = 349 B(1_F+(f/349)1_M)
      = 349(d_F+8·1_F)+f(d_M+8·1_M)−8f·1.

It vanishes on M; on F it is 349(d_F+8)−8f; on W it is 349d_F+f(t_w−8). Its sum is zero. The projector identity gives the exact norm identity, writing V=349(S+8f)−8f²,

    sum_v y_v² = 15*349 V,      sum_(v in F) y_v = V.

Unlike the ordinary PSD inequality V>=0, this keeps the residues of the individual coordinates.

## Integer lower envelopes and replay

For a fixed S let d=floor(S/f) and j=S−df. Convexity on the integer lattice makes the least possible F-side square sum

    L_F=(f−j)[349(d+8)−8f]²+j[349(d+9)−8f]².

On W one has 1<=t_w<=12 and 6<=d_F(w)<=57−t_w. The floor 6 holds because each moved center removes at most one neighbor of w: if the center is adjacent to w only the center itself can be removed in that neighborhood, and otherwise there is a unique common neighbor. Define h_f(t) by minimizing y²−lambda*y for the permitted integer degrees at that t. For each of the three target values f, the quadratic q_f(t) below is a pointwise lower bound for 20 h_f(t). Its coefficients come from interpolation at t=1,5,6; its validity is checked on the twelve permitted integers.

| f | lambda | constant | linear | quadratic |
|---:|---:|---:|---:|---:|
| 775 | -40 | 6649600 | -7285664 | 1206064 |
| 776 | -40 | 6649650 | -7267805 | 1201835 |
| 777 | -60 | 6783360 | -7424896 | 1229056 |

Sum q_f using the three exact W moments. Write that sum Q_f. Since sum_W y_w=−V, the projection requires

    20(15*349 V−L_F+lambda V)−Q_f >= 0.

Use even S and the earlier overlap lower bound S>=6(2f−292) (excess overlap E=f−292), as well as V>=0. The unique-three-path bound, valid with pentagons, requires f>=1+a+a(a−1)² for a=S/f. The three f values leave 22, 15 and 7 possible S values under those earlier tests. In that order the largest left sides of the last display are −279409400, −783955210, and −1355334520, all negative. This is an integer moment certificate, not a search for a hypothetical graph.

For a compact replay, enumerate the 12 values of t and d=6,...,57−t for each row to check q_f(t)<=20 h_f(t). Then enumerate even S from 0 to 57f, retaining S>=6(2f−292), V>=0, and f³+S f²+S(S−f)²<=f⁴. Compute the displayed left side exactly. All integers in this replay are below 2^53 in magnitude, or BigInt may be used.

## Follow-up: using pentagon capacity also removes f=774

Apply the [pentagon occupancy degree certificate](https://github.com/eliottcassidy2000/math/blob/87166b479c96505316047a2dd455b1ae567df10f/research/moore-ferrers-pentagon-occupancy-integer-degree-screen.md) in addition to the three-path count, not as a girth-seven assumption. For j=floor(S/f), it requires (3j²−j+1)S+(1−2j³−j²+j)f<=f². At f=774 the earlier constraints plus this inequality leave exactly the 22 even values from 7542 to 7584. The row lambda=-20, with coefficients (6563760, -7147848, 1180668), gives q_f<=20 h_f on all twelve t values by the same direct check. Its summed value is 1581229140; the largest projected residual margin is -303609060, still negative. Hence the combined necessary survivor range is **716–773** at budget 51. Neither this exclusion nor the previous three changes the 51–56 interval for numbers of pins.
