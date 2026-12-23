# Three overlapping product-period charts: cross-plane obstruction (pass 140)

Directory 000079: operational technology excluded. Independent extension beyond the [common-g fiber model](https://github.com/eliottcassidy2000/math/commit/580701050a591feda460d0139e2c6686ac1215fa). Consider three pairwise coprime orders a<b<c, and periodic charts C_ab,C_ac,C_bc on length divisible by abc. Here all pairwise overlaps differ; common period is abc. Binary observations. We prove exact first simultaneous-near-not-common radius for a=2 and every all-odd triple satisfying a simple dominance inequality (including all odd triples starting at3).

## Pair lower bound
For C_ac,C_bc, common subgroup c, reduced pair a,b. Their first noncommon neighborhood intersection is ceil(c(a+b−2)/2), by two-code theorem. Since joint common is already C_abc, this is a lower bound for all three.

## a=2: bound exact (b,c necessarily odd)
In one 2*b*c block choose cross planes A={fixed b-coordinate}, size2c, and B={fixed 2-coordinate}, size bc, overlapping in one c-line. Put t0=(bc+1)/2. Mark all c shared points; select x=1 A-only point and y=(c(b−2)+3)/2 B-only points. Then weight t0+2, distances to A and B respectively t0 and t0−1. Arrange for the c-slice of the A-only mark to include all b−1 B-only points of its row (feasible since y>=b−1); mark that whole cross within this 2b-plane. It has b+1 occupied sites, saving2 over zero. Hence distance to C_ab at most t0, while distance to common is t0+2 (<=bc, its distance to either constant). Thus exact radius t0 for all b,c. Example periods6,10,15 at 2,3,5 give8.

## All a,b,c odd
Set t0=c(a+b−2)/2 and kappa=floor(ab/2)−a−b+2 (>0 for 3<=a<b odd). Then

    t0 + min(kappa, ceil(c/2)) <= T <= t0+kappa.

In particular exact if kappa<=ceil(c/2), including every a=3 (then kappa=(b−3)/2<c/2).

Lower: if t=t0+j with 2j<c, choose centers A in C_ac and B in C_bc within t. Neither in common. Their Hamming distance is a multiple of c, at least 2t0, at most2t<2t0+c. Thus it is the minimum cross-seam distance. The equality classification of the two-code distance (distinct nonconstant lists each with one exceptional label) means after per-product-block baseline flips they are exactly the two one-marked crossing planes in one block, zero elsewhere. In a binary cube the sum of distances from W to A and B is d(A,B)+2*(number of nongeodesic positions), where positions outside their union added or shared positions deleted are nongeodesic. Hence W has at most j black sites outside the cross. Every ab-plane (fixed c coordinate) intersects the cross in at most a+b−1 sites. For j<kappa no ab-plane has strict black majority. Therefore distance to C_ab equals weight W; since W is outside the common-code t-ball, weight>t, contradiction. This proves lower bound until either allowance reaches kappa or pair-center distance can jump.

Upper: keep all c shared points, select x=(c(a−2)+1)/2 A-only points and y=(c(b−2)+1)/2 B-only points. These give binary midpoint W0 at distance t0 from each plane and weight t0+1. Select them to fill all a+b−1 cross sites in one c-slice; x>=a−1,y>=b−1. Then add precisely kappa further off-cross points in that same slice. It obtains floor(ab/2)+1 occupied sites, so majority repair saves one over zero. New weight t0+kappa+1, distances to A,B equal t0+kappa, and distance to C_ab at most t0+kappa. Weight is <=abc/2 (directly from a>=3,b>=5,c>=7), so common distance is its weight. This proves bound.

Examples: (3,5,7): t0=7*6/2=21, kappa1, T22; (3,7,11) t0=44,kappa2,T46; (5,7,13) t0=65,kappa7,T72. The two-axis overlap is insufficient; a genuinely third plane requires off-cross additions. The remaining undominated triples have a new competition with the next center-distance layer, not a claimed formula.

## Atlas roots
- [CRT interval buckets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-interval-join-fold-extra-wheel-into-buckets.md): common block shifts travel across paired views.
- [Checkerboard additive prime rectangle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/checkerboard-crt-additive-prime-rectangle.md): distinguish full rectangle from crossing arms.
- [Common-shift Pollock capacity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-shift-ternary-pollock-capacity.md): additional shared condition requires actual new slot.
Shannon's graph OR-XOR distinction is mirrored here: a union of row and column can look adequate to its marginals while lacking majority on the actual product plane. This is a discrete gluing theorem, not a Pollock or Gilbreath proof.
