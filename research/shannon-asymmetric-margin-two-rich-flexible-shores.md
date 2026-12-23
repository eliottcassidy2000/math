# Sharp mixed margin sector with two rich flexible signs

For modulus m>=5, short side u=m+1, long side B=m(m-1)/2, let h>=1 middle columns and f0,f1 flexible counts. If both f0,f1>=floor((m+1)/2)+2, every compatible named row residue vector lifts at height B. This includes few-middle mixtures not covered by the [large-interior theorem](https://github.com/eliottcassidy2000/math/commit/fbc69c6221bff3944eeb96cc67ec6fe94b555605).

Proof: choose a common circular majorization phase for the row residues as in [the cycle lemma](https://github.com/eliottcassidy2000/math/commit/64dc7b3f96542e5ae0f10f70972167d3ab775ade). Its upgrade index t can be chosen closest to the central boundary f0 with d=|t-f0|<=floor(u/2) since all congruence classes mod u occur there and f0,f1 have enough capacity. Activate zeros first. At most d columns are empty or full; at least two active high flexible columns (weight m) and two active low flexible columns (weight1) remain. All middle weights in [2,m-1].

For a cut with i free selected rows let j=min(i,u-i). Multiplying column slack above mean iW/u by u gives
 >= j(B+h-d)+(u-2j) a,
where a counts active low columns if i<=u/2 and active high columns otherwise. To see this, each active flexible contributes j or u-j depending on its extreme weight; interior columns contribute >=2j; empty/full zeros. Here a>=2. The common majorization row excess multiplied by u is <=m j(u-j)/2. For j>=3, the difference is at least j[h-d + m(j-2)/2]>=0 since h>=1 and d<=floor(u/2). For j=2 it is >=2(h-d)+2(m-3)>=0 since m>=5. Thus every internal inequality passes.

For physical box and i=1 or u-1 cuts, consider actual nonempty columns; their complement is supported on those columns. The total deficit from their maximal height u is at least B+h-d+2(m-1)>=B because at least two have weight1. Common majorization then gives max row<= (#nonempty) −B/u + m²/(2u)<#nonempty+1, so integral max row fits and i=1 passes. Complement bits gives min row>=#full columns, the symmetric box and i=u-1 condition. This completes all cuts and exact volume.

General sufficient condition from the proof: choose common phase d within feasible activations, require d<=h+m/2 and each active extreme count a>=ceil(2(d-h)/(m-3)) when d>h, together with sufficient physical box volume/deficit. The two-rich condition is an easy universal envelope.

Combining [few-flexible closure](https://github.com/eliottcassidy2000/math/commit/c528e1c0af31051cc8eb8d7bd582c434a40b9eb6), large-interior closure, and this sector leaves only 1<=h<m with one scarce flexible sign (and small finite m). It does not yet close arbitrary mixtures. Peer all-flexible exact threshold and one-middle pure-sign repair remain crucial boundary cases.

Archive: common circular majorization, central two-shore parity minimax, and Cartesian activation tax; all three emphasize choosing one common phase before controlling physical endpoint costs.
