# Exact even-distance remainder for slab pair queries

Extend [Littlewood's all-fault local pair bound](https://github.com/eliottcassidy2000/math/blob/eb61f0a84816f208415c0de8d356e5074518a187/research/littlewood-slab-fixed-many-errors-erasures-bipartite-blocks.md) and complement [Hadamard's odd-distance remainder construction](https://github.com/eliottcassidy2000/math/blob/4dfc682ca09fb50fa33a4886765df1e7fcc32681/research/hadamard-hypersimplex-pair-only-two-error-all-orders.md). These are local two-name questions. Larger even pools and adaptive strategies are not covered.

For required distance D=2l and even n≥2l+2, the unsigned optimum is exactly

    B = ceil( l(l+2)n / (2l+2) ).

Thus every odd value of the combined fault budget 2e+s=D−1 has no additional off-block rounding cost. The signed optimum is also B throughout that range for l≥4. For l=3 it is B at all even n≥10, and B+1=16 at n=8. For l=1,2 the small signed exceptions were treated in [the one-erasure analysis](https://github.com/eliottcassidy2000/math/blob/83020551f8208bdc3c333edbd2845936e9ffeb64/research/weil-petersen-erasure-two-readout-models.md) and [the one-wrong/one-erased analysis](https://github.com/eliottcassidy2000/math/blob/692571daccca89cd0653e0e2f325fc9fbc6028fe/research/heraclitus-petersen-slab-one-lie-one-erasure-two-frames.md).

## Supply and recycle the remainder

The lower bound is the known incidence bound. For completeness, let u=l+2 and μ=2lu/(l+u). If all degrees are at least l, a vertex of degree l has all its l incidences to vertices of degree at least u. A vertex of degree d≥u has surplus d−μ at least d(u−l)/(l+u), which pays the deficit of each of its incident degree-l vertices. Degree l+1 is strictly above μ. If one vertex has degree l−1, all others have degree at least l+1 by the distance requirement, giving total degree at least (l+1)n−2≥μn for n≥2l+2. If its degree is still lower, the other degrees are at least l+2, and (l+2)(n−1)>μn in the same range. Two vertices below l are impossible. This lower bound allows repeated logical pairs.

For the simple-graph construction set h=ceil(ln/(2l+2)), a=n−h, and reserve h high vertices and a low vertices. Give low vertex i the l consecutive high addresses il,il+1,…,il+l−1 modulo h. We have h≥l and a≥u. Cross degrees on the high side are as equal as possible. Relative to target degree u the high side has remaining deficit

    r = uh−la = (2l+2)h−ln.

Crucially r is even and 0≤r≤2l≤2h. So the balanced deficits are either 0/1 or 1/2. Realize them on the high side itself:
- if there are degree-one deficits, pair their names. Put every degree-two deficit on the path connecting one pair;
- if only degree-two deficits remain, every high name has that deficit, and a cycle works.

In the all-two case h≥3: h=1 would require l=1 and 2h≤2 with equality forcing n=2 outside range; for h=2 it would force l=2 and (2l+2)h−ln=4, hence n=4 outside range. There is no parity problem at the ends of a path because r is even.

All low names finish at degree l and all high names at degree u, giving exactly ln/2+h=B. Two low names are not joined, so their distance is 2l. A low-high edge gives distance l+u−2=2l, and a high-high edge gives 2u−2≥2l. Nonedges also pass. The largest distance is at most 2u, so reversal costs nothing once B≥D+2u.

## The sharp signed boundary at D=6

At n=8 and l=3, any unsigned 15-edge optimum must be K₃,₅. If one degree is 2, equality in the crude sum bound would force every other degree to be 4, and the degree-two vertex cannot have a neighbor of degree 4. Smaller degrees exceed the budget. With no exceptional degree, equality in the surplus argument forces all degrees to be 3 or 5 and every incidence to join the two shores. A repeated pair would drop its endpoints below distance 6, so only the simple K₃,₅ is possible. Two degree-five vertices have distance 10, exceeding 15−6=9. Add one edge between two degree-three vertices: then all distances stay between 6 and 10 and the 16-read signed bank works. At even n≥10 the general bound B≥D+2u applies. For l≥4 it already applies at n=2l+2.

Replayed 1,947 banks and 14,731,772 named pair distances for 1≤l≤22 and admissible even n≤200. Tested both signs whenever the sufficient size inequality applies.

## Three marked comparisons

- [Petersen fixed mixed fault table](https://github.com/eliottcassidy2000/math/blob/6ae5812a95905484c624a5f44f19916d3dc742eb/research/cauchy-petersen-slab-full-mixed-error-erasure-fixed-profile.md): this construction explains where exact rounding reappears as the atlas grows; it does not overwrite the small exceptional signed table.
- [Cube-slab signed corner marks](https://github.com/eliottcassidy2000/math/blob/c9d2dc92be2e39ac1fbd038b67a0c29726d713e6/research/cauchy-cube-octahedral-slab-three-to-five-tournament-tower.md): the sign is a separate register from a named shore, now encoded by the extra upper distance condition.
- [Gilbreath physical reads](https://github.com/eliottcassidy2000/math/blob/9dc4282355bae20321d38f4490eb52a6f85af36a/research/shannon-gilbreath-cap-three-one-wrong-physical-read.md): matching degrees would not be a legal operation on the Pascal containment bank. The common part is the exact wrong+erased Hamming test, not the construction.
