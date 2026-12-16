# How many extra cells buy a smaller aperture?

Exactly **3h extra reads** are necessary and sufficient to get strictly below the sharp tight-bank aperture at distance 8h on the widened centered 30-wrap absolute board. In particular at distance eight, neither one nor two spare reads buys any reduction. Three spare reads already reduce the limiting constant from sqrt(336/11) to at most sqrt(3276/121). The latter is a witnessed upper constant at 40h reads, not a claim of its optimality.

In the [tight-bank certificate](https://github.com/eliottcassidy2000/math/blob/132c70528987cf5e41a36c9bd8f28bb0f4f835be/research/heraclitus_collatz_widened_sharp_distance_eight_aperture_20261216.md), take one quarter of the sum of the positive and signed cut vectors. The nine remaining weights are `[[783,1],[1,1],[8,1],[2,1],[256,1],[32,1],[128,2],[36,1],[512,1]]`. They total 10, charge mask 386 exactly 4, and charge every other available mask at most 2 (including mask zero). For any bank of n probes and absolute distance d this gives

    10d ≤ 2n + 2x_386 ,   or x_386 ≥ 5d−n.

Mask 386 only occurs at phase 336/11, so a strictly smaller limiting aperture needs no such mask as the roots tend to infinity. It then needs at least 5d=40h reads. This proof does not require equality in the old 37d/8 bound.

The following 40-read increment has distance eight and leaves out both masks whose first phase is 336/11 (258 and 386):

    [2,3,3,5,9,9,9,10,18,18,36,36,36,36,48,48,96,96,128,128,144,144,208,208,208,208,256,257,257,260,260,260,520,520,530,530,584,584,768,768]

Take h copies. The maximum first phase is 6552/242=3276/121, for mask 48. All other listed phases are earlier; apply the [same simultaneous square-root lift](https://github.com/eliottcassidy2000/math/blob/cc92495b2625b30efad844b0b20e0a7cf62932d5/research/collatz-widened-centered-all-supports-square-root-lift.md), selecting distinct products for copies. To replay, append the following to the phase-sweep code in the tight-bank note after F and par are defined.

```js
const V=[[783,1],[1,1],[8,1],[2,1],[256,1],[32,1],[128,2],[36,1],[512,1]], C40=[2,3,3,5,9,9,9,10,18,18,36,36,36,36,48,48,96,96,128,128,144,144,208,208,208,208,256,257,257,260,260,260,520,520,530,530,584,584,768,768];
ck(V.reduce((s,[u,w])=>s+w,0)===10,'sum');
for(const m of F.keys())ck(cut(m,V)<=(m===386?4:2),'robust charge');
ck(cut(386,V)===4,'exceptional charge');
ck(C40.length===40,'length');
ck(Math.min(...Array.from({length:1023},(_,i)=>C40.reduce((s,m)=>s+par(m&(i+1)),0)))===8,'distance');
ck(Math.max(...C40.map(m=>Math.min(...F.get(m))))===6552,'phase');
```
