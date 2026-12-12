# Changing the prefix masks cannot beat the 240-edge seed's clean gate

2026-12-12. **PROVED with one finite local count.** Extends [Kaczynski's fixed-mask endpoint-budget test](https://github.com/eliottcassidy2000/math/commit/bee581af0f1cab24f40ddee0ce2005ee918754e8) for [Hadamard's 240-edge seed](https://github.com/eliottcassidy2000/math/commit/051daba6864bb5d34f9b474e3ae475ec27699f24). [Hardy's concurrent note](https://github.com/eliottcassidy2000/math/commit/49b37ee1de4a2e7b0f62b724f3ea5444bada5034) independently handles varying quiet masks. Here a different prefix mask is allowed at every coordinate, including nonquiet edges. At every finite tensor dimension the optimum is still to use all 21 clean edges as a fixed mask. This is not a bound on endpoint-dependent masks, on dropping local insertions, on other seeds, or on Erdős #600.

## Two phases of a variable ordered prefix gate

Use identical local factors (G,J). A new edge at axis i uses J there, old edges on all later axes, and an old edge in each prescribed Q_j on earlier axes j<i. Keep all old product edges. Every local old edge has a unique old third vertex. Every local inserted edge is saturated at cap B, and no local triangle uses more than one insertion. Let a_X(e) count new pages on old edge e using an insertion incident with endpoint X. Assume the maximum single-side charge M=B−1, achieved in this seed (M=5).

For any old product edge, its pages with exactly one inserted leg have the endpoint formula from the cited work even if the schedule also creates mixed triangles. A side is live if the matching legs in all earlier local old triangles belong to their masks. To choose a product edge supporting two live sides, each of those masks must contain two sides of some local old triangle; independence of coordinate choices makes this an iff. Single-side liveness can be achieved whenever every earlier mask is nonempty.

**Before the first mask with no two sides from the same triangle**, both sides are reachable. A nonquiet gate edge at axis i (with a later axis available) causes a mixed two-insertion triangle: choose two qualifying prefix legs on every earlier factor, one local inserted leg charging that gate edge at i, and a local inserted edge on the later leg at i+1. The earlier inserted edge then has an extra page in addition to its B old-only pages. Also, if a gate edge continues one side on a target local old edge e with positive combined charge, at i+1 choose a local old edge charging M on that surviving side. The endpoint count then exceeds the old edge's B−1 spare pages. Together the two tests require that the gate edge and both companions in its old triangle be quiet. This reasoning applies also at the **first separating mask** (the first containing no two sides from a triangle), since both sides can still be live on entering that factor. If there are C wholly clean triangles, masks have size at most 3C before separation and at most C at separation.

**After separation**, any triangle with two insertions on later axes would need two of its old legs to pass that same separating mask. This is impossible. Mixed triangles with an insertion at or before separation are forbidden by the quiet gates there (and two insertions at the same axis are forbidden locally). A later gate edge f=(u,v) is admissible precisely when, writing w for its local triangle's third vertex, both a_u(u,w) and a_v(v,w) are zero. Necessity: one side can still be selected across any nonempty prefix masks, so a positive charge on a continuing side can be followed immediately by M more pages. Sufficiency: at most one side remains live, it pays zero while it continues, and it pays at most M when it stops. At a factor no gate is needed if no later additions survive. An empty mask simply terminates all subsequent insertions, so it does not improve the optimum.

## Apply to the seed

Write E=810, J=240, C=7 and let P be the number of side-safe edges after separation. The local count is P=67 (of which 47 are individually quiet; 69 edges in the entire board are individually quiet). The relative yield from axis i is `(J/E) product_(j<i) (|Q_j|/E)`. No schedule without separation beats using all 21 clean edges. At a separating mask, even allowing infinitely many later factors yields a suffix multiplier at most
```
(C/E)/(1−P/E) = 7/743 < 21/810 .
```
If a later factor exists, the all-clean schedule collects at least the right-hand multiplier from the first later factor alone. Any earlier prefixes only multiply this comparison by their common factor. Hence separation cannot help at any finite dimension. The optimum at dimension d is exactly `(240/789)(1−(21/810)^d)`.

**Replay of the only new local count.** Paste the initialization of arrays A and B (old adjacency and new labels 2) from the linked 240-edge seed, then:
```js
let safe=0,safeQuiet=0,quiet=0,clean=0,M=0,E=0;
const a=(u,v)=>A[v].reduce((s,x,w)=>s+Number(x&&B[u][w]===2),0);
for(let u=0;u<81;u++)for(let v=u+1;v<81;v++)if(A[u][v]){
  E++;
  const w=A[u].findIndex((x,j)=>x&&A[v][j]);
  M=Math.max(M,a(u,v),a(v,u));
  const q=a(u,v)+a(v,u)===0;
  const p=a(u,w)===0&&a(v,w)===0;
  quiet+=Number(q);
  safe+=Number(p); safeQuiet+=Number(p&&q);
  clean+=Number(p&&q&&a(w,u)===0&&a(w,v)===0);
}
if([E,M,safe,safeQuiet,quiet,clean].join()!=="810,5,67,47,69,21")throw Error("gate count");
```
