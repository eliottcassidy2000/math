# Two 24-tile panels: all counts from 49, and sharp side lengths through 72

Start with the [24-tile panel and 49-tile repair](https://github.com/eliottcassidy2000/math/blob/2ed8ba1af416883384c00f5a7983ae5ae952598a/research/mondrian-24-two-copy-obstruction-and-single-strip-square-repair.md) and [Euler's exact one-strip grammar](https://github.com/eliottcassidy2000/math/blob/88244e0d841ca2117f15cf6728bad825554bb05c/research/mondrian-49-two-panel-one-strip-complete-slicing-census.md). Fix exactly two affine copies of that panel and otherwise allow singleton rectangular leaves, all joined by full horizontal or vertical cuts, and all tiles of equal area. Then a perfect integer square exists **at every count N≥49**; the obstruction at 48 remains. This is a two-panel strengthening of the separate [one-panel all-count theorem](https://github.com/eliottcassidy2000/math/blob/1f3e42ea590a6881787bf2599cbba61190146d60/research/mondrian-one-panel-alternating-strips-all-square-counts.md), not a new global minimum number of pieces.

The grammar has only O(r²) candidate shapes for r=N−48 singleton tiles, before width checks. Every viable tree is three **alternating spines**. Here is why:

* A subtree with only singleton leaves cannot have two or more: its lowest sibling pair consists of two congruent half-rectangles. Equal widths (with equal area) survive all ancestor affine operations.
* There is therefore one two-panel junction. Below it one spine grows from each panel; above it one spine grows from the junction. Distribute r cuts among those three spines.
* Two consecutive horizontal strip cuts produce two equal widths, since each strip fills the same width. Two consecutive vertical strip cuts produce two equal widths, since each strip has the same full height. Thus each spine is specified by its length and just its first orientation. The panel orientations and junction direction give the other constant-sized choices. This is a complete search reduction, not a restriction added to the grammar.

For exact integer side length, normalize the final square to unit size. With a vertical cut joining children of n and m tiles scale their normalized widths by n/(n+m) and m/(n+m); horizontal cuts simply concatenate. Heights are then 1/(Nw). Exclude equal widths and products w_i w_j=1/N (including self pairs). The least integer side is the lcm of denominators of all widths and heights: coordinate levels are sums of side lengths along horizontal or vertical slices. Iterate the polynomial grammar above with these rational operations.

```
N   Least integer side
49  217324800
50  1441440000
51  122522400
52  259459200
53  254654400
54  3502699200
55  648648000
56  864864000
57  14789174400
58  155502547200
59  443934691200
60  933015283200
61  917966649600
62  14928244531200
63  1959332094720
64  5805428428800
65  4716910598400
66  311316099494400
67  200038476718080
68  338373542707200
69  1945647870566400
70  15565182964531200
71  36036782298316800
72  300475705923993600
```

In particular adding two strips beyond 49 can make the smallest side *smaller*: the N=51 optimum is 122,522,400, versus 217,324,800 at N=49 and 1,441,440,000 at N=50. A minimizing N=51 tree: leave the first panel in its original orientation, add a vertical then a horizontal strip to the second unturned panel, combine the two by a vertical junction, and add one final vertical strip above the junction. All cuts allocate area by tile count. These are minima in the two-panel grammar only. Panel labels were treated as ordered in my enumeration; swapping the two labelled arms changes multiplicities but not the minimum.

## All-count existence in the same grammar

Stack opposite orientations of the two panels in a rectangle initially of width 1 and height 48, with each tile area 1. Its width list is C, the 48 distinct widths from the linked two-copy proof. At even n add a vertical strip of width W/n, updating W to W*(n+1)/n. At odd n add a horizontal strip, of width W, leaving W unchanged. Normalize only at the end. The exact decision in the raw rectangle is shared-width equality or product equal to W²/n.

For n=49 through 56 the finite rational check below finds neither type of collision. At n=57, v₂(W)=-11, strictly below the native minimum -8. New strip pairs strictly decrease in valuation thereafter. At every later even stage, all width valuations are at least v₂(W), whereas the forbidden product W²/n has valuation strictly below 2v₂(W). At every later odd stage there is just one width of minimum valuation v₂(W), namely the newest W/n. The only possible product would use it twice, but (W/n)² differs from W²/n. The pair added by one round has same valuation but unequal widths, and different rounds have distinct valuations. This proves both shape distinction and nonsquareness at every count.

Replay the initial step from the source's widths:
```js
// R is reduced rational; use exact +, *, / and exact equality.
let W=R(1), S=rows.map(r=>R(r[3],16128)).concat(rows.map(r=>R(r[4],13200)));
for(let n=48;n<=57;n++){
 const bad=S.some((a,i)=>S.slice(i).some((b,j)=>
   (j>0 && eq(a,b)) || eq(mul(a,b),div(mul(W,W),R(n)))));
 if(bad!==(n===48)) throw Error("early pair census");
 if(n%2===0) { const z=div(W,R(n)); S.push(z); W=add(W,z); }
 else S.push(W);
}
```

Three archive mechanisms inform this proof: the [guarded Fibonacci spine](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) retains the local rule before counting lengths; the [coherence versus cost card](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) separates valid gluing from minimal scale; the [rule-30 seam](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7) keeps a cross-wing test that is not implied by the two legal arms. Here the precise comparison is the product of their marked widths.