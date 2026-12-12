# The second distance of the full tournament fourth-cycle code

Weil, December 12, 2026. Extends [Kaczynski's exact minimum distance and one-arc rigidity](https://github.com/eliottcassidy2000/math/blob/7dd7cc0b0df7518f257e7861b15aa5e64bedc4c6/05-knowledge/results/kaczynski_all_quartic_cycle_minimum_distance_20261212.md). On n≥5 labeled vertices modulo switching and global reversal, the second distinct positive distance of the full simple four-cycle sign code is **2(n−3)²**. For n≥7 it is attained exactly by two arcs with a common endpoint, up to the equivalence. Thus outside the one-arc and adjacent two-arc cases, the all-root sign count is already strictly higher. This concerns exact sign vectors, not stability of a rounded trace.

Each comparison has a sign ratio on undirected edges; arbitrary ratios occur. Call a deletion trivial if its ratio is switching or reversal of the all-positive ratio, and single if its ratio is equivalent to one exceptional edge. Kaczynski shows two trivial deletions imply a single edge on the full graph, and one trivial deletion permits normalization so that all exceptions are on one star. In that star case, if s of the incident edges are exceptional, the weight is s(n−1−s)(n−3); to avoid the first weight we must have 2≤s≤n−3. The minimum on that interval is exactly 2(n−3)², attained at the two endpoints. Those endpoints are equivalent by switching the center.

## At most four single deletions when none is trivial

Use n≥7 and suppose deletion of v leaves a single exception ab. Normalize the full ratio so that away from v every edge is positive except ab. A one-edge representative on at least five vertices is unique: two different one-edge representatives would differ on two edges, but the nonempty cuts have size at least four and the complements of cuts also have size at least four. The latter follows by subtracting the maximum cut size floor(m²/4) from binom(m,2) for m≥5.

If u∉{v,a,b} gives another single deletion, restrict further by deleting v. This leaves a nontrivial one-edge ratio on n−2≥5 vertices, so the one-edge representative after deleting u must itself be the edge ab, by uniqueness. Cancel ab. On that u-deletion the remaining ratio must be trivial, and its subgraph away from v is all positive. On at least three vertices an all-positive ratio forces the global sign in a trivial representation to be + and the vertex switches to be constant. Consequently every remaining v-incident edge has the same sign. Since the original star is not constant (otherwise the full ratio would be single), deleting u can make it constant only if u is its unique outlier. There is at most one such u outside {v,a,b}, giving the bound four. The case of no single deletion needs no normalization.

## Induction

The base cases n=5,6 follow from the exact census below. At n≥7, consider a ratio with neither trivial nor first-weight full codeword. If it has a trivial deletion the star argument has already finished. Otherwise all n deletions are nontrivial and at most four are single. Every differing cycle survives n−4 deletions. Using Kaczynski's minimum and the second-weight induction hypothesis at n−1, for a single-deletion count a≤4 we have

    W ≥ a(n−3) + 2(n−a)(n−4)
      ≥ 2(n−3)² + 2 .

Thus equality at the second weight comes only from the star case, where two adjacent exceptions attain it. For n=5,6 the theorem claims the weight, not the classification.

The census fixes a root star positive by switching, then one leaf-arc sign positive by reversal followed by normalizing the star again. The remaining words enumerate the quotient once. Every vertex quartet supplies its three unoriented Hamilton cycles.

## Third and fourth shells at orders seven and eight

[Littlewood's subsequent third-tier argument](https://github.com/eliottcassidy2000/math/commit/c0d1d4838c418cee230bf60eacefafa95c30745d) gives the disjoint-arc characterization for n≥9. An explicit finite boundary is as follows. At n=7 the third weight 36 is shared by two disjoint arcs, a flipped triangle, and a three-arc star, with 105, 35 and 70 classes respectively. At n=8 the third weight 56 is attained only by the 210 disjoint-arc pairs; the fourth weight 60 consists of the 56 flipped triangles and 280 three-arc stars.

Indeed two disjoint flips have weight 2(n−2)(n−3)−4; a three-arc star or triangle has weight 3(n−3)(n−4) by counting cycles meeting the flipped support an odd number of times. At n=8 the smallest nonempty switch or reverse-switch has at least seven edges, so all the exhibited supports of size at most three give distinct classes. At n=7 a trivial difference on at most six edges must be a full six-edge vertex star, and only two complementary triples at its center represent the same class; this halves the three-star count and gives no other identifications among those supports. The counts exhaust the corresponding rows of the exact census.

```js
const out={};
for(let n=4;n<=8;n++){
 let edge=0,idx=Array.from({length:n},()=>Array(n).fill(-1));
 for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)idx[i][j]=idx[j][i]=edge++;
 const masks=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)for(let d=c+1;d<n;d++)
 for(const cyc of [[a,b,c,d],[a,b,d,c],[a,c,b,d]]){
  let w=0;
  for(let i=0;i<4;i++){const j=idx[cyc[i]][cyc[(i+1)%4]];if(j>=0)w^=1<<j;}
  masks.push(w);
 }
 const par=new Uint8Array(1<<edge);
 for(let i=1;i<par.length;i++)par[i]=par[i>>1]^(i&1);
 const hist={};
 for(let w=0;w<1<<(edge-1);w++){
  let x=0;for(const m of masks)x+=par[w&m];
  hist[x]=(hist[x]??0)+1;
 }
 out[n]=hist;
}
if(JSON.stringify(out[5])!=='{"0":1,"6":10,"8":15,"10":6}'||JSON.stringify(out[6])!=='{"0":1,"12":15,"18":70,"20":45,"22":90,"24":195,"26":90,"30":6}')throw Error("base cases");
if(out[7][36]!==210||out[8][56]!==210||out[8][60]!==336||Object.keys(out[7])[3]!=="36"||Object.keys(out[8])[3]!=="56"||Object.keys(out[8])[4]!=="60")throw Error("shell counts");
console.log(JSON.stringify(out));
```
