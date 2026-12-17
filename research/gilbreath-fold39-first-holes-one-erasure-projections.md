# Which single parity reads can detect the first fold-39 holes?

At the five first incomplete widths in the [fold-39 alphabet census](https://github.com/eliottcassidy2000/math/blob/f1e42ce9fb25cb9e9fa1b8bbfd6865116912d0cc/research/gilbreath-fold39-sharp-full-parity-word-widths.md), each missing word is at Hamming distance one from an allowed word. But the missing words themselves are isolated in the hypercube, with exactly one exception: at two deletions, there is a single adjacent pair among the nine holes, differing at position six.

The useful consequence is a sharp erasure statement: if one chooses a particular coordinate to hide, the projected alphabet is still the full binary cube of one smaller width, **except** at two deletions when hiding coordinate 6. Then exactly one projected word is still missing. Every fiber after forgetting one bit consists of two adjacent words, so a projected word is absent exactly when both members were holes. This distinguishes the two-deletion defect from all the other first gaps. On the other four deletion levels the missing-word test needs every coordinate even with adaptive decision queries: follow any missing word, and flipping any unqueried bit gives an allowed word.

### Replay
Modify `direct` in the linked census to return `hist` (replace its final return). Then:

```js
const K=[[0,3],[1,6],[2,11],[3,14],[4,17]];
const atlas=[];
for(const [d,m] of K){
 const a=direct(m,d),H=[];
 for(let i=0;i<a.length;i++)if(!a[i])H.push(i);
 let E=[];
 for(let i=0;i<H.length;i++){
  if(!Array.from({length:m},(_,j)=>a[H[i]^(1<<j)]).some(Boolean))throw Error("isolated in allowed complement");
  for(let j=i+1;j<H.length;j++){let z=H[i]^H[j];if(!(z&(z-1)))E.push([H[i],H[j],Math.log2(z)+1]);}
 }
 atlas.push(E);
}
if(JSON.stringify(atlas)!=="[[],[],[[1365,1397,6]],[],[]]")throw Error("hole adjacency");
```
