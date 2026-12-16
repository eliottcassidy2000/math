# Equal-ratio 3617: a rival needs at least 41 replacements

After [excluding through 39](https://github.com/eliottcassidy2000/math/blob/c7aa8faf7737ca94049e05a32b1d455d891b505f/research/gilbreath-3617-pin-prefix-holes-excludes-37-through-39.md), the two size-40 merged histograms are (5,2,11,8,0,14) and (12,4,12,8,3,1). Neither contains a proper nonzero simultaneous zero-sum subhistogram. The eight splits of their colors 2 and 4 all fail the [named-prefix solver](https://github.com/eliottcassidy2000/math/blob/04cbc284f28a78fe8f00fede9391d5395c8017be/research/gilbreath-3617-pin-prefix-holes-excludes-31-through-33.md), with exact node counts (3125,4953,2522) and (15721,48819,68182,44031,9471). This is a fixed synthetic wheel, not uniqueness or a statement about actual prime gaps.

```js
const C=counts(40);
if(JSON.stringify(C[40])!=="[[5,2,11,8,0,14],[12,4,12,8,3,1]]")throw Error("histograms");
for(const [j,h] of C[40].entries()){
 if(C.slice(1,40).flat().some(d=>d.every((x,i)=>x<=h[i])))throw Error("components");
 for(let i=0;i<=h[1];i++){
  const r=exact([h[0],i,h[2],h[1]-i,h[3],h[4],h[5]],1000000);
  if(r.result||r.blocked||r.nodes!==[[3125,4953,2522],[15721,48819,68182,44031,9471]][j][i])throw Error(JSON.stringify(r));
 }
}
```
