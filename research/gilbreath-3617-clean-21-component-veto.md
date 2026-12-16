# The equal-ratio 3617 wheel has no 21-step clean component

In the fixed synthetic wheel of [Euler's 40 exclusion](https://github.com/eliottcassidy2000/math/blob/9b6b1a553651bbf48abe888498bcfb697955ae1d/research/gilbreath-3617-pin-prefix-holes-excludes-40.md), clean lanes 4 and 5 are permutations of the deleted reference coordinates. The following is a check on those two permutations alone, with all dirty lanes and prefix constraints relaxed.

The shift-sum census has only one merged vector at size 21, namely (5,4,1,10,1,0). There is no nonempty proper joint-zero subhistogram of it, so any realization would be connected under the two permutations. The five splits of the merged color counts have no realization, even after forgetting the location of the reference tile and allowing every coordinate of Z/452. This rules out the disconnected cases at 42 (21+21) and 43 (21+22); the connected cases there are a separate test. The same argument separately rules out the 15-step clean component. This does not extend anything about actual prime runs.

## Replay

Use `counts` and `exact` from [the original named-prefix replay](https://github.com/eliottcassidy2000/math/blob/04cbc284f28a78fe8f00fede9391d5395c8017be/research/gilbreath-3617-pin-prefix-holes-excludes-31-through-33.md). Copy `exact` into `clean`, and make these changes:

1. Use `F=Array.from({length:8},(_,j)=>[4,5].includes(j)?[]:Array.from({length:N},(_,i)=>i)),pins=[[0,0]]`. This drops every incoming obligation except those in lanes 4 and 5.
2. Use `function can(x,i){return left[i]&&type[x]<0&&[4,5].every(j=>!incoming[j][go[i][j][x]]);}` (no forbidden coordinate). In the pin loop replace the seed/search/pop with `const i=left.map((v,i)=>[v,i]).filter(t=>t[0]).sort((a,b)=>a[0]-b[0])[0][1];add(0,i,0);`. Translation permits putting an occurrence of any chosen nonempty color at zero.
3. Replay:

```js
const T=counts(43), h=T[21][0];
if(JSON.stringify(T[21])!=="[[5,4,1,10,1,0]]") throw Error("21");
const proper=(h,n)=>T.slice(1,n).flat().filter(d=>d.every((x,j)=>x<=h[j]));
if(proper(h,21).length) throw Error("connected");
for(let i=0;i<=h[1];i++){
 const r=clean([h[0],i,h[2],h[1]-i,h[3],h[4],h[5]],100000);
 if(r.result||r.blocked||r.nodes!==[3341,15883,14729,10503,3341][i]) throw Error(JSON.stringify(r));
}
const spl= n=>T[n].map(h=>proper(h,n)).filter(x=>x.length)
 .map(x=>x.map(h=>h.reduce((a,b)=>a+b)));
if(JSON.stringify([spl(42),spl(43)])!=="[[[21]],[[21,22]]]") throw Error("splits");
```

This is the component-level analogue of the [Petersen seam atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/c6283a8b5d1bd48d004a11cd99aa3d37d7994995/concepts/petersen-seam-observation/README.md): an actual connected closure is more informative than its aggregate checks. The [private-hole card](https://github.com/eliottcassidy2000/abstract-structures/blob/77c46a3d641e0acd26827393e66552bf9d7cf24c/abstract-concepts/cyclic-wheel-span-and-private-holes.md) accounts for why the absent prefix can safely be relaxed here but is still needed for connected-rival exclusion. The [Ferrers denominator card](https://github.com/eliottcassidy2000/abstract-structures/blob/e3fa749b88bbfe710eafd5b8d631ebcc8db8d575/concepts/marked-integral-lattice/ferrers-rectangle-extremal-newton-denominator.md) is a separate example of integer feasibility being more restrictive than a residue histogram.
