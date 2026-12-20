# Exact symmetry group of the unsigned Paley torus metric

[The point–plane model](https://github.com/eliottcassidy2000/math/blob/d9d9e3e9c880a55b1232cf49749b62fd65711e30/research/euclid-paley7-face-code-point-plane-geometry.md) supplied 40,320 distance-preserving permutations. These are **all**: a word stabilizer has exactly 336 elements. The full metric therefore remembers neither the seven physical labels nor the individual face coordinates: their label permutations give only 5,040, index eight. This is an exact finite census, not a general projective rigidity theorem.

The 120 words are pairs (x,f) with f(x)=1 in F₂⁴. Use the distance dictionary in the linked note. Assign possible images for every vertex using its distances to those already fixed. Reject a branch if an image list empties and branch next on the smallest list. A chosen image is removed automatically from all other image lists, since its distance from itself is zero. Thus the leaves are exactly the distance-preserving bijections fixing word 0. The replay visits 37,738 nodes and has 336 leaves. Change of basis acts transitively on the 120 words: use x as the first basis element and a basis of ker f as the others. Multiply the stabilizer count by 120.

```js
const b=(x,y)=>{
  let w=x&y; w^=w>>2; w^=w>>1; return w&1;
};
const V=[];
for(let x=1;x<16;x++) for(let f=1;f<16;f++) if(b(x,f)) V.push([x,f]);
const D=V.map(([x,f],i)=>V.map(([y,g],j)=>
  i===j ? 0 : x===y || f===g ? 2 : 2+b(x,g)+b(y,f)));
let leaves=0, nodes=0;
function visit(S){
  nodes++;
  if(!S.length){leaves++;return;}
  let i=0;
  for(let j=1;j<S.length;j++) if(S[j][1].length<S[i][1].length) i=j;
  const [x,choices]=S[i];
  const others=S.filter((_,j)=>j!==i);
  for(const y of choices){
    const next=[];
    for(const [u,allowed] of others){
      const cand=allowed.filter(v=>D[y][v]===D[x][u]);
      if(!cand.length) break;
      next.push([u,cand]);
    }
    if(next.length===others.length) visit(next);
  }
}
visit(V.slice(1).map((_,j)=>[j+1,V.flatMap((_,k)=>D[0][j+1]===D[0][k]?[k]:[])]));
if(leaves!==336 || nodes!==37738) throw Error([leaves,nodes]);
```

In contrast to metric-only symmetries, [deleted labelled vertex reconstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/da20341765b19b59bcf461158282f44ce7b19115/abstract-concepts/paley7-vertex-puncture-face-restoration-and-four-cycle-reads.md) uses physical face coordinates and therefore retains information the metric never records.
