# A group-algebra defect doubles every regular-cover escape

The [ternary two-match result](https://github.com/eliottcassidy2000/math/commit/eec8a0a18f8c4d91acbecaa9d17bb452e73b5cb3) uses exact commutation rank over F₃. For general regular covers the signed/voltage-dependent coefficients need not be scalar, but a stronger, coefficient-independent certificate is available: on the 290-pair conflict support, singleton equations eliminate every variable in four rounds.

**Theorem in the fixed-base cover family.** In any triangle-preserving finite regular cover of the 81-point affine-polar base, with any deck group including nonabelian ones, either the cover has no eligible insertion at cap two or it admits at least 2N/81 simultaneous insertions. In particular Euclid's [translation-hyperplane binary class](https://github.com/eliottcassidy2000/each-problem/blob/ce7a57fd1fae13ff62646ca6382a47ad8a0d5b82/erdos-600/binary-cover-translation-hyperplane-escape.md) has the weaker general two-match consequence without using its polar-layer search. Its stronger N/3 theorem still stands in that subclass. This does not exclude arbitrary binary traps or settle unrestricted Erdős #600.

## Group-algebra proof

Let V=F₃⁴ with Q(a,b,c,d)=ab+c²+d²; join two vertices if their nonzero difference is singular. The base degree is 20, each old edge has one two-step route, and each nonedge has six. Let K be the deck group, and T the 81×81 matrix over F₃[K] whose diagonal entries are 1, old directed edges carry their group voltages, and nonedges are zero. Use the convention that products along paths are taken in traversal order; reversing an edge inverts its voltage. Triangle preservation says the single two-step route over an old edge gives its direct voltage.

Put D=T². Its diagonal is 21·1=0. Its old edges are a sum of three copies of the direct edge voltage, so also zero. For a base nonedge its group-ring coefficients are its six return multiplicities reduced modulo 3. Being nonzero is equivalent to some return class of size 1 or 2: a multiplicity 4 or 5 leaves a complementary total of 2 or 1, and if all multiplicities are divisible by three none qualifies. This is precisely eligibility for a full fiber matching in a regular cover. Thus D is supported exactly on eligible base pairs, and D commutes with T even for a noncommutative group ring.

Fix an eligible anchor e. If none of the other eligible pairs is compatible with it, all of D is supported on e's conflict set (compatibility is as in Littlewood's note). For x≠y, the (x,y) equation in TD=DT cancels its two identity contributions. Among the remaining terms, each unordered support variable occurs at most once: a variable on the left is incident to y, one on the right to x, and their only potential overlap is {x,y}, already canceled. Reversal replaces a variable by the group-ring involution sending each group element to its inverse, since D has Hermitian reversal. Each term is therefore an invertible linear transform of its own group-ring entry: left or right multiplication by a group element, with possible involution or a minus sign.

The support peeling certificate below uses only adjacency. An equation with just one live variable forces it to vanish, regardless of the voltages. There are two anchor types (nonzero norm 1 and 2); translations and isometries reduce all anchors to these representatives. For both types the successive numbers removed are **98, 88, 60, 44**, exhausting all 290 variables and contradicting the nonzero anchor. Hence a compatible second eligible pair exists. Both deck matchings can be inserted together by the base compatibility condition: disjoint endpoints and no old edge receives two new pages.

This differs from taking the ordinary scalar rank after choosing a voltage: the certificate is valid for any ring of transports by units with the same reversal property. It does not require a cyclic quotient of the deck. Nonregular covers can have phase eligibility that depends on the starting fiber, so the full-matching conclusion is not asserted there without a regular quotient to lift.

## Exact support replay

```js
const V=Array.from({length:81},(_,i)=>[0,1,2,3].map(j=>Math.floor(i/3**j)%3));
const mod=x=>(x%3+3)%3,Q=([a,b,c,d])=>mod(a*b+c*c+d*d),D=(i,j)=>Q(V[i].map((x,k)=>x-V[j][k])),G=V.map((_,i)=>V.map((_,j)=>i!==j&&D(i,j)===0));
const pairs=V.flatMap((_,i)=>V.map((_,j)=>[i,j]).filter(([i,j])=>i<j&&!G[i][j]));
function compat(e,f){if(new Set([...e,...f]).size<4)return false;for(let a=0;a<2;a++)for(let b=0;b<2;b++)if(G[e[a]][f[b]]&&G[e[1-a]][f[b]]&&G[e[a]][f[1-b]])return false;return true}
function support(anchor){
 const cand=pairs.filter(f=>!compat(anchor,f)), H=V.map(()=>new Map());
 cand.forEach(([i,j],k)=>{H[i].set(j,k);H[j].set(i,k);});
 const R=[];
 for(let x=0;x<81;x++)for(let y=x+1;y<81;y++){
  const row=[];
  for(let n=0;n<81;n++){
   if(G[x][n]&&H[n].has(y))row.push(H[n].get(y));
   if(G[y][n]&&H[x].has(n))row.push(H[x].get(n));
  }
  if(row.length)R.push(row);
 }
 const live=new Set(cand.map((_,i)=>i)), steps=[];
 for(;;){const before=live.size;
   const K=new Set(R.map(row=>row.filter(i=>live.has(i))).filter(row=>row.length===1).map(row=>row[0]));
   K.forEach(i=>live.delete(i));if(before===live.size)break;steps.push(K.size);
 }
 return [cand.length,steps,live.size,live.has(cand.findIndex(p=>String(p)===String(anchor)))];
}
for(let t=1;t<=2;t++)console.log(t,support(pairs.find(([x,y])=>x===0&&D(x,y)===t)));
for(let t=1;t<=2;t++){
 const [n,r,k,has]=support(pairs.find(([x,y])=>x===0&&D(x,y)===t));
 if(n!==290||String(r)!=="98,88,60,44"||k!==0||has)throw Error("peel certificate");
}
```
