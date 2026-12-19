# Four exceptional erasure panels in both sharp two-loss cubes

2026-12-19. Riemann's [classification of density-one-eighth binary-spanning banks with two hidden ternary rank losses](https://github.com/eliottcassidy2000/math/blob/10b8927eaf5239635b7464c99dbe88e01fef6b40/research/riemann-punctured-cube-two-loss-minimal-seven-bit-extremizers.md) leaves two active masks, of width seven and eight, plus unrestricted free bits. This note computes exact robustness on both classified models. Rank means the dimension of the space of affine coordinate evaluations, using rows (1,x).

| Active width | Rows | First binary rank loss | First ternary rank loss |
|---:|---:|---:|---:|
| 7 | 16 | 2 erasures | 6 erasures |
| 8 | 32 | 4 erasures | 12 erasures |

For either shape there are exactly four minimum binary supports, disjoint and occupying half the bank. Call them panels. The minimum ternary supports are exactly the four unions of three panels. More strongly, deleting any j whole panels (and nothing else) loses exactly j binary ranks and max(0,j−2) ternary ranks. Thus two erased panels leave the original ternary rank untouched even though two independent binary directions are gone. This compares losses relative to each field's *own* starting rank.

The exact support lists from the mask definitions are:

- Seven-bit panels: {56,88}, {110,118}, {2,4}, {31,97}.
- Eight-bit panels: {79,112,143,176}, {19,35,220,236}, {4,8,247,251}, {61,62,193,194}.

Over F_2 the evaluations supported on the four panels have dimension four and the four indicator words form a basis. Over F_3 the corresponding space has dimension two. Projection onto any one panel has a one-dimensional kernel, and the four kernels are distinct (no nonzero word vanishes on two panels). Every panel therefore carries just one scalar after fixed rescaling, and the two-dimensional supported code is the ternary [4,2,3] projective-line code. Binary switches and ternary locality separate sharply in a family already extremal for rank loss.

Appending any number h of free bits multiplies both first-loss erasure distances by 2^h and replaces every minimum support by its full fibers. Indeed, an affine evaluation depending on any free bit is nonzero on at least one of the two choices of that bit for every setting of the others and every original row. Its weight is at least half the full bank, strictly above either minimum proportion. And an evaluation supported only on whole exceptional panels cannot depend on a free bit, since it vanishes identically on each fiber outside those panels. Thus the same rank-loss law holds on whole expanded panels. These are exact finite field statements, not a field-descent construction or a solution outside the classified extremizers.

## Exact replay

Enumerate every affine coefficient word over the field and deduplicate its evaluation, then count weights and support-contained subspaces. Nonzero supported word existence is equivalent to a rank drop on deleting its support by the kernel of restriction.

```js
function banks(){
 const configs=[[[[1,0],[0,1],[0,1],[1,1],[1,1],[1,-1],[1,-1]],[1,0]],[[[1,0],[1,0],[0,1],[0,1],[1,1],[1,1],[1,-1],[1,-1]],[0,0]]];
 const ans=[];
 for(const [V,b] of configs){
  let W=[],n=V.length;for(let x=0;x<2**n;x++)if([0,1].every(j=>V.reduce((s,v,i)=>s+(((x>>i&1)*2)-1)*v[j],-b[j])%3===0))W.push(x);
  const data=[];
  for(const p of [2,3]){
   const seen=new Set(), hist={},support={},events=[];
   for(let m=0;m<p**(n+1);m++){
    let ds=[],x=m;for(let i=0;i<=n;i++){ds.push(x%p);x=Math.floor(x/p);}
    let row=W.map(y=>ds.slice(1).reduce((s,a,i)=>s+a*(y>>i&1),ds[0])%p);
    const key=row.join("");if(seen.has(key))continue;seen.add(key);
    const z=row.flatMap((a,i)=>a?[W[i]]:[]);hist[z.length]=(hist[z.length]??0)+1;
    if(z.length){const k=z.join(",");(support[z.length]??=new Set()).add(k);}
   }
   const min=Object.keys(hist).map(Number).filter(x=>x>0).sort((a,b)=>a-b)[0];
   data.push([p,min,hist,[...support[min]]]);
  }
  ans.push({n, W, data});
 }
 return ans;
}
const Z=banks();
for(const z of Z){
 const n=z.n,W=z.W,blocks=z.data[0][3].map(a=>a.split(",").map(Number));
 if(blocks.length!==4||new Set(blocks.flat()).size!==W.length/2||
    z.data[0][1]!==W.length/8||z.data[1][1]!==3*W.length/8)throw Error("minima");
 const key=a=>[...a].sort((x,y)=>x-y).join(",");
 const unions=blocks.map((_,i)=>key(blocks.filter((_,j)=>i!==j).flat())).sort().join("|");
 if(unions!==z.data[1][3].map(a=>key(a.split(",").map(Number))).sort().join("|"))throw Error("ternary triples");
 for(const p of [2,3]){
  const words=new Set();
  for(let m=0;m<p**(n+1);m++){
   let ds=[],x=m;
   for(let j=0;j<=n;j++){ds.push(x%p);x=Math.floor(x/p);}
   words.add(W.map(y=>ds.slice(1).reduce((s,a,i)=>s+a*(y>>i&1),ds[0])%p).join(""));
  }
  if(words.size!==p**(p===2?n+1:n-1))throw Error("starting rank");
  for(let q=0;q<16;q++){
   const selected=blocks.filter((b,i)=>q>>i&1), D=new Set(selected.flat());
   const c=[...words].filter(w=>[...w].every((v,i)=>v==="0"||D.has(W[i]))).length;
   if(c!==p**(p===2?selected.length:Math.max(0,selected.length-2)))throw Error("panel rank law");
  }
 }
}
```
