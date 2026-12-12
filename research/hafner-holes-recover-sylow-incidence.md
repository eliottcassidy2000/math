# Hafner's minimum holes recover the Sylow granularity and give a saturated rank-127 lattice

The four retained lines on each of the [1,750 minimum nonnegative holes](https://github.com/eliottcassidy2000/math/commit/5f5c94ed00333c78801dc78c03bc9e840877f4a8) are **exactly the four lines through one Sylow point** in the existing repair incidence. This is a bijection of incidence structures on the original 1,750 line labels, not only a count of both kinds of objects. In the witness chart an exact half-sum then gives a new integer matrix whose image is saturated of rank **127**. It loses 21 rational read directions compared with the saturated rank-148 line chart, not an additional Smith digit.

## The two inverse dictionary entries

Let D have rows indexed by Sylow points and columns by retained lines; a row has four ones. Let B be the 150-by-1,750 witness–line incidence from [Riemann's reconstruction](https://github.com/eliottcassidy2000/math/commit/41b2b2931704f6cb79c02040ff1be0f251e5bd0e). Let M have one column per minimum hole, with a one at each of its six demanded coordinates.

From the witness-partition chart, build the partial symbol matrix and extract each checkerboard's actual four **line IDs**. Independently, build the [Sylow–line incidence](https://github.com/eliottcassidy2000/math/commit/8b7c4a4245857db06ef0b75b314e2a7bc6c83397) via its four-point cliques and transpose it to list the four line IDs through each point. The exact comparison in Replay A gives equality as sets of quadruples, with neither side repeating. Thus, using the resulting matching of the columns,
```
2M = B Dᵀ .
```
Every entry of the product is literally 0 or 2. Conversely, given a line chart alone, the checkerboard extraction recovers D up to renaming its rows; in the other direction [the shortest parity witnesses](https://github.com/eliottcassidy2000/math/commit/d01055bfb9a0fdbe0ac38f5727176e35da180c84) recover the three 50-object parts from D. This also says exactly which physical structure is being passed through the nonlinear checkerboard extraction. It does not identify the 150-object chart with the original 525-object chart.

## The exact image of the half-incidence

Write R for the witness-overlap adjacency. Let J_s have a one for pairs in the same chart (including the diagonal), and J_c a one for cross-chart pairs. Replay B verifies the entrywise identity
```
M Mᵀ = 90 I − R − R² + 50 J_s + 28 J_c .
```
For example, the diagonal is 70, an internal Hafner edge contributes 10, and a cross-chart overlap contributes 4; all other off-diagonal entries vanish. On vectors summing to zero within every chart the Gram is `90 I − R − R²`. The R-bands there are −10, 0, 5, of dimensions 21, 84, 42. Thus on those bands its eigenvalues are 0, 90, 60. On chart constants the all-constant direction gives 420, and the two chart differences give zero. Rank is 127.

Only primes 2, 3, 5, 7 can obstruct saturation. Indeed, for any other prime the polynomial projector to the nonzero Gram bands is p-integral, using the invertible constant term of `h(X)=(X−90)(X−60)(X−420)` in `I−h(MMᵀ)/h(0)`. Its image lies in the p-local column span of M and is the whole saturated rational image locally. Replay B checks rank 127 also at each of the four exceptional primes. Hence the only conditions for a signed hole filling are equal chart totals and vanishing projection onto the 21-dimensional R-eigenspace at −10. In particular the image of M has free quotient of rank 21 inside the image of B. This does not fill the nonnegative holes of B and does not transfer the single mod-2 Smith defect of D to M.

## Archive connections

- [Split congruence orders](https://github.com/eliottcassidy2000/math/commit/378562cdc55df2fb49c7ceaf50c15fa3f9f2870b) motivated checking a rational seam separately from an integral one. The half-incidence kills a full band while all four exceptional residue tests retain rank.
- [Hamilton atoms in tournament metagraphs](https://github.com/eliottcassidy2000/math/commit/47dd75f996957cb2e584ab2902b52c8faf86e5af) motivated preserving marks through a smaller carrier. Here an unmarked 4-edge count is replaced by equality of the actual line IDs.
- [Nonnormal norm forms](https://github.com/eliottcassidy2000/math/commit/1f3fe5037fadae6f21dc2825d255a1b1018b766c) motivated testing the actual integer index instead of inferring it from the Gram spectrum. The test is local over four residue fields; it does not construct an absolute shtuka.

## Replay A

Use the complete setup specified in the [minimum witness replay](https://github.com/eliottcassidy2000/math/commit/d01055bfb9a0fdbe0ac38f5727176e35da180c84) through the final coclique bipartition. Execute:
```js
const parts=new Map();for(let i=0;i<50;i++)parts.set(Z[i],0);
for(let i=0;i<100;i++)parts.set(hundred[i],1+col[i]);
const hx=pools.flat(), hyp=lines.map(()=>Array(3).fill(-1));
for(let i=0;i<hx.length;i++)for(const l of hx[i])hyp[l][parts.get(hx[i])]=i;
const hm=new Map(hyp.map(([r,s,t],i)=>[r+","+s,[t,i]])), holes=new Set();
for(let i=0;i<hyp.length;i++)for(let j=0;j<i;j++){
 const [r,s,t]=hyp[i],[u,v,w]=hyp[j];if(t!==w||r===u||s===v)continue;
 const a=hm.get(r+","+v),b=hm.get(u+","+s);if(a&&b&&a[0]===b[0]&&a[0]>t)holes.add([i,j,a[1],b[1]].sort((a,b)=>a-b).join());
}
const dualSet=new Set(lookup.map(q=>q.join()));
if(holes.size!==1750||dualSet.size!==1750||[...holes].some(s=>!dualSet.has(s)))throw Error("transposed physical incidence");
console.log(holes.size);
```

## Replay B

Start with the [independent pentagon–pentagram replay](https://github.com/eliottcassidy2000/math/commit/5f5c94ed00333c78801dc78c03bc9e840877f4a8) up to, but not including, its length-three permutation list `const P=`. This constructs the coordinate triples and all checkerboards. Append:
```js
const J=X.map(([a,b,c])=>[a[0],b[0],a[1],b[1],a[2],c]);const M=Array.from({length:150},()=>new Int16Array(150));
for(const j of J)for(const a of j)for(const b of j)M[a][b]++;
const rho=Array.from({length:150},()=>Array(150).fill(0));for(const j of L)for(const a of j)for(const b of j)rho[a][b]++;
const chart=i=>i<50?0:1+color[i-50];
const R=rho.map((row,i)=>row.map((n,j)=>i===j?0:n));
for(let i=0;i<150;i++)for(let j=0;j<150;j++){
 const r2=R[i].reduce((s,z,k)=>s+z*R[k][j],0);
 const target=(i===j?90:0)-R[i][j]-r2+(chart(i)===chart(j)?50:28);
 if(M[i][j]!==target)throw Error("Gram identity");
}
function modRank(p,e){
 let m=p**e;const A=J.map(j=>{const a=new Uint16Array(150);for(const i of j)a[i]=1;return a;});const ns=[];let r=0;
 for(let v=0;v<e;v++){
  const base=r;
  for(let c=0;c<150;c++){
   let j=r;while(j<A.length&&A[j][c]%p===0)j++;
   if(j===A.length)continue;
   [A[r],A[j]]=[A[j],A[r]];const w=A[r];let z=1;while(w[c]*z%m!==1)z++;
   for(let k=0;k<150;k++)w[k]=w[k]*z%m;
   for(j=r+1;j<A.length;j++){const a=A[j],u=a[c];if(u)for(let k=0;k<150;k++)a[k]=(a[k]+m-u*w[k]%m)%m;}r++;
  }
  ns.push(r-base);m/=p;
  for(let j=r;j<A.length;j++)for(let k=0;k<150;k++){if(A[j][k]%p)throw Error("pivot");A[j][k]/=p;}
 }
 return ns;
}
const dims=[2,3,5,7].map(p=>modRank(p,1)[0]);
if(dims.some(r=>r!==127))throw Error("rank loss");
console.log(dims);
```
