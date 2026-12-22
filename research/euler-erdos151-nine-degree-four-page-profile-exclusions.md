# Five removable four-page profiles at degree nine

Use the [nine-site hostile link atlas](https://github.com/eliottcassidy2000/math/commit/8c22151a903336b235e9d146393eb674f7cd211b) and [five-page elimination](https://github.com/eliottcassidy2000/math/commit/93a38250f2644cedc9b586cdbf812d64c2c95291). A vertex-minimal K₄-free selector obstruction of maximum degree nine has page cap four and hostile links. For a four-page edge uv, the four common-neighbor ports x have the same individually named page counts on both shores: the degree of x in the link at u is the number of triangles on ux, which may differ from the number on vx. Thus matching the two page profiles is **not** automatically valid. A valid conditional version follows.

If the four ports have the same page count on ux as on vx, simultaneously for all x, and the sorted common profile is one of 1223, 2222, 2223, 2224, 2244, then uv can be removed and both stars put back around every coloring of the smaller graph. This excludes these equal-port profiles in a minimal obstruction. For 2244 in particular, such a seam touches exactly two all-four-page triangles, one at each of the ports labeled 4.

The replay groups exact feasible four-bit words by the ordered port profile, checks every pair after matching like labels, and records empty traces separately. The corresponding named trace bank sizes are 33,223,657,145,60. The other twelve profiles fail this independent-bank test; that need not be a graph-level obstruction. The test only uses triangle-free link charts and arbitrary frozen edge colors, not any compatibility restrictions across the two charts.

Shannon’s [Platonic catalog](https://github.com/eliottcassidy2000/math/commit/418708d1b0ac13b147a6d4493fd3e37162d0123e) explains why keeping the individual port labels is valuable. Archive analogues: [theta named arm ports](https://github.com/eliottcassidy2000/math/commit/4566a43330ddd0c28dbdae397aa038b00cc8f874), [7×13 relative cohomology flux boundary](https://github.com/eliottcassidy2000/math/blob/c98d7735615e45fe0a73892a685995fd6124955e/07-reflections/private-support-seven-by-thirteen-relative-cohomology-flux-boundary-codex-20260815.md), [matching two shores](https://github.com/eliottcassidy2000/math/commit/54c3ef00a0c7aa7a1650b2295eecc7332892a204).

```js
function pop(x){let n=0;while(x){x&=x-1;n++}return n}
function canon(A){let n=A.length,col=A.map(pop);for(;;){let tags=A.map((s,i)=>col[i]+"|"+A.map((_,j)=>j).filter(j=>s>>j&1).map(j=>col[j]).sort((a,b)=>a-b).join(",")),names=[...new Set(tags)].sort(),C=tags.map(t=>names.indexOf(t));if(new Set(C).size===new Set(col).size){col=C;break}col=C}
 let groups=Array.from({length:Math.max(...col)+1},(_,k)=>A.map((_,i)=>i).filter(i=>col[i]===k)),p=groups.flat(),ends=[],z=0,best=null;for(let g of groups){z+=g.length;ends.push(z)}
 function step(i,g){if(i===n){let b=0;for(let j=0;j<n;j++)for(let k=j+1;k<n;k++)b=b*2+(A[p[j]]>>p[k]&1);if(best===null||b<best)best=b;return}if(i===ends[g])g++;for(let j=i;j<ends[g];j++){[p[i],p[j]]=[p[j],p[i]];step(i+1,g);[p[i],p[j]]=[p[j],p[i]]}}
 if(A.every(s=>s===0))return 0;step(0,0);return best}
function cutdef(A){let n=A.length,m=A.reduce((r,x)=>r+pop(x),0)/2,max=0;for(let s=0;s<(1<<(n-1));s++){let cut=0;for(let i=0;i<n;i++)if(s>>i&1)cut+=pop(A[i]&~s);max=Math.max(max,cut);if(max>=m-1)return m-max}return m-max}
function edges(A){let E=[];for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)if(A[i]>>j&1)E.push([i,j]);return E}


let L=[[]];
for(let n=0;n<9;n++){
 const M=new Map;
 for(const A of L)for(let X=0;X<1<<n;X++){
  if(A.some((a,i)=>(X>>i&1)&&(a&X)))continue;
  const B=A.map((a,i)=>a|((X>>i&1)<<n)).concat(X),k=canon(B);
  if(!M.has(k))M.set(k,B);
 }
 L=[...M.values()];
}
const P=[], banks=new Map; let roots=0;
function perm(p,left){if(!left.length)P.push(p);else for(const j of left)perm([...p,j],left.filter(k=>k!==j));}
perm([],[0,1,2,3]);
function words(m){return Array.from({length:16},(_,i)=>i).filter(i=>m>>i&1);}
for(const A of L)if(cutdef(A)>1 && A.every(a=>pop(a)<=4)){
 for(let v=0;v<9;v++)if(pop(A[v])===4){
  roots++;
  const F=A.map((_,i)=>i).filter(i=>A[v]>>i&1);
  const E=edges(A).filter(([a,b])=>a!==v&&b!==v),all=new Map();
  for(let s=0;s<512;s++)if(!(s>>v&1)){
   let free=0,fixed=0;
   for(let j=0;j<E.length;j++){const [a,b]=E[j];if((s>>a&1)!==(s>>b&1))free|=1<<j;else if(!(s>>a&1))fixed|=1<<j;}
   const w=F.reduce((t,i,h)=>t|((s>>i&1)<<h),0);
   for(let q=free;;q=(q-1)&free){all.set(fixed|q,(all.get(fixed|q)??0)|(1<<w));if(!q)break;}
  }
  for(const p of P){
   const k=p.map(i=>pop(A[F[i]])).join("");
   if(k!==[...k].sort().join(""))continue;
   if(!banks.has(k))banks.set(k,new Set);
   if(all.size!==1<<E.length)banks.get(k).add(0);
   for(const m of new Set(all.values())){
    const n=words(m).reduce((t,w)=>t|1<<p.reduce((s,j,i)=>s|((w>>j&1)<<i),0),0);
    banks.get(k).add(n);
   }
  }
 }
}
const good=[];
for(const[k,N]of banks){
 const B=[...N].map(words);
 if(B.every((A,i)=>B.slice(i).every(D=>A.some(a=>D.some(d=>!(a&d)||(a|d)===15)))))good.push([k,N.size]);
}
if(roots!==121||banks.size!==17)throw Error("unexpected census");
console.log(good.sort());

```
