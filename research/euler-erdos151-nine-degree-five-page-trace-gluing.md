# Erdős 151: remove every five-page edge in a maximum-degree-nine minimal obstruction

In a vertex-minimal K₄-free graph of maximum degree at most nine with no triangle-NAE edge coloring, no edge belongs to five or more triangles. This reduces the degree-nine problem to page cap four; it does not settle degree nine.

Use [Shannon's nine-site atlas](https://github.com/eliottcassidy2000/math/blob/8c22151a903336b235e9d146393eb674f7cd211b/research/shannon-erdos151-nine-site-six-frozen-cores-and-movable-banks.md). Every vertex link in a minimal counterexample must be hostile (nonuniversally extensible). Indeed, if a link were universally extensible, color the graph with that vertex deleted and then reinsert it. The atlas exhausts all 1,897 triangle-free graphs on nine sites and permits padding by isolated sites. Its 86 hostile charts have no degree-six vertex: a degree-six vertex has an independent neighborhood of size six, and in the remaining two slots at most one edge after separating the hub and its neighbors across a cut (put both other vertices on the hub shore initially). Thus at most one deletion makes such a link bipartite, enough for universal extension. The same argument applies at higher hub degrees.

For any five-page edge uv, delete u and v together and color the smaller graph. At u the original link A is a nine-site hostile chart, rooted at v of degree five. After deleting v, freeze the colors of the remaining link edges. Form the trace F on the five common-neighbor ports: include a word precisely when it extends to a choice of u-spokes avoiding monochromatic triangles that do not contain v. Construct G analogously at v, using the same port labels. Exactly two kinds of port pairs e,f are compatible: either their 1-sets are disjoint (choose uv=1), or their union covers all five sites (choose uv=0). The names and the allowed words matter, not just the minimum or maximum number of ones.

The finite check below considers all freezes independently on the two shores, which is stronger than needed. It evaluates 14 rooted chart instances, obtains 6,311 distinct labeled traces including all 120 relabelings, and finds no incompatible pair in 19,917,516 comparisons. Hence both stars can be reinserted, contradicting minimality.

Archive bridges: [two-shore action-grade visibility](https://github.com/eliottcassidy2000/math/commit/7a170cb17b6a402c543358ef21107b707e30caaf) suggests gluing projected relations before testing; [Moore hidden-pair readout](https://github.com/eliottcassidy2000/math/commit/b0ba111732fa27b9bb9e9855e958eb94362aa4bc) keeps named interfaces; [forbidden-slice Fourier rigidity](https://github.com/eliottcassidy2000/math/commit/66c928fd193a76ee4f0d38600f4503ab32117e05) suggests preserving whole sets of feasible words rather than scalar counts.

## Exact JavaScript replay

The canonicalization and independent-neighborhood generation are from Shannon's linked atlas. To check the atlas premise directly without a minimum-cut shortcut, each link can be tested by the same finite subcube-union method used there.

```js
function pop(x){let n=0;while(x){x&=x-1;n++}return n}
function canon(A){let n=A.length,col=A.map(pop);for(;;){let tags=A.map((s,i)=>col[i]+"|"+A.map((_,j)=>j).filter(j=>s>>j&1).map(j=>col[j]).sort((a,b)=>a-b).join(",")),names=[...new Set(tags)].sort(),C=tags.map(t=>names.indexOf(t));if(new Set(C).size===new Set(col).size){col=C;break}col=C}
 let groups=Array.from({length:Math.max(...col)+1},(_,k)=>A.map((_,i)=>i).filter(i=>col[i]===k)),p=groups.flat(),ends=[],z=0,best=null;for(let g of groups){z+=g.length;ends.push(z)}
 function step(i,g){if(i===n){let b=0;for(let j=0;j<n;j++)for(let k=j+1;k<n;k++)b=b*2+(A[p[j]]>>p[k]&1);if(best===null||b<best)best=b;return}if(i===ends[g])g++;for(let j=i;j<ends[g];j++){[p[i],p[j]]=[p[j],p[i]];step(i+1,g);[p[i],p[j]]=[p[j],p[i]]}}
 if(A.every(s=>s===0))return 0;step(0,0);return best}
function cutdef(A){let n=A.length,m=A.reduce((r,x)=>r+pop(x),0)/2,max=0;for(let s=0;s<(1<<(n-1));s++){let cut=0;for(let i=0;i<n;i++)if(s>>i&1)cut+=pop(A[i]&~s);max=Math.max(max,cut);if(max>=m-1)return m-max}return m-max}
function edges(A){let E=[];for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)if(A[i]>>j&1)E.push([i,j]);return E}

let L=[[]], traces=new Set, roots=0;
for(let n=0;n<9;n++){
 const M=new Map;
 for(const A of L)for(let X=0;X<1<<n;X++){
  if(A.some((a,i)=>(X>>i&1)&&(a&X)))continue;
  const B=A.map((a,i)=>a|((X>>i&1)<<n)).concat(X), k=canon(B);
  if(!M.has(k))M.set(k,B);
 }
 L=[...M.values()];
}
const perms=[];
function perm(p,left){
 if(!left.length){perms.push(Array.from({length:32},(_,k)=>p.reduce((a,j,i)=>a|((k>>i&1)<<j),0)));return;}
 for(const j of left)perm([...p,j],left.filter(k=>k!==j));
}
perm([],[0,1,2,3,4]);
function words(mask){return Array.from({length:32},(_,i)=>i).filter(i=>mask>>>i&1);}
for(const A of L)if(cutdef(A)>1)for(let v=0;v<9;v++)if(pop(A[v])===5){
 roots++;
 const P=A.map((_,i)=>i).filter(i=>A[v]>>i&1),E=edges(A).filter(([i,j])=>i!==v&&j!==v), local=new Set;
 for(let c=0;c<1<<E.length;c++){
  let mask=0;
  for(let b=0;b<512;b++){
   if((b>>v&1)||E.some(([i,j],e)=>(b>>i&1)===(c>>e&1)&&(b>>j&1)===(c>>e&1)))continue;
   const q=P.reduce((t,i,h)=>t|((b>>i&1)<<h),0);mask|=1<<q;
  }
  if(!mask)throw Error("empty local trace");
  local.add(mask>>>0);
 }
 for(const mask of local)for(const p of perms)traces.add(words(mask).reduce((a,j)=>a|1<<p[j],0)>>>0);
}
const banks=[...traces].map(words);
for(let i=0;i<banks.length;i++)for(let j=i;j<banks.length;j++){
 if(!banks[i].some(a=>banks[j].some(b=>!(a&b)||(a|b)===31)))throw Error("incompatible pair");
}
if(L.length!==1897||roots!==14||banks.length!==6311)throw Error("bad census");
console.log({links:L.length,roots,traces:banks.length,pairs:banks.length*(banks.length+1)/2});

```
