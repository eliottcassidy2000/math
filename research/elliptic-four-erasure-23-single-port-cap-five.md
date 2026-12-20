# At most five single-port seven-rows in the 23-lane QR frame

Combine [Euler's forced-parity exclusion](https://github.com/eliottcassidy2000/math/blob/152dd9e5fb1c749118dceed7b84d8c26d76a0766/research/euler-elliptic-four-erasure-23-forced-port-excluded.md) with the [same-port compatibility census](https://github.com/eliottcassidy2000/math/blob/dbaf5c5fe0c83d20113e008b4db802f8f817ac22/research/elliptic-four-erasure-23-qr-port-parity-collisions.md). Among the other rows relative to a pinned weight-seven row, **at most five** can have outside weight six and inside weight one. This is sharp for the following finite relaxation; it is not a realization by a whole bank. At least one, two or three of the other weight-seven rows must therefore have *zero or two inside sites* when the total number of weight-seven rows is seven, eight or nine respectively. Four-erasure optimum remains 23 or 24.

## Joint port assignment

For each of the 44 QR six-sets t, form the domain of linear functionals L satisfying L(u)=1 on every outside word u with exactly two sites off t. Drop the outside parity functional, whose coordinate mask in the basis below is 255: Euler's result excludes that choice at any occupied port. Every remaining same-port group has size at most two, because triples force the outside parity. Two different single-port rows must have outside intersection at most two, dropping to at most one if their port is the same. Their outside words must be independent.

The key extra condition is evaluated on **every** chosen six-set, not just the tight ones: the functional for a port reads zero on the outside word of a row using that port, and one on the outside word of a row using a different port. This follows immediately by evaluating the parity of the six free inside coordinates on a word with a single inside one. Thus adding a row simultaneously prunes every previously opened port domain. The code tries outside words in increasing order and first-appearance order for the unnamed ports. Whenever a row arrives, reuse an admissible existing port or open the next unused one. Its own domain intersects the domain of the port, and all domains are updated by the cross-port evaluations. This is exhaustive for the relaxation; no constraint concerning the still-unknown other rows is assumed.

The exact counts by number of selected independent rows are 1, 44, 582, 2152, 1826, 224, 0 at depths 0 through 6. A five-row witness in generator-selector coordinates has outside selectors 3,6,12,57,216 and port groups {3}, {6,57}, {12}, {216}; choose functionals 91,246,45,138 respectively. These finite fields and port selectors describe a local routing constraint only, not rational rank.

```js
const verdict = (()=>{
const B=[313,626,1252,2504,5008,10016,20032,40064],D=[0];for(const g of B)D.push(...D.map(x=>x^g));
const pc=new Uint8Array(65536);for(let x=1;x<65536;x++)pc[x]=1+pc[x&(x-1)];
const bit=(l,t)=>pc[l&t]&1;
const C=Array.from({length:256},(_,t)=>t).filter(t=>pc[D[t]]===6);
const L=new Map(C.map(t=>[t,Array.from({length:255},(_,l)=>l).filter(l=>D.every((u,i)=>!i||i===t||pc[u&~D[t]]!==2||bit(l,i)))]));
const st=Array(9).fill(0),has=new Uint8Array(256);has[0]=1;let max=0,witness;
function dfs(S,W,G,A){
 const n=S.length;st[n]++;
 if(n>max){max=n;witness={S,G};}
 if(n===8)return;
 for(let j=0;j<A.length;j++){
  const t=A[j];if(has[t])continue;
  const B=W.map(x=>x^t),N=A.slice(j+1).filter(u=>pc[D[u]&D[t]]<=2);
  for(let i=0;i<=Math.min(G.length,6);i++){
   let same=i<G.length;
   if(same&&(G[i].rows.length>=2||G[i].rows.some(u=>pc[D[u]&D[t]]>1)))continue;
   let NG=G.map((g,k)=>({rows:k===i?[...g.rows,t]:g.rows,f:g.f.filter(l=>bit(l,t)===+(k!==i))}));
   if(!same)NG.push({rows:[t],f:L.get(t).filter(l=>S.every(u=>bit(l,u)))});
   else NG[i].f=NG[i].f.filter(l=>L.get(t).includes(l));
   if(NG.some(g=>!g.f.length))continue;
   for(let x of B)has[x]=1;
   dfs([...S,t],[...W,...B],NG,N);
   for(let x of B)has[x]=0;
  }
 }
}
dfs([],[0],[],C);return {st,max,witness};
})();
if(verdict.max!==5||String(verdict.st)!=="1,44,582,2152,1826,224,0,0,0")throw Error("census");
console.log(verdict);
```

The [named no-reread Sudoku rule](https://github.com/eliottcassidy2000/math/blob/2fed35df560b77b572bc8b4c0a8b9b4f33392991/research/sudoku-full-stack-six-adaptive-no-rereads.md) separates a shared named address from two individually available reads. The [Schläfli reference cap](https://github.com/eliottcassidy2000/math/blob/ef1b627513fbd9228a67a4105f2ef86400e165f2/research/erdos600-order62-size31-closed-reference-shape-and-matching-cap.md) keeps the actual intersection relation, and the [three-erasure mixed-bank proof](https://github.com/eliottcassidy2000/math/blob/e4edd45afd144a1d54dc6d1f30b4d9aff85b6770/research/elliptic-nine-cm-three-erasure-exact-twenty-lanes.md) shows why checking both independence and all prior named channels matters. Here the shared functional domain is the object that combines those filters.
