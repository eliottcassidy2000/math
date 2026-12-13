# The fixed-edge Chan–Pak quotient has a degree-seven map in only one dimension

Let X be the transitive flag of the [16-vertex upper board at p=9,960,169](https://github.com/eliottcassidy2000/math/commit/263af8c773760b3c49d84398732faa5ce0b46826), and let Y=X/C₇ under the diagonal seven-rotation. Both are simply connected, and the fixed set upstairs is an edge, so this is not a genuine seven-sheet covering. Previous work gives [the upper integral homology](https://github.com/eliottcassidy2000/math/commit/1d1b3f19bc4c09681ce6eeccbec5e399ee3ad24e) and the quotient mod-two ranks. The following computes the **map**, integrally:

* Both X and Y have reduced integral homology Z in dimensions 3 and 4, zero elsewhere.
* With suitable generators, the quotient induces multiplication by **1 in H₃** and by **7 in H₄**.
* The homotopy cofiber of X→Y is a Moore space M(Z/7,4), realized by attaching a five-cell to S⁴ by a degree-seven map.

The last claim follows from the cofiber exact sequence: its reduced integral homology is Z/7 in dimension 4 only, and it is simply connected by van Kampen. Iterated Hurewicz identifies π₄ with H₄. Represent its generator by a map from S⁴; its sevenfold multiple is null, so the map extends to the displayed Moore space. This is a homology equivalence between simply connected CW spaces and hence a homotopy equivalence.

This recovers a seven-torsion attachment obstruction even though the quotient does not acquire cyclic fundamental group and neither endpoint has any integral homology torsion. Over F₂ both induced maps are isomorphisms. Over F₇ the map in degree 4 is zero but the map in degree 3 is not. This is a concrete Chan–Pak example where the bonding map contains information not present in the endpoint Betti reads, as in the [Alexander exterior-tower distinction](https://github.com/eliottcassidy2000/abstract-structures/commit/1dba4dff86cde41c7e0b5f54ccfd186b336ce48d).

## Exact integral reduction

Orient every transitive face by its unique tournament order. A rotation preserves those orientations, so the quotient map on cells sends a face to its orbit with coefficient +1. A stable simplex is fixed pointwise, since its order is rigid; hence quotient cellular chains are given by the orbit cells, even when separate faces of one simplex project to the same cell. Boundary coefficients for such faces are added with their signs.

Cancel a unit entry p=±1 of ∂σ at τ. For each other column u subtract (∂u)_τ/p times σ from its chosen lift and the corresponding multiple of ∂σ from its boundary. Delete σ and τ. In the lower chain degree, projection is x↦x−(x_τ/p)∂σ with the removed coordinate omitted; in the upper degree it deletes the σ coordinate. This is integral elementary chain equivalence. The changes in adjacent matrices are simply deletion of the indicated column or row after these basis choices, using ∂²=0. The replay checks no residual boundary remains; it retains lifts of the two surviving generators upstairs and projects their orbit images through the recorded cancellations downstairs.

The nonzero-dimensional surviving cell masks upstairs and downstairs, respectively, are 49176 and 32932 in dimension 3, and 33560 and 33448 in dimension 4. The lifted generators use 24 and 60 simplices respectively. These masks name residual bases, not single-simplex cycles.

```js
function calc(quo){
const A=[142,284,568,1136,2145,4163,8199,19326,22141,27771,22775,29039,25311,17855,32895,16383],n=16,N=1<<n,trees=new Int8Array(N).fill(-1),F=Array.from({length:n+1},()=>[]);trees[0]=0;
const rot=i=>i<7?(i+1)%7:i<14?7+(i-6)%7:i;
for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(((A[i]>>j)&1)!==((A[rot(i)]>>rot(j))&1))throw Error("not rotation");
function spin(s){let t=0;for(let u=s;u;u&=u-1)t|=1<<rot(31-Math.clz32(u&-u));return t;}
function canon(s){if(!quo)return s;let a=s,z=s;for(let i=1;i<7;i++){z=spin(z);a=Math.min(a,z);}return a;}
const pc=s=>s.toString(2).replace(/0/g,"").length;
for(let s=1;s<N;s++)for(let t=s;t;t&=t-1){const b=t&-t,j=31-Math.clz32(b);if(trees[s^b]>=0&&(A[j]&(s^b))===(s^b)){trees[s]=j;if(canon(s)===s)F[pc(s)].push(s);break;}}
const size=F.map(a=>a.length),live=F.map(a=>new Set(a)),moves=[],res=[],ops=[],L=live.map((set,k)=>new Map([...(k===4||k===5&&!quo?set:[])].map(s=>[s,new Map([[s,1]])])));
function boundary(s){let a=new Map,t=s,i=0;while(t){const j=trees[t],sy=canon(s^(1<<j));a.set(sy,(a.get(sy)||0)+(i%2?-1:1));t^=1<<j;i++;}return a;}
for(let k=2;k<=n;k++){
 let count=0;const C=new Map,R=new Map;for(const v of live[k-1])R.set(v,new Set());
 for(const s of live[k]){let b=boundary(s);for(const [v,d] of b)if(d&&R.has(v))R.get(v).add(s);else b.delete(v);C.set(s,b);}
 while(true){
 let best=null,score=Infinity;
 for(const [s,a] of C){for(const [t,p] of a)if(Math.abs(p)===1){const z=(a.size-1)*(R.get(t).size-1);if(z<score){score=z;best=[s,t,p];}if(!score)break;}if(!score)break;}
 if(!best)break;
 const [s,t,p]=best, a=C.get(s); if(quo)ops.push([k,s,t,p,[...a]]);
 for(const u of R.get(t)){
  if(u===s)continue;const b=C.get(u),q=b.get(t)*p;if(!quo&&(k===4||k===5)){const vs=L[k].get(u);for(const [i,c] of L[k].get(s)){const j=(vs.get(i)||0)-q*c;if(j)vs.set(i,j);else vs.delete(i);}}
  for(const [v,d] of a){const c=(b.get(v)||0)-q*d;if(!Number.isSafeInteger(c))throw Error("overflow");if(c){b.set(v,c);R.get(v).add(u);}else{b.delete(v);R.get(v).delete(u);}}
 }
 for(const v of a.keys())R.get(v).delete(s);
 R.delete(t);C.delete(s);live[k].delete(s);live[k-1].delete(t);count++;
 }
 moves.push(count);res.push([...C].flatMap(([s,c])=>[...c].map(([t,b])=>[s,t,b])));
}
return {size,moves,res,final:live.map(x=>x.size),live,ops,L,canon};
}
const X=calc(false),Y=calc(true);
for(const Z of [X,Y])if(Z.final.slice(1,9).join()!=="1,0,0,1,1,0,0,0"||Z.res.some(x=>x.length))throw Error("nonzero remainder");
const ans=[];
for(const k of [4,5]){
 const gen=[...X.live[k]][0],g=[...Y.live[k]][0],u=X.L[k].get(gen),v=new Map();
 for(const [x,a] of u){const c=Y.canon(x);v.set(c,(v.get(c)||0)+a);}
 for(const [i,s,t,p,B] of Y.ops){
  if(i===k)v.delete(s);
  if(i===k+1){
   const a=(v.get(t)||0)*p;
   for(const [z,b] of B){const x=(v.get(z)||0)-a*b;if(x)v.set(z,x);else v.delete(z);}
  }
 }
 const rows=[...v].filter(([,a])=>a);
 if(rows.length!==1||rows[0][0]!==g)throw Error("map did not reduce");
 ans.push([k-1,gen,g,u.size,rows[0][1]]);
}
if(JSON.stringify(ans)!=="[[3,49176,32932,24,1],[4,33560,33448,60,7]]")throw Error("map");
console.log(ans);
```
