# Seven survives as a degree, not as a fundamental group

**Exact on the first 16-vertex core.** Write X for its transitive flag and Y for the quotient by the seven-rotation. Both are homotopy equivalent to S^3 ∨ S^4. But the map X→Y has absolute degree **1 on H_3 and 7 on H_4**. Its mapping cone is the Moore space M(Z/7,4), not contractible. Thus the fixed edge eliminates cyclic monodromy in fundamental group without eliminating the sevenfold integer transit in degree four. Modulo two the two degrees are indistinguishable; modulo seven the degree-four map is zero.

The [fixed-edge proof](https://github.com/eliottcassidy2000/math/commit/263af8c773760b3c49d84398732faa5ce0b46826) gives simple connectivity on both sides. [Euler](https://github.com/eliottcassidy2000/math/commit/1d1b3f19bc4c09681ce6eeccbec5e399ee3ad24e) established the upstairs wedge by integral reduction. We now reduce the quotient integrally and retain the actual quotient map.

Use the unique increasing tournament order on each transitive simplex as its orientation. Translation preserves this order, so the integral quotient cellular chain map sends a face to its orbit generator with sign +1, even if two faces of some cell map to the same orbit. There are no inversions.

Cancel a boundary unit in row i, column j of D_d in consecutive degrees. Write u=D_d[i,j]=±1. The new boundary matrix after deleting those basis coordinates is the integer Schur complement D'[a,b]=D[a,b]−D[a,j]uD[i,b]. On the adjoining matrices one just deletes the canceled coordinates. For the inclusion of an upper-degree cycle, restore old coefficient j by subtracting u times the old pivot row against the surviving coordinates. For the lower-degree projection, replace an old occurrence of coordinate i by −u times the surviving entries of pivot column j. All other coordinates are simply retained or dropped. These are the ordinary integral unit chain cancellations; tracking them is essential because the reduced dimensions alone do not determine the map.

The upstairs ranks from dimensions 1 through 7 are (15,105,371,678,588,196,21), and the quotient ranks are (3,15,53,96,84,28,3). All canceled pivots are units; both reduced differentials are zero, with one integer generator in each of degrees 0,3,4. The two lifted generators have respectively 24 and 60 nonzero simplex mask entries (faces of size 4 and 5). Sending these cycles to quotient face orbits and applying the logged projections gives coefficients +1 and +7 at the two surviving generators for the replay's specific signs.

For either simply connected space, H_2=0 implies π_2=0. Choose a map from S^3 representing the H_3 generator by Hurewicz. In its mapping cylinder pair the relative π_i vanish through i=3, so relative Hurewicz and the relative exact sequences show that π_4 surjects onto H_4: π_3(S^3)→π_3(X) is an isomorphism. The resulting wedge map is a homology equivalence of simply connected CW complexes. The same argument works for Y. For the cone of X→Y, the degree calculation leaves only reduced H_4=Z/7. Its simple connectivity and vanishing lower homology make it 3-connected. A spherical H_4 generator has order seven in π_4; the map from S^4 extends over a degree-seven 5-cell and is a homology equivalence. This proves the claimed Moore space without needing to choose compatible wedge splittings or rule out off-diagonal homotopy terms.

## Replay (Node or V8)

```js
const A=[142,284,568,1136,2145,4163,8199,19326,22141,27771,22775,29039,25311,17855,32895,16383];
const n=A.length,Q=1<<n,ok=new Uint8Array(Q),ord=new Map([[0,[]]]),raw=Array.from({length:n},()=>[]);ok[0]=1;
for(let s=1;s<Q;s++)for(let t=s;t;t&=t-1){
 const b=t&-t,i=31-Math.clz32(b);
 if(ok[s^b]&&((s^b)&A[i])===(s^b)){ok[s]=1;const v=[i,...ord.get(s^b)];ord.set(s,v);raw[v.length-1].push(s);break;}
}
function rot(m){return ((m&63)<<1)|((m>>6)&1)|((m&8064)<<1)|((m>>13&1)<<7)|(m&49152);}
const can=new Uint16Array(Q);for(let s=1;s<Q;s++)if(ok[s]){
 let a=s;for(let t=rot(s);t!==s;t=rot(t))a=Math.min(a,t);can[s]=a;
}
function inc(M,j,v){
 const u=(M.get(j)??0)+v;
 if(!Number.isSafeInteger(u))throw Error("integer precision");
 if(u)M.set(j,u);else M.delete(j);
}
function solve(quot){
 const f=raw.map(x=>x.filter(s=>!quot||s===can[s])),ix=f.map(x=>new Map(x.map((s,i)=>[s,i])));
 const Ws=f.map((x,d)=>x.map(s=>{const M=new Map();if(d)ord.get(s).forEach((v,j)=>{
   const t=s^(1<<v);inc(M,ix[d-1].get(quot?can[t]:t),j%2?-1:1);
 });return M;})),logs=[],ranks=[];
 for(let d=1;d<n;d++){
  const W=Ws[d],prev=Ws[d-1],next=Ws[d+1]??[];let rank=0;
  while(true){
   const sizes=[];for(const C of W)if(C)for(const i of C.keys())sizes[i]=(sizes[i]??0)+1;
   let best=Infinity,p=-1,q=-1;
   for(let j=0;j<W.length;j++){
    const C=W[j];if(!C)continue;
    for(const [i,v] of C)if(Math.abs(v)===1){const w=(C.size-1)*(sizes[i]-1);if(w<best){best=w;p=i;q=j;}}
    if(best===0)break;
   }
   if(p<0)break;
   const P=W[q],u=P.get(p),row=[],col=[...P].filter(([i])=>i!==p).map(([i,v])=>[i,u*v]);
   for(let j=0;j<W.length;j++)if(j!==q&&W[j]?.has(p)){
    const C=W[j],a=C.get(p)*u;row.push([j,a]);C.delete(p);
    for(const [i,v] of P)if(i!==p)inc(C,i,-a*v);
   }
   logs.push({d,p,q,row,col});W[q]=null;prev[p]=null;for(const C of next)C?.delete(q);rank++;
  }
  ranks.push(rank);if(W.some(C=>C?.size))throw Error("residual");
 }
 return {logs,f,ix,rem:Ws.map(W=>W.flatMap((c,j)=>c?[j]:[])),ranks};
}
const U=solve(false),D=solve(true),out=[];
for(const d of [3,4]){
 const W=new Map([[U.rem[d][0],1]]);
 for(let t=U.logs.length-1;t>=0;t--){const v=U.logs[t];if(v.d===d)for(const [j,w] of v.row)inc(W,v.q,-w*(W.get(j)??0));}
 const bd=new Map();
 for(const [j,c] of W){const s=U.f[d][j];ord.get(s).forEach((v,k)=>inc(bd,s^(1<<v),c*(k%2?-1:1)));}
 if(bd.size)throw Error("not a cycle");
 const Z=new Map();for(const [j,c] of W)inc(Z,D.ix[d].get(can[U.f[d][j]]),c);
 for(const v of D.logs){
  if(v.d===d)Z.delete(v.q);
  if(v.d===d+1){const h=Z.get(v.p)??0;Z.delete(v.p);if(h)for(const [i,c] of v.col)inc(Z,i,-h*c);}
 }
 if(Z.size!==1)throw Error("nonunit support");
 out.push([W.size,Z.get(D.rem[d][0])]);
}
const basis="1,0,0,1,1,0,0,0,0,0,0,0,0,0,0,0";
if(U.rem.map(x=>x.length).join()!==basis||D.rem.map(x=>x.length).join()!==basis||
 JSON.stringify(out)!=="[[24,1],[60,7]]")throw Error("certificate");
console.log(out,U.ranks,D.ranks);
```
