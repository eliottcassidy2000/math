# All simple fully Fano-invariant lifts of the width-39 transport target

Allowing multiplicities, [Littlewood's invariant classification](https://github.com/eliottcassidy2000/math/blob/011b66c848bde137eaf752585313537f711812c6/research/littlewood-septenary39-invariant-denominator-eight.md) gives all positive multiples of four starting at eight. Requiring **every permutation to occur at most once** changes that answer substantially. The only positive scales are **8, 12, 16, 20, 28, 40**. Here are the counts, with the Fano incidence marking fixed:

| Scale | Number of invariant sets | Permutations in each set |
|---:|---:|---:|
| 8 | 3 | 312 |
| 12 | 18 | 468 |
| 16 | 5 | 624 |
| 20 | 62 | 780 |
| 28 | 41 | 1092 |
| 40 | 2 | 1560 |

In particular 24 is absent even though 12 is present, and 40 is the last possible simple scale. The 131 nonempty sets are counted as actual labeled orbit unions, not up to any additional equivalence.

## Exact meet-in-the-middle certificate

Use the [forced matrix D](https://github.com/eliottcassidy2000/math/blob/8215b881750260ae694d7c17425a836d2c0a2b73/research/septenary-balanced39-simple-deficit-and-alternating-rectangles.md). As before, the full marked group partitions the permutations into 46 orbits, and the 1,225 cell constraints collapse to 11 by exact equality of their orbit contributions and target. Write v for each orbit's resulting column. The cell with index 1 has D value one, so the scale of a union is its sum of v[1]. The union therefore attains a multiple precisely when its columns v−v[1]D sum to zero.

Split these 46 columns into two groups of 23. Scan every left subset into a table indexed by two modular linear fingerprints of that adjusted sum. Scan every right subset and look up the opposite fingerprint. Modular fingerprints here can admit false positives but cannot discard any exact match. Each returned pair is checked on all 11 integer coordinates. There were 132 pairs, including the empty set, and all passed. The replay also checks one witness of each scale on all 1,225 original coordinates.

The unscaled target [has signed integer lifts](https://github.com/eliottcassidy2000/math/blob/2810d86983f9c9f9a2f3a8d4b9e28a6c4e8d9756/research/hardy-septenary39-unscaled-signed-lattice-realization.md), and the eightfold certificate gives a nonnegative rational lift, but this calculation characterizes neither the signed lattice nor the unrestricted nonnegative integer problem. It prices simultaneous symmetry and distinctness exactly.

```js
const V=[1,2,3,4,5,6,7], T=[];
const dot=(x,y)=>{let z=x&y;z^=z>>2;z^=z>>1;return z&1;};
const idx=A=>A.reduce((n,x)=>n|1<<(x-1),0);
for(const a of V)for(const b of V)for(const c of V)if(a<b&&b<c)T.push([a,b,c]);
const ID=new Map(T.map((S,i)=>[idx(S),i]));
const desired=new Uint8Array(35*35).fill(1);
for(const [j,S] of T.entries()){
 if(!(S[0]^S[1]^S[2])){
  const u=V.find(x=>S.every(y=>!dot(x,y)));
  for(const [k,R] of T.entries())if(!R.includes(u)&&!(R[0]^R[1]^R[2]))desired[35*j+k]++;
 }else{
  const L=Array.from({length:4},()=>[]);
  for(const v of V)L[S.filter(i=>!dot(i,v)).length].push(v);
  desired[35*j+ID.get(idx(L[2]))]++;
  for(const a of L[1])for(const b of L[1])if(a<b)desired[35*j+ID.get(idx([L[0][0],a,b]))]++;
 }
}

const perms=[];function perm(R,A){if(!A.length){perms.push(R);return;}for(const x of A)perm([...R,x],A.filter(y=>y!==x));}perm([],V);
const cells=P=>T.map((S,j)=>35*j+ID.get(idx(S.map(x=>P[x-1]))));
const C=perms.map(cells), key=new Map(perms.map((P,i)=>[P.join(),i]));
const G=[], SG=[];
for(const B of [[2,4,3],[2,1,4],[1,3,4]]){
  const g=V.map(x=>(x&1?B[0]:0)^(x&2?B[1]:0)^(x&4?B[2]:0));
  const gi=V.map(x=>g.indexOf(x)+1), gt=V.map(x=>V.find(y=>V.every(z=>dot(y,g[z-1])===dot(x,z))));
  SG.push(g); G.push(perms.map(P=>key.get(gi.map(x=>gt[P[x-1]-1]).join())));
}
const gs=new Set([V.join()]), gl=[V];
for(const P of gl)for(const g of SG){const Q=P.map(x=>g[x-1]),k=Q.join();if(!gs.has(k)){gs.add(k);gl.push(Q);}}
if(gl.length!==168)throw Error("group");
const seen=new Set(), O=[];
for(let i=0;i<C.length;i++)if(!seen.has(i)){
  const Q=[i];seen.add(i);
  for(const u of Q)for(const g of G)if(!seen.has(g[u])){seen.add(g[u]);Q.push(g[u]);}
  O.push(Q);
}
if(O.length!==46||O.some(Q=>Q.length%2))throw Error("orbit census");
const vv=O.map(Q=>{const a=Array(desired.length).fill(0);for(const j of Q)for(const k of C[j])a[k]++;return a;});
const index=[], keys=new Set();
for(let j=0;j<desired.length;j++){const k=[desired[j],...vv.map(v=>v[j])].join();if(!keys.has(k)){keys.add(k);index.push(j);}}
if(index.join()!=="0,1,2,4,9,36,37,39,42,43,64")throw Error("constraints");

const d=desired;
const M=vv.map(a=>index.map(k=>a[k])), D=index.map(k=>d[k]);
const A=M.map(v=>v.map((x,i)=>x-D[i]*v[1]));
let z=0x71dcf3ab;const ran=()=>{z^=z<<13;z^=z>>>17;z^=z<<5;return z};
const H1=D.map(ran),H2=D.map(ran),h=(v,L)=>v.reduce((s,x,i)=>(s+Math.imul(x,L[i]))|0,0);
const X=A.map(v=>h(v,H1)),Y=A.map(v=>h(v,H2));
const S=1<<23,H=1<<22, head=new Int32Array(H).fill(-1),next=new Int32Array(S),xx=new Int32Array(S),yy=new Int32Array(S);
const hash=(x,y)=>(Math.imul(x^(x>>>16),0x45d9f3b)^Math.imul(y^(y>>>16),0x119de1f3))&(H-1);
function gray(f,off){let x=0,y=0,m=0;f(m,x,y);for(let i=1;i<S;i++){let j=i&-i,k=31-Math.clz32(j);m^=j;const s=m&j?1:-1;x=(x+s*X[k+off])|0;y=(y+s*Y[k+off])|0;f(m,x,y)}}
gray((l,x,y)=>{const b=hash(x,y);next[l]=head[b];head[b]=l;xx[l]=x;yy[l]=y;},0);
const count={},witness={};let hits=0;
gray((r,x,y)=>{x=(-x)|0;y=(-y)|0;for(let l=head[hash(x,y)];l!==-1;l=next[l])if(xx[l]===x&&yy[l]===y){
 hits++;const ids=[];for(let i=0;i<23;i++){if(l>>i&1)ids.push(i);if(r>>i&1)ids.push(i+23)}
 const t=ids.reduce((s,j)=>s+M[j][1],0);if(!D.every((a,i)=>ids.reduce((s,j)=>s+M[j][i],0)===t*a))continue;
 count[t]=(count[t]??0)+1;if(!witness[t])witness[t]=ids;
}},23);
if(hits!==132||JSON.stringify(count)!=='{"0":1,"8":3,"12":18,"16":5,"20":62,"28":41,"40":2}')throw Error("census");
for(const [t,ids] of Object.entries(witness)) {
  for(let k=0;k<d.length;k++)if(ids.reduce((s,j)=>s+vv[j][k],0)!==Number(t)*d[k])throw Error("full replay");
}
```
