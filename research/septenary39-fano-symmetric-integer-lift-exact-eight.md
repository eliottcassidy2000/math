# The Fano width-39 target first has a fully symmetric integer lift at scale eight

The [fixed width-39 triple target](https://github.com/eliottcassidy2000/math/blob/8215b881750260ae694d7c17425a836d2c0a2b73/research/septenary-balanced39-simple-deficit-and-alternating-rectangles.md) cannot be realized by a balanced bank with a Singer symmetry. Nevertheless, the target lies exactly in the convex cone of permutation transports. The least positive integer scale admitting a multiset invariant under **all** 168 Fano relabelings is **eight**. This is a constraint on the symmetric relaxation, not a bound on unrestricted width.

Let D be the 35-by-35 matrix in the linked result, and let v(P) be the transport matrix on triples for a permutation P. If source labels are binary vectors and target labels linear forms, g sends P to g^(−T) P g^(−1). The following list gives orbit representatives, their size, and the multiplicity of every element in that orbit:

| Representative | Orbit size | Multiplicity |
|---|---:|---:|
| 1234567 | 28 | 2 |
| 1254637 | 56 | 1 |
| 1342756 | 168 | 1 |
| 1367452 | 8 | 4 |

Their sum is exactly 8D in all 1,225 cells. The multiset has 312 rows; dividing weights by eight gives a symmetric nonnegative fractional witness of total weight 39. Every Fano-invariant linear inequality for the real nonnegative permutation cone must therefore allow the target. In fact no linear inequality for that cone can separate it, regardless of whether the inequality is Fano-invariant.

## Minimality in the symmetric multiset model

Every orbit has even size, so odd scales are impossible since the required number of rows is 39 times the scale. For scales 2, 4, and 6 the exact integer residual search below fails in 1, 5, and 36 nodes respectively. It uses the 11 distinct named-cell constraints after quotienting identical rows of the orbit-incidence system. The small search does not relax the overlap capacities. Comparing the color labels alone, or treating a signed boundary with zero mismatch as a bank, would not enforce those capacities. That is the same distinction as in the [four-exit exclusions](https://github.com/eliottcassidy2000/math/blob/d01473caf5cd65dc0c88d1d7f5d6328900735ea3/research/septenary39-four-exit-trades-and-order-four-cover.md), but here the obstruction is removed by scaling multiplicities.

Replay: the first block constructs the target as in the linked Singer audit; the second computes all orbit transports and searches. The three displayed generators generate all 168 matrices, explicitly checked on the seven source labels.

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
const M=vv.map(a=>index.map(k=>a[k]));
function solve(t){const r=index.map(k=>desired[k]*t), sel=[];let calls=0;function go(pool){calls++;if(!r.some(Boolean))return true;
 const active=pool.filter(j=>M[j].every((v,i)=>v<=r[i]));let k=-1,s=Infinity;
 for(let i=0;i<r.length;i++)if(r[i]){const c=active.filter(j=>M[j][i]).length;if(!c)return false;if(c<s){s=c;k=i}}
 const z=active.slice();for(const j of active)if(M[j][k]){sel.push(j);M[j].forEach((v,i)=>r[i]-=v);if(go(z))return true;sel.pop();M[j].forEach((v,i)=>r[i]+=v);z.splice(z.indexOf(j),1)}
 return false}
 const ok=go(M.map((_,i)=>i));return {t,ok,calls,sel};}
for(const [t,nodes] of [[2,1],[4,5],[6,36]]){const r=solve(t);if(r.ok||r.calls!==nodes)throw Error(JSON.stringify(r));}
const W=[[0,2],[25,1],[35,1],[39,4]];
if(W.some(([i],j)=>perms[O[i][0]].join("")!==["1234567","1254637","1342756","1367452"][j]))throw Error("representatives");
for(let k=0;k<desired.length;k++)if(W.reduce((x,[i,w])=>x+w*vv[i][k],0)!==8*desired[k])throw Error("scale-eight identity");
```

A recursive search node picks a nonzero residual cell and tries each fitting orbit that contributes to it. After a failed branch the just-tried orbit is deleted for subsequent siblings, since that branch already permitted further copies of that orbit. This makes the exclusion exhaustive. The result suggests targeting nonnegative **integer** structure (or some markedly non-invariant auxiliary variable), not separating the demand from the real transport cone. It does not establish an unscaled bank or contradict its existence.
