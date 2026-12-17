# Paley winding gluing: the viable omissions form three 7-cycles

Refine [Euler's 34-fold gluing result](https://github.com/eliottcassidy2000/math/blob/540b53786a8fd6f1f9bb95c9d62348f0dea4cd7f/research/paley-seven-period-noise-optimal-bank-gluing.md). Use line vertices Z/7 and write 01 for the physical unordered edge {0,1}. A 19-read bank corrects two errors **if and only if** its omitted pair is of the form
```
{ {b−a,b}, {b,b+a} },     a≠0 mod 7.
```
Thus there is a graph on the 21 possible physical edge names, where two nodes are adjacent if their joint omission is safe. It is exactly **three disjoint 7-cycles**, one per stride ±1, ±2, ±3. This is the geometric criterion behind the earlier count of 21: being incident is not enough; the omitted edges must point in opposite steps of the same stride through their shared vertex.

## Affine-orbit classification

The full signed Paley affine group x↦ax+b (a≠0) permutes the undirected torus and its winding space. Its orbits on omitted pairs give this refinement of the total gluing counts. A decomposition is an unordered pair of optimal 12-edge banks with that exact join (shared edges read once).

| Representative omitted pair | Affine orbit size | Essential length-six dual cycles through both | Decompositions per omission pair | Distance |
|---|---:|---:|---:|---:|
| 01, 02 | 42 | 1 | 3 | 4 |
| 01, 03 | 42 | 3 | 0 | 4 |
| 01, 06 | 21 | 0 | 34 | 5 |
| 01, 23 | 21 | 2 | 1 | 4 |
| 01, 24 | 42 | 1 | 2 | 4 |
| 01, 26 | 21 | 1 | 1 | 4 |
| 01, 34 | 21 | 2 | 1 | 4 |

The 273 bad gluings are not a single discrepancy: they come from five affine orbit types, and a sixth bad omission type (01,03) cannot be glued from two optimal 12-edge banks at all. The safe orbit accounts for all 714 good gluings. At 19 reads, the omission pair is all the missing data. Since the unpunctured essential distance is six, a 19-read bank falls to four exactly if some essential six-cycle contains both omissions. Longer essential cycles retain at least five edges after two omissions. The earlier distance census rules out distance six for any two omissions; it is also tested directly by the complete cycle enumeration below. The unique good orbit is represented by (01,06); its affine images give exactly the two equal-stride incident edges. Following stride a on physical edge names closes modulo seven, yielding the three cycle components. This compares genuine same-edge marks, not numeric agreement with another 3×7 carrier.

## Exact replay

```js
const test=()=>{
const replay=()=>{
const V=7, mod=x=>(x%7+7)%7, faces=[], ed=[];
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)ed.push([i,j]);
const ix=(a,b)=>ed.findIndex(([i,j])=>i===Math.min(a,b)&&j===Math.max(a,b));
for(let s=0;s<7;s++)faces.push([s,mod(s+1),mod(s+3)]);
for(let s=0;s<7;s++)faces.push([s,mod(s+3),mod(s+2)]);
const P=[[0,6,5],[0,6,3]].map(T=>ed.map(([a,b])=>T.some((v,i)=>v===a&&T[(i+1)%3]===b)?1:T.some((v,i)=>v===b&&T[(i+1)%3]===a)?-1:0));
const G=faces.map((F,i)=>F.map((a,k)=>{const b=F[(k+1)%3],j=faces.findIndex((H,l)=>l!==i&&H.includes(a)&&H.includes(b)),id=ix(a,b),z=a<b?1:-1;return [j,id,z*P[0][id],z*P[1][id]];}));
const U=new Map;const cyc={};const hist={};
for(let s=0;s<14;s++){
 const go=(v,vis,M,u,w,L,first)=>{
 for(const [x,id,a,b] of G[v]){
   if(x===s&&L>=6&&v>first){const mask=M|(1<<id),p=u+a,q=w+b;cyc[L]=(cyc[L]??0)+1;if(p||q){const gcd=(u,v)=>v?gcd(v,u%v):u;if(gcd(Math.abs(p),Math.abs(q))!==1)throw Error("primitive");U.set(mask,[p,q,L]);hist[L]=(hist[L]??0)+1;}}
   else if(x>s&&!(vis&(1<<x)))go(x,vis|(1<<x),M|(1<<id),u+a,w+b,L+1,L===1?x:first);
 }
 };go(s,1<<s,0,0,0,1,-1);
}
const pop=new Uint8Array(1<<21);for(let x=1;x<pop.length;x++)pop[x]=pop[x>>1]+(x&1);

const A=[],B=[];
for(let x=0;x<pop.length;x++){
 if(pop[x]===9&&[...U.keys()].every(c=>pop[c&~x]>=3))A.push(x);
 if(pop[x]===2&&[...U.keys()].every(c=>pop[c&~x]>=5))B.push(x);
}
const h={},decomp=new Map(B.map(x=>[x,0]));
for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
 const x=A[i]&A[j];let d=Infinity;
 for(const c of U.keys())d=Math.min(d,pop[c&~x]);
 const k=[21-pop[x],d].join();h[k]=(h[k]??0)+1;
 if(decomp.has(x))decomp.set(x,decomp.get(x)+1);
}
if(A.length!==140||B.length!==21||[...decomp.values()].some(x=>x!==34)||
 JSON.stringify(h)!=="{\"17,3\":252,\"15,3\":630,\"16,3\":819,\"14,3\":441,\"16,4\":798,\"17,4\":1932,\"13,3\":126,\"18,4\":3087,\"19,5\":714,\"19,4\":273,\"20,5\":420,\"15,4\":126,\"21,6\":91,\"18,3\":21}")throw Error("union census");

const E=ed.map(x=>x.join(""));const K=E.map(()=>[]);
for(const x of B){let v=[];for(let i=0;i<21;i++)if(x>>i&1)v.push(i);K[v[0]].push(v[1]);K[v[1]].push(v[0]);}
const CC=[];for(let i=0;i<21;i++)if(!CC.some(s=>s.has(i))){const Q=new Set([i]);for(let v of Q)for(let w of K[v])Q.add(w);CC.push(Q);}
const S=new Map();
for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
 const x=A[i]&A[j];if(pop[x]!==2)continue;S.set(x,(S.get(x)??0)+1);
}
const all=[];for(let i=0;i<21;i++)for(let j=i+1;j<21;j++)all.push((1<<i)|(1<<j));
const trans=(x,a,b)=>{let y=0;for(let i=0;i<21;i++)if(x>>i&1)y|=1<<ix(mod(a*ed[i][0]+b),mod(a*ed[i][1]+b));return y;};
const remaining=new Set(all),orb=[];
for(const x of remaining){let w=new Set();for(let a=1;a<=6;a++)for(let b=0;b<7;b++)w.add(trans(x,a,b));for(const y of w)remaining.delete(y);
const names=E.filter((_,i)=>x>>i&1);const code=[...U].filter(([k,r])=>r[2]===6&&(x&k)===x).length;
orb.push([names,w.size,B.includes(x),S.get(x)??0,code]);
}
return {components:CC.map(s=>[...s].map(i=>E[i])),orph:orb, valence:K.map(s=>s.length)};
};
return replay();

};
const got=test();
if(JSON.stringify(got)!=="{\"components\":[[\"01\",\"06\",\"12\",\"56\",\"23\",\"45\",\"34\"],[\"02\",\"05\",\"24\",\"35\",\"46\",\"13\",\"16\"],[\"03\",\"04\",\"36\",\"14\",\"26\",\"15\",\"25\"]],\"orph\":[[[\"01\",\"02\"],42,false,3,1],[[\"01\",\"03\"],42,false,0,3],[[\"01\",\"06\"],21,true,34,0],[[\"01\",\"23\"],21,false,1,2],[[\"01\",\"24\"],42,false,2,1],[[\"01\",\"26\"],21,false,1,1],[[\"01\",\"34\"],21,false,1,2]],\"valence\":[2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2]}")throw Error("affine orbit census");
```
