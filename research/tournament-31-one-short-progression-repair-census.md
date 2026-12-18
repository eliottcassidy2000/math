# One block short can mean seven replacements from maximum on the 31-clock

On one physical doubling clock of 31 sites, there are **2,105 translation classes** of packings with 49 progression triangles (65,255 labeled packings). A maximum packing has 50. Exactly 1,200 of the one-short classes extend by adding a single triangle, always uniquely; 905 do not. Enumerating only single deletions from maxima misses about 43% of the one-short classes.

For a one-short packing P and a maximum Q, the repair cost is |P minus Q| old triangles removed, followed by inserting one more than that many. This is a minimum over all maximum Q, not a route constrained to adjacent swap trades.

| Old triangles removed | Translation classes |
|---:|---:|
| 0 | 1,200 |
| 1 | 300 |
| 2 | 175 |
| 3 | 110 |
| 4 | 140 |
| 5 | 110 |
| 6 | 50 |
| 7 | 20 |

All twenty farthest classes have exactly two nearest labeled maxima when their placement is fixed. One farthest leave reads **(0,1,2,10,11,12,14,15)** cyclically. Its unique fill contains only 42 of the triangles in each nearest maximum: it needs seven removals and eight insertions.

The physical leave census is **905 simple 8-cycles, 480 figure-eights with lengths 3 and 5, and 720 vertex-disjoint 3+5 leaves**. No 4+4 leave occurs. These counts also have a direct consistency check. Deleting a progression from a maximum adds its triangle edges to the rainbow pentagon. The replay verifies both the disjoint and the one-vertex intersection counts. In fact a 3+5 leave of either type gives the visible unique extension, while all 8-cycles are stuck.

## Exhaustive replay

Every leave is even-degree with eight edges. It decomposes into an eight-cycle or two edge-disjoint cycles of lengths 3+5 or 4+4. Translate some vertex to 0 and enumerate these shapes, retaining only those whose unique inverse yields a 0–1 filling. The [five-layer incidence inverse](https://github.com/eliottcassidy2000/math/blob/074004bf765bfbb5edaee110d324cdf0d8f76bca/research/tournament-31-progression-only-integral-smith.md) reduces the determination of the first layer to (2I+J)F=R. Sum gives the adjustment sum(R)/33, and back-substitution gives the other four layers. An independent direct incidence loop checks every accepted fill. The 744 maximum targets come from all normalized step orders and translations using the [rainbow theorem](https://github.com/eliottcassidy2000/math/blob/32d8bea04339cecf7fcd090ca56c4b4c18313ae1/research/tournament-mersenne-all-rainbow-leaves-closed-midpoint-formula.md). No 8-edge leave is fixed by a nontrivial translation, since 31 would then divide its orbit-invariant edge count.

```js
const n=31,d=[1,2,4,8,16], mod=x=>(x+62)%31, bits=(u)=>{let s=0;while(u){u&=u-1;s++;}return s;};
const id=(a,b)=>Math.min(a,b)*n+Math.max(a,b),pair=e=>[Math.floor(e/n),e%n];
const C=new Map();for(let i=0;i<5;i++)for(let s=0;s<n;s++)C.set(id(s,mod(s+d[i])),[i,s]);
const adj=Array.from({length:n},(_,s)=>d.flatMap(v=>[mod(s+v),mod(s-v)]));
const canon=K=>{let b=null;for(let s=0;s<n;s++){let a=K.map(e=>{const [i,j]=pair(e);return id(mod(i+s),mod(j+s));}).sort((u,v)=>u-v).join(",");if(b===null||a<b)b=a;}return b;};
function fill(K){
 const Y=d.map(()=>new Int16Array(n).fill(1));
 for(const e of K){const [i,s]=C.get(e);Y[i][s]=0;}
 const prev=(F,i)=>{let j=(i+4)%5;return F.map((_,s)=>{let t=mod(s-d[j]);return Y[i][t]-F[t]-F[mod(t+d[i])];});};
 let R=new Int16Array(n);for(let i of [0,4,3,2,1])R=prev(R,i);
 const k=R.reduce((a,b)=>a+b,0)/33;if(!Number.isInteger(k))return null;
 let F=R.map(x=>(x-k)>>1);if(R.some(x=>(x-k)&1))return null;
 let res=[];
 for(let i of [0,4,3,2,1]){
 if(F.some(x=>x!==0&&x!==1))return null;
 res[i]=F.reduce((a,b,s)=>a|(b<<s),0);F=prev(F,i);
 }
 const chk=new Map();for(let i=0;i<5;i++)for(let s=0;s<n;s++)if(res[i]>>s&1){
 const x=mod(s-d[i]),y=mod(s+d[i]);for(const e of [id(x,s),id(s,y),id(x,y)])chk.set(e,(chk.get(e)??0)+1);
 }
 const H=new Set(K);for(const e of C.keys())if((chk.get(e)??0)!==+!H.has(e))throw Error("incidence");
 return res;
}
const max=[];
function perm(a,l){if(!l.length){for(let s=0;s<n;s++){let x=s,K=[];for(const i of a){let y=mod(x+d[i]);K.push(id(x,y));x=y;}max.push(fill(K));}return;}
for(const v of l)perm([...a,v],l.filter(x=>x!==v));}perm([0],[1,2,3,4]);
const classes=new Map();
function accept(K,type){
 const F=fill(K);if(!F)return;
 const h=canon(K);if(classes.has(h))return;
 let best=50,ties=0;for(const G of max){const q=F.reduce((s,b,i)=>s+bits(b&~G[i]),0);if(q<best){best=q;ties=0;}if(q===best)ties++;}
 const deg=new Map();for(const e of K)for(const v of pair(e))deg.set(v,(deg.get(v)??0)+1); if(type===35&&!([...deg.values()].every(x=>x===2)||[...deg.values()].filter(x=>x===4).length===1))throw Error('shape'); const H=new Set([pair(K[0])[0]]);for(const v of H)for(const e of K){const [a,b]=pair(e);if(a===v)H.add(b);if(b===v)H.add(a);}const type2=H.size!==deg.size?36:([ ...deg.values() ].includes(4)?35:8);classes.set(h,{best,ties,type:type2});
}
function cycles(len,rooted){
 const A=[];function rec(t){const first=t[0],z=t.at(-1);if(t.length===len){if(t[1]<z&&adj[z].includes(first))A.push(t.map((x,i)=>id(x,t[(i+1)%len])));return;}
 for(const q of adj[z])if(q>first&&!t.includes(q))rec([...t,q]);}
 for(let i=0;i<(rooted?1:n);i++)rec([i]);return A;
}
for(const k of cycles(8,true))accept(k,8);
for(const [a,b] of [[3,5],[4,4]]){
 const type=a*10+b;
 for(const [R,S] of a===b?[[cycles(a,true),cycles(b,false)]]:[[cycles(a,true),cycles(b,false)],[cycles(b,true),cycles(a,false)]])
 for(const x of R)for(const y of S)if(x.every(e=>!y.includes(e)))accept([...x,...y],type);
}
const result={total:classes.size,hist:{},shape:{},tails:{}};
for(const {best,type,ties} of classes.values()){
 result.hist[best]=(result.hist[best]??0)+1;result.shape[type]=(result.shape[type]??0)+1;
 if(best===7)result.tails[ties]=(result.tails[ties]??0)+1;
}
const witness=[0,1,2,10,11,12,14,15];
result.witness=classes.get(canon(witness.map((x,i)=>id(x,witness[(i+1)%8]))));
const expected={"total":2105,"hist":{"0":1200,"1":300,"2":175,"3":110,"4":140,"5":110,"6":50,"7":20},"shape":{"8":905,"35":480,"36":720},"tails":{"2":20},"witness":{"best":7,"ties":2,"type":8}};
if(JSON.stringify(result)!==JSON.stringify(expected))throw Error(JSON.stringify(result));
console.log(result);
```

This is a single-clock near-maximum result; it does not resolve a mixed completion inside the named 930-triangle reserve.
