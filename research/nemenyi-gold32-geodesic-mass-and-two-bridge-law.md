# Gold32 bridge registers preserve distance, not shortest-path mass

Use the named common endpoint and the previously proved [two block components](https://github.com/eliottcassidy2000/math/blob/6ca3e5f5b7420a0e850b9a70532306adf28bdcee/research/elliptic-gold32-reunion-orders-cubes-and-hexagons.md) and [minimal isometric register](https://github.com/eliottcassidy2000/math/blob/a6884d2b0b5cd0805273769d138170e8b6f134da/research/elliptic-gold32-minimal-geodesic-bridge-register.md). Isometry guarantees that at least one ambient geodesic survives. It does not preserve their counting measure.

| Start | Cross-component endpoint pairs | Ambient shortest paths | First relaxation | Minimal register |
|---|---:|---:|---:|---:|
| 55 | 576 | 82,692 | 46,384 | 31,184 |
| 56 | 144 | 4,394 | 2,502 | 1,694 |
| 57 | 144 | 4,394 | 2,502 | 1,694 |

These are sums over named pairs, not means of pairwise retention fractions. At every start the worst register/ambient fraction is **1/8** and worst register/relaxation fraction is **1/3**. The register loses shortest paths that still exist in the relaxation at 288, 72, 72 pairs, respectively. In the six-name core there are exactly 24 pairs at which all ambient shortest paths survive. No claims about elliptic ranks follow from this finite comparison-order model.

## Factoring the paths, not just the endpoint distance

Write a,b,c,d,e,f for 340,543,1564,782,603,1865. The two optimal components are [ab][c][d][ef] and [adc][bef], with each bracket permuted freely. The register adds acbd[ef]. An oriented shortest route crosses the two comparisons b/c and b/d exactly once each and in that order. Thus it enters the bridge region once, leaves it once, and between those moments may either keep the orientation of ef or switch it once. The latter is possible if the endpoints disagree on ef. Every shortest route is counted exactly once by its entry and exit orders.

Let g,h be the entry and exit bridge orders, and u(g), v(h) their unique optimal neighbors on the two sides. Keep (g,h) only if
`d(s,u(g))+2+d(g,h)+d(v(h),t)=d(s,t)`.
Its contribution is the product of the counts of shortest paths inside the two blocks and inside the bridge graph. This describes paths with *two* distinct bridge orders, which are double-counted by summing “passes through this bridge.” At starts 56 and 57 there are **260** such shortest routes per chart out of 1,694. For example, for abcdfe → dcabef the two single-bridge contributions are 2 and 8, and switching inside the register contributes 2 more. The routes are not uniformly split between available single bridges.

The freely permuted tail at 55 is an independent Cartesian edge in both the register and the ambient distance interval (agreements between tail and core cannot be flipped on an ambient geodesic). For core distance d, an unchanged tail gives the core count, a reversed tail multiplies it by d+1, with two named pairs of each type. This proves that the minimum ambient retention is unchanged. At bacdfe → dcabfe, 2 of 16 core paths survive, and the replay checks all remaining core pairs. More generally, Cartesian products multiply retention fractions: interleaving contributes the same multinomial coefficient in the ambient and restricted counts. Taking r independent copies of this pair retains only `8^(-r)` of shortest paths, although distances remain exact.

The separate coherences are illustrated by [square versus hexagon](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md): commuting the tail is a square and merely shuffles a move, whereas sorting inside a triple runs around a hexagon and changes the count to the seam. The named comparison tournament records these distinctions before an unlabelled quotient.

## What the tournament median completion restores

In the [70-vertex comparison-tournament completion](https://github.com/eliottcassidy2000/math/blob/ef8d37d9506a2a96de6275bf7b0a8246397347d1/research/hadamard-gold32-minimal-comparison-median-completion.md) (140 with the free tail), only the large block changes. It becomes the six-dimensional cube. The same entry/exit expression therefore works with the large-side factor replaced by `d(v(h),t)!`: every ordering of the differing comparison flips is now legal in that block. The shortest distance remains unchanged.

The median completion gives **8,252** shortest cross routes across the 144 core pairs and **161,112** across the 576 tailed pairs. On the core its route count is strictly larger than the full permutohedron at 66 pairs, equal at 18, and smaller at 60. Thus this completion does not simply restore the missing permutohedron routes. It creates routes through cyclic tournaments but still excludes detours that leave the marked block architecture (even if those detours would be shortest in the permutohedron). The ratio to the ambient order count ranges from 1/3 to 40/9, both attained, and the tailed graph has the same extrema.

The first replay below prints both the order and median statistics.

## Exact replay

Orient edges toward the target by removing one inversion; count paths by a memoized sum. The first script uses only the block words and the two gates. The second reconstructs the full first relaxation from the published masks and repeats the same count. Expected summaries are the table above, with minimum relaxation fraction 1/3 at each start.

```js
const P=a=>a.length===0?[""]:a.flatMap((x,i)=>P(a.filter((_,j)=>j!==i)).map(y=>x+y));
const S=P(["a","b"]).flatMap(x=>P(["e","f"]).map(y=>x+"cd"+y));
const L=P(["a","d","c"]).flatMap(x=>P(["b","e","f"]).map(y=>x+y));
const B=P(["e","f"]).map(x=>"acbd"+x);
const V=new Set([...S,...L,...B]); 
function nb(w){return Array.from({length:w.length-1},(_,i)=>w.slice(0,i)+w[i+1]+w[i]+w.slice(i+2))}
function dist(s,t){let d=0;for(let i=0;i<s.length;i++)for(let j=i+1;j<s.length;j++)d+=t.indexOf(s[i])>t.indexOf(s[j]);return d;}
function f(t,ok){const m=new Map([[t,1]]);return function go(s){if(m.has(s))return m.get(s);let n=nb(s).filter(x=>ok(x)&&dist(x,t)<dist(s,t)).reduce((a,x)=>a+go(x),0);m.set(s,n);return n;}}
const rows=[];
for(const t of L){const all=f(t,()=>true), kept=f(t,x=>V.has(x));for(const s of S){const n=all(s),k=kept(s);const es=kept(s);rows.push({s,t,n,k,d:dist(s,t),v:B.filter(b=>dist(s,b)+dist(b,t)===dist(s,t)).map(b=>[b,f(b,x=>V.has(x))(s)*kept(b)])});}}
const min=rows.reduce((a,b)=>a.k*b.n<b.k*a.n?a:b),full=rows.filter(x=>x.n===x.k).length;
const report={min,full,total:[rows.reduce((a,b)=>a+b.k,0),rows.reduce((a,b)=>a+b.n,0)], split:rows.filter(x=>x.v.length===2&&x.v[0][1]!==x.v[1][1]).sort((a,b)=>Math.max(...b.v.map(x=>x[1]))/Math.min(...b.v.map(x=>x[1]))-Math.max(...a.v.map(x=>x[1]))/Math.min(...a.v.map(x=>x[1])))[0],d:rows.reduce((a,x)=>(a[x.d]=(a[x.d]??[0,0,0]).map((y,i)=>y+[1,x.k,x.n][i]),a),{})};const firstlast=(s,t)=>B.flatMap((b,i)=>B.flatMap((c,j)=>{
const u=nb(b).find(x=>S.includes(x)),v=nb(c).find(x=>L.includes(x));
if(dist(s,u)+2+Number(i!==j)+dist(v,t)!==dist(s,t))return [];
return [[b,c,f(u,x=>S.includes(x))(s)*f(t,x=>L.includes(x))(v)]];
}));
for(const x of rows){x.g=firstlast(x.s,x.t);if(x.g.reduce((a,b)=>a+b[2],0)!==x.k)throw Error("factor");}
const counts=rows.reduce((a,x)=>(a[x.g.length]=(a[x.g.length]??0)+1,a),{});
const dual=rows.filter(x=>x.g.some(([b,c])=>b!==c));
const dualSum=dual.reduce((a,x)=>a+x.g.filter(([b,c])=>b!==c).reduce((s,y)=>s+y[2],0),0);
const best=dual.sort((a,b)=>{const z=x=>x.g.find(([b,c])=>b!==c)[2]/x.k;return z(b)-z(a)})[0];
const minRows=rows.filter(x=>x.k*min.n===min.k*x.n);
const out={...report,counts,dualSum,best,minRows,split:report.split};console.log(out);
const fac=n=>n<=1?1:n*fac(n-1);
const med=rows.map(x=>({...x,m:x.g.reduce((z,[b,c])=>{
const u=nb(b).find(a=>S.includes(a)),v=nb(c).find(a=>L.includes(a));
return z+f(u,a=>S.includes(a))(x.s)*fac(dist(v,x.t));},0)}));
const bestMed=med.reduce((a,b)=>a.m*b.n>b.m*a.n?a:b), worstMed=med.reduce((a,b)=>a.m*b.n<b.m*a.n?a:b);
const stats={sum:med.reduce((a,x)=>a+x.m,0),sum8:med.reduce((a,x)=>a+2*(x.d+2)*x.m,0),more:med.filter(x=>x.m>x.n).length,equal:med.filter(x=>x.m===x.n).length,less:med.filter(x=>x.m<x.n).length,bestMed,worstMed};
console.log(stats);
```

```js
const got=(()=>{
const old={"10":[{"u":"773712616787083109093869600"}],"11":[{"u":"618975129390798623729518624"}],"12":[{"u":"773717634301471158091909152"}],"13":[{"u":"604707329307578483871234"}],"14":[{"u":"604707329307578483871298"}]};
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const mul=(a,b)=>{let c=0;for(;b;b>>=1){if(b&1)c^=a;a<<=1;if(a&32)a^=37;}return c};
const tr=x=>{let s=x,y=x;for(let i=1;i<5;i++){y=mul(y,y);s^=y}return s};
const G=[];
for(let i=0;i<11;i++){
 let w=0;
 for(let x=0;x<32;x++){
  let y=i<5?tr(mul(1<<i,x)):i<10?tr(mul(1<<(i-5),mul(x,mul(x,x)))):1;
  w|=y<<x;
 }
 G.push(w);
}
const W=[0];for(let g of G)W.push(...W.map(x=>x^g));
const t=35,a=W[t];
const B=W.flatMap((w,i)=>i&&i!==t&&i<(i^t)&&pc(w&~a)<7?[i]:[]);
if(B.length!==90||B.some(i=>pc(W[i]&~a)!==6))throw Error("residual set");
const score=new Map(),H={};
for(let f=1;f<2048;f++)if(!(pc(f&t)&1)){
 let v=B.reduce((s,u)=>s+1-2*(pc(f&u)&1),0);
 score.set(f,v);H[v]=(H[v]||0)+1;
}
const L=[...score.keys()].filter(x=>score.get(x)===-12);
if(Math.min(...score.values())!==-12||L.length!==70)throw Error("minimum Walsh layer");
const E=[],badset=[]; const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)if(score.get(L[i]^L[j])===-10){E.push([L[i],L[j],L[i]^L[j]]);badset.push(B.reduce((a,u,k)=>a+((pc(L[i]&u)%2===0&&pc(L[j]&u)%2===0)?1n<<BigInt(k):0n),0n))}
const f=1141,Z=E.reduce((x,e,i)=>e.includes(f)?x|badset[i]:x,0n);
const R=E.map((e,i)=>[i,badset[i]&~Z]).filter(([i,m])=>m);
const F=w=>R.filter(([i,m])=>(m&~w)===0n).map(([i])=>i);
function climb(a,k){
 const T=R.filter(([i,m])=>pop(m&~a)<=k-pop(a)),Q=[a],seen=new Set(Q);
 let max=0,masks=[],fam=new Set();
 for(let j=0;j<Q.length;j++){const w=Q[j],X=F(w);
 if(X.length>=max){if(X.length>max){max=X.length;masks=[];fam.clear();}masks.push(w);fam.add(X.join(","));}
 for(const [,m] of T){const u=w|m;if(pop(u)<=k&&!seen.has(u)){seen.add(u);Q.push(u);}}}
 return {max,masks,fam:fam.size};
}
let c=climb(BigInt(old[13][0].u),16),d=climb(BigInt(old[14][0].u),17);
if(c.masks.length!==1||d.masks.length!==1)throw Error("baseline");

const e=climb(d.masks[0],18);if(e.masks.length!==1)throw Error("57");

const P=[c.masks[0],d.masks[0],e.masks[0]],ref=[[29,30,31,32,34,36,38,39,40],[30,31,31,33,35,37,39,40],[31,31,32,34,36,38,40]],w=climb(P[2],24).masks[0];
function structural(start,v){
 const labels=B.filter((_,i)=>((w&~start)>>BigInt(i)&1n)!==0n),bits=[];for(let x=w&~start;x;x&=x-1n)bits.push(x&-x);
 const Q=[start];for(const b of bits)Q.push(...Q.map(z=>z|b));
 const def=Q.map((z,i)=>v[pc(i)]-18-F(z).length);
 const tab=[];function go(S,m,sum,pk){if(S.length===bits.length){tab.push({S,sum,pk});return;}for(let j=0;j<bits.length;j++)if(!(m>>j&1)){const z=m|1<<j;go([...S,j],z,sum+def[z],Math.max(pk,def[z]));}}
 go([],0,0,0);
 let M=Math.min(...tab.map(x=>x.sum));
const arr=tab.filter(x=>x.sum<=M+1),O=arr.map((x,i)=>i).filter(i=>arr[i].sum===M),vs=arr.map(x=>x.S.join("")),I=new Map(vs.map((s,i)=>[s,i]));
const A=vs.map(s=>Array.from({length:bits.length-1},(_,i)=>I.get(s.slice(0,i)+s[i+1]+s[i]+s.slice(i+2))).filter(k=>k!==undefined));
const small=O.filter(i=>arr[i].S.indexOf(labels.indexOf(543))<arr[i].S.indexOf(labels.indexOf(1564))),big=O.filter(i=>!small.includes(i));
const bridge=vs.map((_,i)=>i).filter(i=>arr[i].sum>M&&A[i].some(j=>small.includes(j))&&A[i].some(j=>big.includes(j)));
function kdist(a,b){const pos=[];b.forEach((c,i)=>pos[c]=i);let n=0;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)n+=Number(pos[a[i]]>pos[a[j]]);return n;}
const d=(i,j)=>kdist(arr[i].S,arr[j].S);
const relaxed=new Set(vs),preserved=new Set([...O,...bridge].map(i=>vs[i]));
const rows=[];
for(const s of small)for(const t of big){
 const target=vs[t], D=x=>kdist([...x],[...target]), N=x=>Array.from({length:x.length-1},(_,i)=>x.slice(0,i)+x[i+1]+x[i]+x.slice(i+2));
 function fn(ok){const m=new Map([[target,1]]);return function get(x){if(m.has(x))return m.get(x);const z=N(x).filter(y=>ok(y)&&D(y)<D(x)).reduce((a,y)=>a+get(y),0);m.set(x,z);return z;}}
 const a=fn(()=>true)(vs[s]),r=fn(x=>relaxed.has(x))(vs[s]),k=fn(x=>preserved.has(x))(vs[s]);rows.push({s:arr[s].S.map(i=>labels[i]),t:arr[t].S.map(i=>labels[i]),a,r,k});
}
const total=rows.reduce((z,v)=>z.map((x,i)=>x+[v.k,v.r,v.a][i]),[0,0,0]);
const min=rows.reduce((a,b)=>a.k*b.r<b.k*a.r?a:b);
return {total,min,loss:rows.filter(x=>x.r>x.k).length,full:rows.filter(x=>x.a===x.r).length};



}
return P.map((x,i)=>structural(x,ref[i]));
})();
console.log(got);
```
