# A minimal bridge register preserves every optimal distance

[Euler's distance census](https://github.com/eliottcassidy2000/math/blob/8622beaa6dcf39efe2b8a6fe41b01fd256724662/research/euler-gold32-relaxed-order-shortest-path-census.md) shows the entire first relaxation preserves distances between optimal orders. Most of that relaxation is unnecessary. For the same common 63 endpoint, retain all optimal orders and add only these bridge orders:

    [340,1564,543,782] [603,1865] [tail]

Permute freely inside the middle and tail blocks, but **not** the first bracket. The tail is the [same named tail](https://github.com/eliottcassidy2000/math/blob/6ca3e5f5b7420a0e850b9a70532306adf28bdcee/research/elliptic-gold32-reunion-orders-cubes-and-hexagons.md) in each chart: the pair (144,393), the singleton 393, or empty. This adds **4, 2, 2** orders to the **80, 40, 40** optimal orders. The resulting induced graph preserves all ambient distances between optimal endpoints. **Every cross-component pair has a shortest route with exactly one nonoptimal order.** The set of added orders is forced in any induced subgraph of the first relaxation preserving these distances, even if arbitrary other relaxed orders are allowed.

| Start | Cross pairs | Pairs with 1, 2, 4 viable one-order bridges |
| ---: | ---: | --- |
| 55 | 576 | 144, 288, 144 |
| 56 | 144 | 72, 72, 0 |
| 57 | 144 | 72, 72, 0 |

## Why these few orders suffice

The small component has a prefix order [340,543] [1564] [782] and the large one has [340,782,1564] [543,603,1865], as in the block census. To cross, move 543 right across 1564 and then 782. This reverses two comparisons that must differ between endpoints. Before the crossing, put 340 before 543 if necessary: this too reverses only a comparison that differs between endpoints. After crossing, sort within the large blocks to the target; its remaining differences are confined to those blocks. Within blocks, adjacent sorting reverses each differing comparison once.

The only free bridge choices are the order of the pair (603,1865) and, at 55, the order of the tail pair (144,393). If the endpoints agree on a pair, the bridge must keep that order for a shortest route; if they disagree, either order works. The choices are independent. This gives the table and explains the register as a pair or square of orientation states, not a numerical coincidence.

To show necessity, take a bridge's own two optimal neighbors. They are at ambient distance two and agree on the order of every free pair. A length-two route must use one common relaxed neighbor. The bridge inventory is exhaustive, and its free orders uniquely specify that neighbor. Hence each listed bridge is forced, and no detour through other newly admitted orders can replace it. Within either optimum component, its product-of-blocks graph already preserves ambient distances.

In fact the resulting **84-, 42-, and 42-vertex graphs are themselves isometric** in the ambient permutohedra, unlike the full relaxation. Their diameters are 10, 9, 9. To connect a bridge order to an optimal order, step first to its neighbor on the optimal order's side. This corrects a required comparison involving 543, so the one swap reduces ambient distance by one; finish isometrically inside the block component. Between bridge orders only the free pair orientations differ, and the corresponding independent swaps stay within the register. This covers all endpoint types.

## Replay

The exact check directs each edge toward a chosen target only when it removes one remaining inversion, then computes the fewest nonoptimal orders along any such route. Separately, it tests the short bridge inventory and its covering size.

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
let hits=0;for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
 const m=score.get(L[i]^L[j]);
 if(m===-12)throw Error("additive triple");
 if(m===-10)hits++;
}
if(hits!==410||[11,1028,11^1028].reduce((s,f)=>s+score.get(f),0)!==-34)throw Error("sharp count");

const E=[],badset=[];
for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)if(score.get(L[i]^L[j])===-10){E.push([L[i],L[j],L[i]^L[j]]);badset.push(B.reduce((a,u,k)=>a+((pc(L[i]&u)%2===0&&pc(L[j]&u)%2===0)?1n<<BigInt(k):0n),0n))}
let D={},g={},Y={};const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
for(let [i,j,k] of E){D[i]=(D[i]||0)+1;D[j]=(D[j]||0)+1;g[k]=(g[k]||0)+1;}
for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
 let common=E[i].filter(x=>E[j].includes(x)),I=pop(badset[i]&badset[j]),key=[...common.map(x=>score.get(x)),I].join("/");
 Y[key]=(Y[key]||0)+1;
}


const U=badset.map(x=>[Number(x&0xffffffffn),Number(x>>32n&0xffffffffn),Number(x>>64n)]);
function bc(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0xF0F0F0F)*0x1010101)>>>24;}
const A=U.map(u=>u[0]),B1=U.map(u=>u[1]),C=U.map(u=>u[2]);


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
let counts={}, nbridge={},witness=null, covers=[];
for(const s of small)for(const t of big){
 const dp=new Int32Array(vs.length).fill(100), pred=new Int32Array(vs.length).fill(-1);dp[t]=0;
 const sort=vs.map((_,i)=>i).sort((i,j)=>d(i,t)-d(j,t));
 for(const i of sort)for(const j of A[i])if(d(j,t)===d(i,t)-1){
 let z=dp[j]+Number(arr[j].sum>M);if(z<dp[i]){dp[i]=z;pred[i]=j;}
 }
 counts[dp[s]]=(counts[dp[s]]||0)+1;
 const N=bridge.filter(k=>{let a=A[k].find(j=>small.includes(j)),b=A[k].find(j=>big.includes(j));return d(s,a)+2+d(b,t)===d(s,t);});
 nbridge[N.length]=(nbridge[N.length]||0)+1;covers.push(N.map(i=>bridge.indexOf(i)));
 if(!N.length&&!witness){witness=[];for(let i=s;i!==-1;i=pred[i])witness.push([arr[i].S.map(j=>labels[j]),arr[i].sum]);}
}
let bank=null;if(covers.every(x=>x.length))for(let k=1;k<1<<bridge.length;k++)if(covers.every(x=>x.some(i=>k>>i&1))&&(!bank||pc(k)<pc(bank)))bank=k;
return {counts,nbridge,bank,witness,bridge:bridge.map(i=>arr[i].S.map(j=>labels[j]))};

 function structure(TT){
 const codes=new Set(TT.map(x=>x.S.join(""))),rel=[];
 for(let i=0;i<bits.length;i++)for(let j=0;j<bits.length;j++)if(i!==j&&TT.every(({S})=>S.indexOf(i)<S.indexOf(j)))rel.push([i,j]);
 let reduct=rel.filter(([i,j])=>!rel.some(([a,b])=>a===i&&b!==j&&rel.some(([c,d])=>c===b&&d===j)));
 let hull=tab.filter(({S})=>rel.every(([i,j])=>S.indexOf(i)<S.indexOf(j)));
 let comps=[],todo=new Set(codes);
 while(todo.size){
 const s=todo.values().next().value,Q=[s];todo.delete(s);
 for(let i=0;i<Q.length;i++)for(let j=0;j<bits.length-1;j++){let v=Q[i].split("");[v[j],v[j+1]]=[v[j+1],v[j]];let x=v.join("");if(todo.delete(x))Q.push(x);}
 comps.push(Q.length);
 }
 const prefixes=new Set([0]);for(const {S} of TT)S.reduce((m,i)=>{let x=m|1<<i;prefixes.add(x);return x;},0);
 const hist={};for(const {pk} of TT)hist[pk]=(hist[pk]||0)+1;
 return {n:TT.length,hull:hull.length,comps,red:reduct.map(x=>x.map(j=>labels[j])),hist,codes:TT.map(x=>x.S.map(j=>labels[j])).slice(0,10),isClosed:[...prefixes].every(x=>[...prefixes].every(y=>prefixes.has(x|y)&&prefixes.has(x&y)))};
 }
 return {labels,M,H,T:structure(T),U:structure(T.filter(x=>x.pk===H))};
}
return P.map((x,i)=>structural(x,ref[i]));
})();
if(JSON.stringify(got)!=="[{\"counts\":{\"1\":576},\"nbridge\":{\"1\":144,\"2\":288,\"4\":144},\"bank\":15,\"witness\":null,\"bridge\":[[340,1564,543,782,603,1865,144,393],[340,1564,543,782,603,1865,393,144],[340,1564,543,782,1865,603,144,393],[340,1564,543,782,1865,603,393,144]]},{\"counts\":{\"1\":144},\"nbridge\":{\"1\":72,\"2\":72},\"bank\":3,\"witness\":null,\"bridge\":[[340,1564,543,782,603,1865,393],[340,1564,543,782,1865,603,393]]},{\"counts\":{\"1\":144},\"nbridge\":{\"1\":72,\"2\":72},\"bank\":3,\"witness\":null,\"bridge\":[[340,1564,543,782,603,1865],[340,1564,543,782,1865,603]]}]")throw Error("geodesic register");
console.log(got);
```
