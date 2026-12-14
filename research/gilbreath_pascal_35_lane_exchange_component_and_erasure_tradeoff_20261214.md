# The calibrated 35-lane exchange component has 18 certificates

The [single-exchange census](https://github.com/eliottcassidy2000/abstract-structures/blob/8df27ddf0c60c7ebe8bfabe0b55f7f9d7abd9014/cards/marked-ray-escape/pascal-optimal-lane-single-exchange.md) found three immediate swaps of the [optimal 35 raw lanes](https://github.com/eliottcassidy2000/math/blob/5853ad2434f2a0a25ea79dda8cbeee9f6eb2a8fb/research/gilbreath_pascal_35_lane_information_optimum_20261214.md) at prime 84,047. Allow any sequence of exchanges, preserving the exact 35-paid guarantee after every move. The exact connected component is:

- **18** layouts, **36** single-exchange edges and single-exchange diameter **5**.
- The *same 18* when each move can replace up to two lanes at once. There are then **90** edges and diameter **2**.
- All these layouts keep the same **31-lane core**, including the two originally fragile lanes 40 and 248. Thus no number of such small edits can avoid those two reads while staying saturated after every move.

The single-exchange graph is the Cartesian product of a triangle (choose exactly one from 43,59,187) with a six-vertex graph. Its latter edges, writing only the lanes newly inserted relative to the original layout and excluding the independent triangle choice, are
```
 {} -- {297}
 {297} -- {297,360}, {297,440}
 {297,360} -- {297,440}
 {297,440} -- {440,441}
 {440,441} -- {424,440,441}.
```
This is a component statement, not the total number of 35-lane optima, and not a statement that three-or-more-lane moves cannot escape.

## The two-move test

From a saturated Q remove x,y and let S be the retained set. If a meet of two members of S was removed, the move cannot work: it cannot be restored by a fresh lane outside Q. For each new lane u define its upper trace `t_S(u)=(1_{u⊆s})_(s∈S)`. The new lanes u,v must satisfy
```
      t_S(u) XOR t_S(v) = t_S(x) XOR t_S(y).
```
This preserves exactly the raw equations of the retained members. Beyond that, check that each new intersection with S is either in S or the other proposed lane (or the new lane itself), check u∧v, and finally check the two raw bits against their new down-set parities. By the [meet-closure saturation theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/5372290cd58f5d83dee261d682bf473db34e1a1d/cards/marked-ray-escape/pascal-raw-read-saturation-meet-closure.md), these are necessary and sufficient. Hashing the masked traces pairs the only possible new lanes without checking every pair against every retained bit. In the original layout only 86 of 595 removal pairs leave a closed retained set; 238 fresh pairs survive the trace and closure checks, and the two parity tests leave precisely **five** legal two-lane moves:
```
 (187,313) -> (43,297) or (59,297)
 (312,313) -> (297,360) or (297,440) or (440,441).
```
Breadth-first search with these exact rules recomputed at each layout then verifies the full components. In particular the last listed two-move can be decomposed into legal single moves even though it is not the union of two moves available on the original layout.

## Robustness within the component

Apply the [erasure law](https://github.com/eliottcassidy2000/math/blob/263e553d9a70a67610df002477dd92538afe3dfc/research/gilbreath_pascal_saturated_lane_certificates_erasures_and_nested_orders_20261214.md) at every layout. Since the buckets all start odd, take the maximum Hamming weight in the span of the inverse-zeta columns of the erased lanes, and subtract it from 35. The original layout guarantees 19 after any one loss and 3 after any two. Among all 18, the best one-loss guarantee is still **19**, but the best two-loss guarantee is **5**, attained by just the three layouts that replace (296,312,313) by (424,440,441), with the independent triangle choice 43,59,187. These are not insurance certificates paying 35 after an erasure. The [56-lane insurance](https://github.com/eliottcassidy2000/math/blob/006be071391ceb27421e0d01dfbda5f281df0b54/research/gilbreath_pascal_single_erasure_56_lanes_and_43_extension_barrier_20261214.md) allows extra reads; the present calculation says local saturation-preserving redesign is highly constrained.

The operation belongs with [joint switch legality](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/joint-switch-legality/README.md): the trace is the shared boundary, not a local quality score. The [Newton repair graph](https://github.com/eliottcassidy2000/math/blob/98a8b85d908df070bced112e7425ffdd94956eb7/research/gilbreath_newton_repair_graph_geodesics_dyadic_packing_20261214.md) likewise prices simultaneous jobs, but on a different family of supports. Neither graph proves a new bound on the actual prime wall.

## Replay

```js
const W=512,N=8192,p=[],sieve=new Uint8Array(110000);
for(let q=2;p.length<N+3;q++)if(!sieve[q]){p.push(q);for(let j=q*q;j<sieve.length;j+=q)sieve[j]=1;}
const lane=Array.from({length:W},(_,v)=>{let b=0;for(let j=0;j<16;j++)b^=((p[N-j*W-v]-1)>>1)&1;return b;});
const Q=[40,41,42,56,57,58,104,106,120,122,168,170,184,185,186,187,248,249,250,251,252,253,254,255,296,312,313,504,505,506,507,508,509,510,511];
const sub=(a,b)=>(a&b)===a, cnt=(v,S)=>S.reduce((a,u)=>a+(sub(u,v)?1:0),0)&1;
function closed(S){const q=new Set(S);return S.every(u=>S.every(v=>q.has(u&v)));}
function good(S){return closed(S)&&S.every(v=>cnt(v,S)===lane[v]);}
function one(Q){
 const used=new Set(Q),out=[];
 for(const x of Q){
  const S=Q.filter(v=>v!==x);
  if(!closed(S))continue;
  for(let u=0;u<W;u++)if(!used.has(u)&&S.every(v=>sub(u,v)===sub(x,v))&&good(S.concat(u)))out.push([x,u]);
 }
 return out;
}
function two(Q){
 const used=new Set(Q),out=[],T=Array.from({length:W},(_,v)=>Q.reduce((z,q,i)=>sub(v,q)?z|(1n<<BigInt(i)):z,0n));let proposed=0,alive=0;
 for(let a=0;a<Q.length;a++)for(let b=a+1;b<Q.length;b++){
  const x=Q[a],y=Q[b],S=Q.filter(v=>v!==x&&v!==y),Sset=new Set(S);
  if(!closed(S))continue;alive++;
  const Mask=((1n<<BigInt(Q.length))-1n)^(1n<<BigInt(a))^(1n<<BigInt(b)),rhs=(T[x]^T[y])&Mask,
        C=new Map(),V=[];
  for(let u=0;u<W;u++)if(!used.has(u)){
   let need=-1,ok=true;
   for(const v of S){
    const w=u&v;if(w===u||Sset.has(w))continue;
    if(used.has(w)||need!==-1&&need!==w){ok=false;break;}need=w;
   }
   if(!ok)continue;
   const z=T[u]&Mask,item=[u,need,z];V.push(item);
   if(!C.has(z))C.set(z,[]);C.get(z).push(item);
  }
  for(const [u,f,z] of V)for(const [v,h] of C.get(z^rhs)??[]){
   if(u>=v||f!==-1&&f!==v||h!==-1&&h!==u)continue;
   if((u&v)!==u&&(u&v)!==v&&!Sset.has(u&v))continue;
   proposed++;
   const J=S.concat(u,v);
   if(cnt(u,J)!==lane[u]||cnt(v,J)!==lane[v])continue;
   if(!good(J))throw Error("not saturated");out.push([x,y,u,v]);
  }
 }
 return {out,proposed,alive};
}
if(!good(Q)||p[N]!==84047)throw Error("fixture");
const two0=two(Q),one0=one(Q);
function component(start){
 const key=a=>a.slice().sort((u,v)=>u-v).join(","),ls=[start],S=new Set([key(start)]),edges=new Map();
 for(const a of ls){
  let n=0;for(const [x,y] of one(a)){
   const Z=a.filter(v=>v!==x).concat(y),s=key(Z);
   if(!S.has(s)){S.add(s);ls.push(Z);}n++;
  }edges.set(key(a),n);
 }
 return {n:ls.length,hist:[...edges.values()].sort((a,b)=>a-b),members:ls.map(a=>a.filter(y=>!Q.includes(y)).sort((u,v)=>u-v))};
}

function graph(k,start){
 const key=a=>a.slice().sort((u,v)=>u-v).join(","),ls=[start],S=new Map([[key(start),0]]),edges=[];
 for(let i=0;i<ls.length;i++){
  const a=ls[i],next=one(a).map(([x,y])=>a.filter(v=>v!==x).concat(y));
  if(k===2)for(const [x,y,u,v] of two(a).out)next.push(a.filter(z=>z!==x&&z!==y).concat(u,v));
  for(const Z of next){const s=key(Z);if(!S.has(s)){S.set(s,ls.length);ls.push(Z);}
   if(i<S.get(s))edges.push([i,S.get(s)]);
  }
  if(ls.length>500)throw Error("too large");
 }
 const dist=Array.from({length:ls.length},(_,i)=>Array.from({length:ls.length},(_,j)=>i===j?0:1e8));
 for(const [i,j] of edges)dist[i][j]=dist[j][i]=1;
 for(let q=0;q<ls.length;q++)for(let i=0;i<ls.length;i++)for(let j=0;j<ls.length;j++)dist[i][j]=Math.min(dist[i][j],dist[i][q]+dist[q][j]);
 return {ls,edges,diam:Math.max(...dist.flat()),ecc:Math.max(...dist[0])};
}

const G=graph(1,Q),H=graph(2,Q);
function loss(S){
 S=S.slice().sort((a,b)=>a-b);
 const C=S.map((u,j)=>{
  let v=1n<<BigInt(j);
  for(let a=j;a<S.length;a++)if((v>>BigInt(a))&1n)for(let b=a+1;b<S.length;b++)if(sub(S[a],S[b]))v^=1n<<BigInt(b);
  return v;
 });
 const wt=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};let u=0,v=0,crit=[];
 for(let i=0;i<C.length;i++){
  u=Math.max(u,wt(C[i]));
  for(let j=i+1;j<C.length;j++)v=Math.max(v,wt(C[i]),wt(C[j]),wt(C[i]^C[j]));
 }
 crit=S.filter((_,j)=>wt(C[j])===u);
 return [35-u,35-v,crit];
}
const L=H.ls.map(loss);
const sizes=new Map;for(const v of L){const k=JSON.stringify(v);sizes.set(k,(sizes.get(k)??0)+1);}
const group=G.ls.map((S,i)=>[i,S]).filter(([i,S])=>S.includes(187)),keys=new Set(group.map(([i])=>i));
console.log({n:G.ls.length,d:G.diam,ecc:G.ecc,sub:group.map(([i,S])=>[i,S.filter(v=>!Q.includes(v)).sort((u,v)=>u-v)]),subE:G.edges.filter(([i,j])=>keys.has(i)&&keys.has(j)),double:{size:H.ls.length,d:H.diam,ecc:H.ecc,edges:H.edges.length},common:Q.filter(x=>H.ls.every(y=>y.includes(x))),robustness:[...sizes]});

console.log(H.ls.filter((S,i)=>L[i][1]===5).map(S=>({removed:Q.filter(x=>!S.includes(x)),added:S.filter(x=>!Q.includes(x)).sort((a,b)=>a-b)})));
const variant=v=>v.filter(x=>![187,43,59].includes(x)).sort((a,b)=>a-b).join(",");
for(const a of G.ls)if(G.ls.filter(b=>variant(b)===variant(a)).length!==3)throw Error("not a product");
if(G.edges.length!==36||G.diam!==5||H.ls.length!==18||H.edges.length!==90||H.diam!==2||L.filter(z=>z[1]===5).length!==3)throw Error("component census");
```
