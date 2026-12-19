# Which trusted parity positions shrink the span alphabet for one erasure?

In the [width-seven erasure problem](https://github.com/eliottcassidy2000/math/blob/bb5ecaedd10283c92d24a4b5848643e08c4d7c8c/research/heraclitus-gilbreath-width-seven-erasure-span-tag-pareto.md), trust all seven half-gap parity bits at the decoder, allow one wrong comparison sign and one independently erased fresh second-bit query. The goal is exactly two fresh queries and a binary supplementary tag. Here the tag **encoder** may use only specified parity positions, besides the span; these positions are fixed in advance. This is a different problem from the [one fresh lie conditioned on all parity](https://github.com/eliottcassidy2000/math/blob/1da38d4862ff063ef976afe9eed8763ad672fef0/research/gilbreath-width-seven-parity-conditioned-tag-optimal.md).

On the cap-14 necessary wheel (and hence for upper bounds on actual windows starting beyond 7), the exact minimum number of parity positions the encoder must inspect is:
| Tag argument besides the chosen parity positions | Minimum | All minimum position sets, zero-based from the left |
|---|---:|---|
|Compressed span S=sum floor(gap/2)|2|{2,6}, {3,6}|
|Physical span (equivalently sum of half-gaps)|1|{1}, {2}, {3}|

The minima in this table are certified on the necessary wheel, not claimed sharp on prime-realizable words. The number of fresh queries itself must be at least two on actual primes by the already named equal-span pair. The tag still has two output symbols; the parity positions are pre-existing trusted data, not extra queries or extra output symbols.

If the encoder can use all parity bits, there is also a particularly simple tag per parity: mark a singleton or two consecutive S values with 1, all other values with 0. Among the 109 parities having mixed-labelled baseline reports, 49 need no nonconstant tag, another 45 can use a singleton, and the remaining 15 can use two consecutive values. These counts optimize the size of the marked set of S values (allowing the constant tag as size zero).

## Exact decision certificate

For each actual reported sign log and parity, keep the unlike-label masks within each tag. Two fresh queries with one erasure are possible exactly iff **two cells belong to every such mask**. This is necessary even adaptively: if the second report is erased the first query by itself has to identify the label; if the first is erased, the second distinct query by itself has to identify it. It suffices to choose two cells from the intersection.

Enumerate the capped words on the wheel through 7 and generate all one-error comparison reports. Group the report constraints by the projection of parity available to the tag encoder. Inside each group, take all span values mentioned in a relevant pair. Enumerate their binary assignments up to color complementation, explicitly reject any merged pair differing at fewer than two cells, then in every original report check both color-specific intersections, *keeping the full original decoder parity*. In particular a pairwise graph alone is insufficient. Each admissible assignment can be used as a constructive look-up tag; each failed group exhausts all possible tags on those input coordinates. Multiplying physical span by a fixed factor 2 does not affect this enumeration. Using the sum of half-gaps instead of compressed span adds the parity-dependent offset, since sum(gap)=2S+number of odd gaps. That offset explains why the two rows are not equivalent when the encoder sees only some parity bits. The decoder still knows them all.

This is a finite local readout calculation, not a bound on the uncapped prime-2 wall.

```js
const W=[], R=new Map();
function go(w,c,off){
 if(w.length<7){for(let i=1;i<=7;i++){if(c+(i>4)>2)continue;const o=[...off,off.at(-1)+2*i];if([3,5,7].some(p=>o.length>=p&&new Set(o.map(x=>x%p)).size===p))continue;go([...w,i],c+(i>4),o);}return;}
 let a=w,D="",B=0,j=0,hit=-1;
 while(a.length){if(j&&a[0]>1&&hit<0)hit=7-a.length;for(const x of a){B|=((x>>1)&1)<<j;j++;}const d=a.slice(1).map((x,i)=>x-a[i]);D+=d.map(x=>1+Math.sign(x)).join("");a=d.map(Math.abs);}
 const p=w.map(x=>x&1).join(""),S=w.reduce((s,x)=>s+(x>>1),0), id=W.length;W.push({w,S,B,hit,p});
 function add(d){const key=p+d;if(!R.has(key))R.set(key,[]);R.get(key).push(id);}
 add(D);for(let i=0;i<D.length;i++)for(const c of "012")if(D[i]!==c)add(D.slice(0,i)+c+D.slice(i+1));
}
go([],0,[0]);
const Q=[...R.values()].filter(a=>new Set(a.map(i=>W[i].hit)).size>1).map(a=>a.flatMap((u,i)=>a.slice(i+1).filter(v=>W[u].hit!==W[v].hit).map(v=>[u,v,W[u].B^W[v].B])));
const M=new Map;for(const z of Q)for(const [u,v,b] of z)M.set(u+":"+v,[u,v,b]);
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function graph(s,ok=()=>true){const E=new Map(), loops=[];for(const [u,v,b] of M.values()){if(pop(b)>=s||!ok(u,v))continue;const [a,d]=[W[u].S,W[v].S].sort((a,b)=>a-b);
 if(a===d){loops.push([u,v]);continue;}const x=a+":"+d;if(!E.has(x))E.set(x,[u,v]);}return [E,loops];}
const N=1+Math.max(...W.map(x=>x.S));
function color(s,E,k,check=true){
 const G=Array.from({length:N},()=>[]);for(const ed of E.keys()){const [a,b]=ed.split(":").map(Number);G[a].push(b);G[b].push(a);}
 const L=G.map((_,i)=>i).sort((a,b)=>G[b].length-G[a].length||a-b),C=Array(N).fill(-1);let opts=0;
 const relevant=Q.map(q=>q.map(([u,v,b])=>[W[u].S,W[v].S,b]));
 for(const x of L.slice().reverse())if(G[x].length===0&&!relevant.some(q=>q.some(z=>z[0]===x||z[1]===x)))L.pop();
 function dfs(i,n){if(i===L.length){opts++;return !check||relevant.every(q=>{
  const B=Array(k).fill((1<<28)-1);for(const [u,v,b] of q)if(C[u]===C[v])B[C[u]]&=b;
  return B.every(b=>pop(b)>=s);
 });}
 const x=L[i];for(let a=0;a<Math.min(n+1,k);a++){if(G[x].some(y=>C[y]===a))continue;C[x]=a;if(dfs(i+1,Math.max(n,a+1)))return true;C[x]=-1;}return false;}
 return dfs(0,0)?[C,opts]:null;
}
let Ns=new Map();for(const q of Q){const p=W[q[0][0]].p;if(!Ns.has(p))Ns.set(p,[]);Ns.get(p).push(q);}
const C=new Map,fail=[];
function solve(E,s){
 const S=[...new Set(E.flatMap(q=>q.flatMap(([u,v])=>[W[u].S,W[v].S])))].sort((a,b)=>a-b), N=S.length;
 const index=new Map(S.map((s,i)=>[s,i]));const B=E.map(q=>q.map(([u,v,d])=>[index.get(W[u].S),index.get(W[v].S),d]));
 const D=B.flat().filter(x=>pop(x[2])<s);
 for(let n=0;n<1<<(N-1);n++){const f=i=>i?(n>>(i-1))&1:0;if(D.some(([u,v])=>f(u)===f(v)))continue;
 if(B.every(q=>[0,1].every(t=>pop(q.filter(([u,v])=>f(u)===t&&f(v)===t).reduce((a,x)=>a&x[2],(1<<28)-1))>=s)))
 return S.filter((s,i)=>f(i));}
 return null;
}
let stats={zero:0,one:0,two:0,nonconsecutive:0};for(const [p,E] of Ns){
 const S=[...new Set(E.flatMap(q=>q.flatMap(([u,v])=>[W[u].S,W[v].S])))].sort((a,b)=>a-b);
 function ok(T){return E.every(q=>[0,1].every(t=>pop(q.filter(([u,v])=>+T.includes(W[u].S)===t&&+T.includes(W[v].S)===t).reduce((a,x)=>a&x[2],(1<<28)-1))>=2));}
 if(ok([]))stats.zero++;else if(S.some(s=>ok([s])))stats.one++;else if(S.some(s=>ok([s,s+1])))stats.two++;else if(S.some(s=>S.some(t=>s<t&&ok([s,t]))))stats.nonconsecutive++;else throw p;
}
text(stats);
for(const raw of [false,true]){
 const orig=W.map(w=>w.S);
 if(raw)for(const w of W)w.S=2*w.S+[...w.p].filter(x=>x==="1").length;
 const vals=[];
 for(let k=0;k<=7;k++){for(let mask=0;mask<128;mask++){if(pop(mask)!==k)continue;
  const H=new Map();for(const [p,E] of Ns){const g=parseInt(p,2)&mask;if(!H.has(g))H.set(g,[]);H.get(g).push(...E);}
  if([...H.values()].every(E=>solve(E,2)!==null))vals.push(mask);
 }if(vals.length){text({raw,k,vals});break;}}
 W.forEach((w,i)=>w.S=orig[i]);}
```
