# All small temporal periods of the Rule 30 trit map, at every width

The [large-depth fiber discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796980951418919) distinguishes the homogeneous two-cycle from other large basins. One can classify **all cycles of temporal length at most ten simultaneously at every spatial width**, without imposing a width cutoff. This is about the trit map, not ordinary binary Rule 30 on a seed.

Use the oriented local update `T(w)_i = f(w_i,w_(i+1))`, where
`f(a,b) = ((a≠0) XOR (b=2)) ? 2 : (a=2)`
on the ternary ring. All cycle counts below retain the site labels and count a temporal orbit just once.

| Exact temporal period | Number of cycles on width n |
|---:|:---|
| 1 | 1 |
| 2 | 1 |
| 3 | 0 |
| 4 | 2 [8 divides n] |
| 5 | [5 divides n] |
| 6 | 0 |
| 7 | 4 [4 divides n] + 9 [63 divides n] |
| 8 | 5 [40 divides n] |
| 9 | 8 [72 divides n] + 19 [171 divides n] |
| 10 | 3 [15 divides n] |

In particular there is no three- or six-cycle at any width, and a period-nine state needs width at least 72. The period-seven count mixes two different mechanisms: the four-site motif classes cycle through seven different spatial necklaces, whereas the 63-site motif rotates 27 slots in one update. The two period-nine motifs rotate 56 and 133 slots on widths 72 and 171 respectively. Thus quotienting spatial rotations first can identify an entire temporal cycle.

## Finite transfer certificate for arbitrary n

For fixed t, compute the letter T^t(w)_i using just the t+1 consecutive letters starting at i (right-neighbor dependence). Make the order-t de Bruijn graph on all ternary t-blocks, retaining the edge determined by a (t+1)-block precisely when its triangular update equals its first letter. Closed walks of length n with a specified starting vertex correspond bijectively to labeled width-n words fixed by T^t. This includes n<t: both the walk and its word wrap, so the initial t-block is still determined by the labeled word.

Every closed walk stays in a single strongly connected component. The replay constructs the exact adjacency and its reverse, computes strong components in two passes, discards singleton components without loops, and verifies that every remaining vertex has exactly one internal outgoing edge. Thus each recurrent component is a single directed cycle. Its length d contributes d labeled fixed words if d divides n and zero otherwise. Here are the component lengths (a repeated number records distinct components):
```text
t= 1  1
t= 2  1,1,1
t= 3  1
t= 4  1,1,1,8
t= 5  1,5
t= 6  1,1,1
t= 7  1,4,4,4,4,4,4,4,63
t= 8  1,1,1,8,40
t= 9  1,72,171
t=10  1,1,1,5,15,15
```
The exact orbit counts follow by removing all proper-divisor fixed sets from the fixed count at t, then dividing by t. In the width-four contribution to t=7 there are seven distinct spatial classes of order four. No one of them can be invariant under T, since rotation on four sites has order dividing four rather than seven. The 63-site and period-nine rotation statements are checked on extracted motif words. In particular the temporal period and the smallest compatible spatial period are different variables.

This uses the same “keep the marked fixed classes until inversion” principle as the archived [Burnside marks of oriented carriers](https://github.com/eliottcassidy2000/math/commit/6ad7c3276a6e6541d99d49aec485c24826e386ee). It complements, rather than strengthens, the [all-depth Fibonacci fiber entropy bound](https://github.com/eliottcassidy2000/math/commit/9598d9ca0a01aea68e67913bc51769e47ced1461): the atlas counts periodic states, not the basin sizes feeding them.

## Exact replay

In addition to the finite transfer certificate, the direct trit update checks 295,230 labeled word/time pairs at widths 1 through 9.

```js

const f=(a,b)=>((a!==0)^(b===2))?2:+(a===2);
function atlas(t,k){
 const a=Math.min(0,k),b=Math.max(t,k),w=b-a,N=3**w,A=Array.from({length:N},()=>[]),B=Array.from({length:N},()=>[]);
 for(let n=0;n<3*N;n++){
  let z=n;const s=new Uint8Array(w+1);
  for(let i=0;i<=w;i++){s[i]=z%3;z=Math.floor(z/3);}
  const g=s.slice(-a,-a+t+1);
  for(let j=t;j>0;j--)for(let i=0;i<j;i++)g[i]=f(g[i],g[i+1]);
  if(g[0]===s[k-a]){const u=n%N,v=Math.floor(n/3);A[u].push(v);B[v].push(u);}
 }
 const done=new Uint8Array(N),order=[];
 for(let i=0;i<N;i++)if(!done[i]){
  const path=[[i,0]];done[i]=1;
  while(path.length){const p=path.at(-1),u=p[0];if(p[1]===A[u].length){path.pop();order.push(u);continue;}const v=A[u][p[1]++];if(!done[v]){done[v]=1;path.push([v,0]);}}
 }
 const tag=new Int32Array(N).fill(-1),C=[];
 for(let i=N-1;i>=0;i--){const u=order[i];if(tag[u]>=0)continue;
  const V=[u],j=C.length;tag[u]=j;
  for(let c=0;c<V.length;c++)for(const v of B[V[c]])if(tag[v]<0){tag[v]=j;V.push(v);}
  C.push(V);
 }
 return C.map((V,j)=>{
  const ways=V.map(u=>A[u].filter(v=>tag[v]===j));
  if(V.length===1&&!ways[0].length)return null;
  const simple=ways.every(x=>x.length===1);
  const orbit=[];
  if(simple){
   let u=V[0];const m=new Map(V.map((x,i)=>[x,ways[i][0]]));
   do{orbit.push(u%3);u=m.get(u);}while(u!==V[0]);
  }
  return {n:V.length,simple,word:orbit.join(""),counts:ways.map(x=>x.length).sort((a,b)=>a-b)};
 }).filter(Boolean).sort((a,b)=>a.n-b.n||a.word.localeCompare(b.word));
}

const EXPECT=[[],[1],[1,1,1],[1],[1,1,1,8],[1,5],[1,1,1],[1,4,4,4,4,4,4,4,63],[1,1,1,8,40],[1,72,171],[1,1,1,5,15,15]];
for(let t=1;t<=10;t++){
 const got=atlas(t,0);
 if(got.some(z=>!z.simple)||got.map(z=>z.n).join()!==EXPECT[t].join())throw Error("SCC census: "+t);
 const right=(w,k)=>w.slice(k)+w.slice(0,k),step=w=>Array.from(w,(x,i)=>f(+x,+w[(i+1)%w.length])).join("");
 for(const z of got){let w=z.word;for(let j=0;j<t;j++)w=step(w);if(w!==z.word)throw Error("motif "+t);}
 if(t===7){const w=got.find(z=>z.n===63).word;if(step(w)!==right(w,27))throw Error("shift63");}
 if(t===9)for(const z of got.filter(z=>z.n>1))if(step(z.word)!==right(z.word,z.n===72?56:133))throw Error("shift9");
}
let checks=0;
for(let n=1;n<=9;n++){
 const N=3**n,A=new Int32Array(N),c=new Int32Array(11);
 for(let x=0;x<N;x++){let z=x,b=[];for(let j=0;j<n;j++){b.push(z%3);z=Math.floor(z/3);}
  let p=1,v=0;for(let j=0;j<n;j++){v+=p*f(b[j],b[(j+1)%n]);p*=3;}A[x]=v;}
 for(let x=0;x<N;x++){let v=x;for(let t=1;t<=10;t++){v=A[v];c[t]+=+(v===x);checks++;}}
 for(let t=1;t<=10;t++)if(c[t]!==EXPECT[t].reduce((p,d)=>p+(n%d?0:d),0))throw Error("physical map");
}
if(checks!==295230)throw Error("audit count: "+checks);
console.log({lengths:EXPECT,checks});
```
