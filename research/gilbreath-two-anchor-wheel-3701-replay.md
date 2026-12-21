# Two-anchor Gilbreath replay at wheel cutoff 3701

An independent replay of [the cutoff-3761 causal-gluing certificate](https://github.com/eliottcassidy2000/math/blob/69e2a2fe4b010ad855190c69158d5d9b2635634b/research/gilbreath-two-anchor-wheel-all-completions-coalesce-by-129.md) exactly reproduces all three stages and 5,263 tests. The same proof works at **3701**, with no additional anchors or magnitude observations. The fixed inputs are still the first 1,048,577 primes starting at 3 *only through their indexed mod-4 endings* and their two exact endpoints. The actual list is generated during replay solely to extract these inputs.

At 3701 the wheel leaves 2,519 ambiguous ranks in 1,124 blocks; the first raw block starts at zero-based half-gap 895,309. The table records every merge pass:

| Groups | Largest product | Max healing depth | Cumulative checks |
|---:|---:|---:|---:|
| 1124 | 55 | 142 | 3827 |
| 912 | 216 | 142 | 7012 |
| 906 | 960 | 142 | 8390 |
| 905 | 3840 | 142 | 12230 |

The earliest reference is binary at depth 146. The first 146 half-gaps are forced; prepending 1 to their doubled values gives 147 leading ones under direct folding. Therefore every wheel completion gives the full finite leading wall: agreement by depth 142 forces the reset at 146, and the binary tail maintains the wall. This does not give a uniform cutoff or control of arbitrary prime endings.

Runnable JS (print the return value); for the 3761 comparison pass H=256:

```js
const replay = (cut,N=1048576,H=256,limit=200000)=>{
const M=16290089, s=new Uint16Array(M+1); for(let p=2;p*p<=M;p++)if(!s[p])for(let j=p*p;j<=M;j+=p)if(!s[j])s[j]=p;
let P=[];for(let j=3;j<=M;j+=2)if(!s[j])P.push(j);
let C=[];for(let j=3;j<=P[N];j+=2)if(!s[j]||s[j]>cut)C.push(j);
let E=[0],L=Array(N+1);L[N]=C.length-1;for(let i=1;i<=N;i++){let j=E[i-1]+1;while((C[j]^P[i])&2)j++;E.push(j)}for(let i=N-1;i>=0;i--){let j=L[i+1]-1;while((C[j]^P[i])&2)j--;L[i]=j}
let ref=Int16Array.from(E.slice(1),(x,i)=>(C[x]-C[E[i]])/2);
let blocks=[];let amb=0;for(let i=1;i<N;i++)if(E[i]!=L[i]){const lo=i-1;while(E[i]!=L[i])i++;const hi=i;amb+=hi-lo-1;let opts=[];function dfs(k,j,a){if(opts.length>=limit)return;if(k===hi){opts.push([...a,(C[E[hi]]-C[j])/2]);return}for(let y=Math.max(j+1,E[k]);y<=L[k];y++)if(((P[k]^C[y])&2)===0){a.push((C[y]-C[j])/2);dfs(k+1,y,a);a.pop()}}dfs(lo+1,E[lo],[]);blocks.push({lo,hi,opts});}
let checks=0;
function test(bs){const lo=bs[0].lo,hi=bs.at(-1).hi,prod=bs.reduce((a,b)=>a*b.opts.length,1);if(prod>=limit)return{bs,lo,hi,prod,T:H+1};const start=Math.max(0,lo-H),end=Math.min(N,hi+H);let raw=ref.slice(start,end),rows=[raw];for(let r=0;r<H;r++){let a=rows.at(-1);rows.push(a.slice(1).map((v,i)=>Math.abs(v-a[i])))}let T=0; const dfs=k=>{if(k<bs.length){for(let a of bs[k].opts){raw.set(a,bs[k].lo-start);dfs(k+1)}return}checks++;let a=raw.slice();for(let r=0;r<=H;r++){let has=false; const rr=rows[r];for(let i=Math.max(0,lo-start-r);i<Math.min(a.length,hi-start);i++)if(a[i]!==rr[i]){has=true;break}if(!has){T=Math.max(T,r);return}for(let i=0;i+1<a.length;i++)a[i]=Math.abs(a[i]-a[i+1]);a=a.subarray(0,a.length-1)}T=H+1};raw=raw.slice();dfs(0);return{bs,lo,hi,prod,T}}
let G=blocks.map(b=>test([b])),hist=[];while(true){hist.push({groups:G.length,largest:Math.max(...G.map(g=>g.prod)),T:Math.max(...G.map(g=>g.T)),unresolved:G.filter(g=>g.T>H).length,checks});let out=[];for(let i=0;i<G.length;i++){let j=i;for(let k=i;k<=j;k++)for(let l=j+1;l<G.length&&G[l].lo-G[k].hi+1<=G[k].T;l++)if(Math.min(G[k].T,G[l].T)>=G[l].lo-G[k].hi+1)j=l;out.push(j===i?G[i]:test(G.slice(i,j+1).flatMap(g=>g.bs)));i=j}if(out.length===G.length)break;G=out;if(G.some(g=>g.prod>=limit))break;}
let a=ref.slice(),reset=0;while(reset<H&&a.some(x=>x>1)){for(let i=0;i+1<a.length;i++)a[i]=Math.abs(a[i]-a[i+1]);a=a.subarray(0,a.length-1);reset++}return {cut,amb,blocks:blocks.length,first:blocks[0]?.lo,reset,hist,G:G.filter(g=>g.T>H).slice(0,8).map(({lo,hi,prod,T})=>({lo,hi,prod,T}))};}
console.log(replay(3701, 1048576, 146, 10000));
```
