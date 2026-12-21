# Four missing mod-five vetoes require eight protected sites

In [the same seven coarse panels](gauss-gilbreath-protected-mod-five-vetoes-three-erasures.md), keep all mod-three nondivisibility checks, reveal no start residues, and allow any four unprotected mod-five vetoes to be erased. The exact optimum is **eight protected sites**, with **eight** optimum banks. This is not the number of all mod-five tests, and it is a finite fixture certificate, not Gilbreath's conjecture.

Allowing four zeros in the diagonal replay gives 227 distinct mandatory loss sets, of which 33 are inclusion-minimal (the 15 earlier pairs/triples and 18 new four-sets). The three panels with any new size-four obstruction have 37, 16,015 and 13,005 bad phase/tape pairs respectively. The others have zero.

For a lower bound, the prior three-loss constraints need at least seven marks. Every optimal seven-mark bank has only two sites in the early panel: one from {8863,8933}, one from {8839,8887}. Neither pair can hit the new four-set {8681,8779,8837,8849}. Thus at least eight marks are necessary. One optimum is
```
8837,8839,8863,1551619,1551623,1551647,1551793,1551887
```
The full replay verifies the upper witness and counts all eight optima, branching only on an as-yet-unhit set.

```js


const specs=[[10,8933],[10,8951],[30,1446829],[30,1446889],[30,1446901],[30,1552079],[30,1552121]];
const N=1552121,com=new Uint8Array(N+1);
for(let i=2;i*i<=N;i++)if(!com[i])for(let j=i*i;j<=N;j+=i)com[j]=1;
const P=[];for(let i=3;i<=N;i+=2)if(!com[i])P.push(i);

function collect(){
const out=[];
for(const [d,p] of specs){
 let i=P.indexOf(p),S=P.slice(i-d-22,i+1), B=S.slice(1).map((x,j)=>{let y=(x-S[j])/2,b=1+4*Math.floor((y-1)/4);return b+(b%2!==y%2?1:0)});
 const rows=Array.from({length:S.length},()=>new Int32Array(S.length));let best=4,num=0,example=[],path=[],edges=new Map();
 function dfs(l,r,s,k){
 if(l===B.length){if(rows[l][l-1]<2)return;const key=path.filter(Boolean).join(',');edges.set(key,(edges.get(key)??0)+1);return;}
 for(let a=B[l];a<=B[l]+2;a+=2){const u=(r+2*a)%3,v=(s+2*a)%5;let n=k+(v===0);if(!u||n>best)continue;path[l+1]=v?0:S[l+1];let w=rows[l+1],h=rows[l];w[0]=a;for(let j=1;j<=l;j++)w[j]=Math.abs(w[j-1]-h[j-1]);dfs(l+1,u,v,n);}
 }
 for(let r of [1,2])for(let s=0;s<5;s++){path[0]=s?0:S[0];dfs(0,r,s,+(s===0));}
 out.push([p,[...edges]]);}
return out;}

const source=collect();
const E=[...new Set(source.flatMap(([,z])=>z.map(([s])=>s)))]
 .map(x=>x.split(",").map(Number)).sort((a,b)=>a.length-b.length);
const F=E.filter((h,i)=>!E.slice(0,i).some(g=>g.every(x=>h.includes(x))));
let best=Infinity,A=new Set();
function walk(H,S){
 if(!H.length){
  if(S.length<best){best=S.length;A=new Set()}
  if(S.length===best)A.add([...S].sort((a,b)=>a-b).join());
  return;
 }
 if(S.length>=best)return;
 for(const v of H[0])walk(H.filter(h=>!h.includes(v)),[...S,v]);
}
walk(F,[]);
if(E.length!==227||F.length!==33||best!==8||A.size!==8||
 !A.has("8837,8839,8863,1551619,1551623,1551647,1551793,1551887"))
 throw Error("four-erasure certificate");
```
