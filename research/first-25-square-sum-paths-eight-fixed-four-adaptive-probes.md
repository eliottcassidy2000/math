# Read the ten square-sum paths with eight fixed edge queries or four adaptive queries

In the [first-25 port census](./first-25-farey-reflection-and-square-sum-seams.md), ten spanning paths split as four and six according to the port at 24. Take one of those ten paths as a hidden input; an allowed physical query asks if a particular undirected edge occurs. Since each endpoint pair has a unique path and 18 is always an endpoint, identifying the remaining endpoint is equivalent to identifying the path. Probes are noiseless.

**Eight fixed edge reads are necessary and sufficient**. There are 17 nonconstant edge columns; all other edges are irrelevant. None of the 19,448 seven-column subsets separates the ten rows. Exactly 192 eight-column subsets separate them; the first in string order uses edges
(1,24),(1,3),(11,14),(12,13),(2,7),(3,13),(3,6),(4,5).
The seven-column exhaustion also rules out every smaller subset by monotonicity.

**Four adaptive reads are necessary and sufficient**. Three binary reads cannot identify ten states. The tree below meets four, reading (1,24) first. In [edge, present branch, absent branch] notation:

    [(1,24),
       [(1,3), 8, [(13,23), [(3,6), 10, 3], 23]],
       [(11,14), [(2,7), 9, 2],
         [(12,13), [(4,5), 11, 4], [(3,13), 22, 13]]]]

The port bit is not merely a descriptive label: it is the root of an optimal physical decision tree. This is a noiseless counterpart to the archive's fixed-bank versus feedback reading budgets. It asks a different question from restoring the Rule 90 graph: a read reveals membership but does not change any edges.

```js
function census(n){const adj=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>i!==j&&Number.isInteger(Math.sqrt(i+j+2)))); const E={};let path=[];const start={};function walk(u,seen){if(path.length===n){const a=path[0]+1,b=u+1;if(a<b){const k=a+','+b; (E[k]??=[]).push(path.map(x=>x+1));}return;}
for(const v of adj[u])if(!(seen&(1<<v))){path.push(v);walk(v,seen|1<<v);path.pop();}}
for(let u=0;u<n;u++){path=[u];walk(u,1<<u);}return E;}
const out=(()=>{
const P=Object.values(census(25)).flat().sort((a,b)=>(a[0]===18?a.at(-1):a[0])-(b[0]===18?b.at(-1):b[0])),L=[...new Set(P.flatMap(p=>p.slice(1).map((v,i)=>[v,p[i]].sort((a,b)=>a-b).join(','))))].sort();
const B=L.map(e=>P.map(p=>p.some((v,i)=>i&&[v,p[i-1]].sort((a,b)=>a-b).join(',')===e)?1:0));
const M=B.map((b,i)=>b.every(x=>x===b[0])?null:i).filter(i=>i!==null);
const solve=d=>{let N=0,first=null;function dfs(s,j){if(s.length===d){const a=P.map((_,z)=>s.map(i=>B[i][z]).join(''));if(new Set(a).size===10){N++;first??=s.map(i=>L[i]);}return;}for(let t=j;t<M.length;t++)dfs([...s,M[t]],t+1);}dfs([],0);return{d,N,first};};
const dp=new Map(), treeMap=new Map();function depth(S){if(S.length<2)return 0;let k=S.join(',');if(dp.has(k))return dp.get(k);let q=99;for(let i of M){const a=S.filter(z=>B[i][z]),b=S.filter(z=>!B[i][z]);if(a.length&&b.length){const w=1+Math.max(depth(a),depth(b));if(w<q){q=w;treeMap.set(k,[i,a,b]);}};}dp.set(k,q);return q;}
const smart=depth(P.map((_,i)=>i)); function tr(S){if(S.length===1){const p=P[S[0]];return p[0]===18?p.at(-1):p[0];}const [i,a,b]=treeMap.get(S.join(','));return [L[i],tr(a),tr(b)];}return {tree:tr(P.map((_,i)=>i)),paths:P.map(p=>p[0]===18?p.at(-1):p[0]),inventory:L.length,live:M.length,cout:[solve(7),solve(8)],adaptive:depth(P.map((_,i)=>i)),probes:M.map(i=>[L[i],B[i].join('')])};
})();
if(out.cout.map(x=>x.N).join()!=="0,192"||out.adaptive!==4||out.live!==17)throw Error(JSON.stringify(out));
```
