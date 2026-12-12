# Frankl 161: the ideal constraint closes the K3+K2 one-constant lift

**Conditional branch exclusion.** Under the stabilized assumptions used by [Nemenyi's empty/full trace split](https://github.com/eliottcassidy2000/math/commit/df4d37692784c26afe06e8f743d7271fcaee761c), the \(n=15\), split-witness, one-constant/one-varying \(K_3+K_2\) chart is impossible. The 108 projected certificates do not lift: each contains a purported \(z\)-basis whose witness and active edge already force it into \(H\). This closes precisely that chart. It does not settle the normalized 161-row problem or change a universal bound.

[Nemenyi's concurrent exclusion](https://github.com/eliottcassidy2000/math/commit/d14a23e6469a86873187f8bbd6e3344b2d3f0099) closes the same chart by enforcing the absorber and witness-free edge lifts under actual unions. The ideal filter below is an alternative shorter certificate, with no extra branch excluded.

## A one-row obstruction

Use \(H=\{A:A\cup\{x\}\in\mathcal F,\ x\notin A\}\) and \(L=\{A:A\in\mathcal F,\ x\notin A\}\). [The lift ledger](https://github.com/eliottcassidy2000/math/commit/298b52b472247247cb3f32ed788a30d35e130daa) shows that \(H\) is an upper ideal in \(H\cup L\), and \(H\cap L=P_x\) is the family of edge bases. In this branch \(y\) is constant \(1\) on \(P_x\). Thus \(L\) contains no \(y\)-free row from \(H\). Indeed an \(x\)-free row \(B\) containing \(C\in H\) forces \(B+x=(C+x)\cup B\) into the original family.

By the forced rank-four packets, for each graph edge \(e\) the projected rows \(e+u\) and \(e+v\) both occur in \(H\). A \(z\)-basis is an actual \(x\)-free, \(y\)-free row. If it contains a witness \(w\in\{u,v\}\) and an entire graph edge \(e\), then \(e+w\subseteq B\), forcing \(B\in H\cap L\), a contradiction. Therefore in either inactive bank its active support is independent in \(K_3+K_2\) whenever it carries a witness. This filter does not depend on shell overlaps or inactive size.

A stronger form also holds: if **any** \(z\)-basis contains a witness, the union of **all** their active masks is independent. Take the union of all \(z\)-bases in \(L\), still missing \(y\), and repeat the same test. The single-row form already suffices below.

## Exact compatible replay

Retain Nemenyi's forced \(y\)-basis family (active masks \(30,29,27,7\)), two inactive banks for \(z\), and a combined budget of 19 rows for traces \(01,11\). Both banks must occur. The physical antichain check, shell erasures, and empty intersection are unchanged. The only new restriction rejects a tagged \(z\)-mask containing \(3,5,6,\) or \(24\).

A complete actual family would have a subfamily certifying both bank occupations and all omissions: whenever an omission is still uncovered, choose a basis omitting that point, or add one from a missing bank. Its mask cost can only decrease on taking a subfamily. Thus the first-uncovered-point search is valid for exclusion and does not need to enumerate every full family. Without the new filter it reproduces 108 certificates with minimum cost 18. With the filter it visits 125 bounded states and accepts none. No rank, entropy, or ground-size claims beyond the pinned starting assumptions enter the new step.

The three mechanisms are distinct: [the exact projected trace split](https://github.com/eliottcassidy2000/math/commit/df4d37692784c26afe06e8f743d7271fcaee761c) provides the finite compatible search, [the rank-four lift ledger](https://github.com/eliottcassidy2000/math/commit/298b52b472247247cb3f32ed788a30d35e130daa) supplies the physical forced witnesses, and [the absorber argument](https://github.com/eliottcassidy2000/math/commit/4dac2f52e0aab0c4db0e1425f2734ea79a519f42) shows why constraints on all actual \(x\)-free rows are stronger than counts on projected masks.

```js
function run(edges,ideal){
 const T=31,U=127,Ls=new Set([0]),bc=x=>{let n=0;for(;x;x&=x-1)n++;return n},pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n},bit=x=>1n<<BigInt(x);
 for(const e of edges)for(const s of [...Ls])Ls.add(e|s);Ls.delete(0);const L=[...Ls];
 const lt=(a,b)=>(a&b)===a;
 const shape=b=>L.reduce((c,s)=>c|bit(s|b|32)|bit(s|b|64)|bit(s|b|96),0n);
 const shell=[63,95,127,126,125,123,119,111].reduce((c,x)=>c|bit(x),0n);
 let Ys=new Map();
 function enumY(cover,out,ys){
  if(pc(out)>5)return;
  if(cover===T){Ys.set(ys.reduce((s,y)=>s|bit(y),0n),ys);return}
  const pick=(T^cover)&-(T^cover);
  for(let a=0;a<=T;a++)if(!(a&pick)&&bc(a)>=3&&!ys.some(y=>lt(a,y)||lt(y,a)))
    enumY(cover|(T^a),L.reduce((c,x)=>c|bit(x|a),out),[...ys,a]);
 }
 enumY(0,0n,[]);
 let count=0,min=20,sol=[];
 for(const ys of Ys.values()){
  const A=[[],[]];
  for(let z=0;z<=U;z++){
   if((z&96)===96)continue;
   if(ideal&&(z&96)&&edges.some(e=>(e&z)===e))continue;
   const raw=shape(z), both=ys.reduce((c,y)=>c|shape(z|y),0n);
   if(bc(z)>=3)A[0].push([z,raw,both]);
   A[1].push([z,raw&~bit(127),both&~shell]);
  }
  const visited=new Set();
  function go(m,zs,a,b,c,d){
   const cost=pc(a)+pc(b)+pc(c)+pc(d);
   if(cost>=20)return;
   const g=(zs.some(z=>z[0]===0)?1:0)|(zs.some(z=>z[0]===1)?2:0);
   const id=zs.map(([i,z])=>128*i+z).sort((a,b)=>a-b).join();
   if(visited.has(id))return;visited.add(id);count++;
   if(m===U&&g===3){min=Math.min(min,cost);sol.push({ys,zs,cost});}
   const q=(U^m)&-(U^m);
   for(let i=0;i<2;i++)for(const [z,r,s] of A[i]){
    if(q && z&q && (g&(1<<i)))continue;
    if(zs.some(([j,t])=>i===j?(lt(z,t)||lt(t,z)):i===0?lt(z,t):lt(t,z)))continue;
    go(m|(U^z),[...zs,[i,z]],i?a:a|r,i?b|r:b,i?c:c|s,i?d|s:d);
   }
  }
  go(0,[],0n,0n,0n,0n);
 }
 return {ys:Ys.size,count,min,sol};
}
const B=run([3,5,6,24],false), A=run([3,5,6,24],true); const out=[B.ys,B.count,B.min,B.sol.length,A.count,A.sol.length];
if(out.join()!=='1,9543,18,108,125,0')throw Error(out);
console.log(out);
```
