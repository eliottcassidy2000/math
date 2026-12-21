# Repeated physical reads do not shorten the one-error cubic-gauge bank

In the [840-state six-name gauge product](shannon-six-name-cubic-gauge-product-read-budgets.md), with named support and normalized sign, the sharp fixed budget for one wrong answer is **23**: 14 physical reads on the K6 factor and 9 on the K5 pentagon factor. This holds even when using multiple physical copies of one logical site. The prior distinct-logical-site upper bound is therefore sharp in the full physical model.

Each factor requires weighted distance at least 3 because the other factor can be held fixed. Conversely, the two independent distance-three banks suffice for the product. A multiplicity above 3 never helps a distance-three test; thus it suffices to cover the supports of all differences of the two 2-factor families with weights 0 through 3. For K5 every 2-factor is a pentagon. The following replay enumerates the distinct logical sites queried first, then adds physical copies only where a difference still needs them. Each 4-copy or 6-copy site has enough stock. Branching on any unmet difference is exact, since every feasible extension must add a copy on that difference. The first successful bank simply omits one site per factor.

```js
function calc(n,q){
const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
const R=1<<E.length,P=new Uint8Array(R);for(let s=1;s<R;s++)P[s]=P[s>>1]+(s&1);
const C=[];for(let s=0;s<R;s++)if(P[s]===n){const d=Array(n).fill(0);E.forEach(([i,j],k)=>{if(s>>k&1){d[i]++;d[j]++}});if(d.every(x=>x===2))C.push(s)}
const D=[...new Set(C.flatMap((a,i)=>C.slice(i+1).map(b=>a^b)))];
const z=Array(E.length).fill(0);
for(let s=0;s<R;s++)if(P[s]<=q){
  const J=D.filter(x=>P[x&s]<3).map(x=>[x&s,3-P[x&s]]);if(J.some(([x])=>!x))continue;
  function win(b){
    let hit=0,k=0;
    for(const [v,d] of J){let t=d;for(let j=0;j<z.length;j++)if(v>>j&1)t-=z[j];if(t>b)return false;if(t>0&&(!hit||P[v]<P[hit])){hit=v;k=t}}
    if(!hit)return true;
    for(let j=0;j<z.length;j++)if(hit>>j&1&&z[j]<2){z[j]++;if(win(b-1))return true;z[j]--}
    return false;
  }
  if(win(q-P[s]))return E.map((_,i)=>(s>>i&1)+z[i]);
}
return null;
}
for(const [n,q] of [[6,14],[5,9]])\n  if(calc(n,q-1)!==null||calc(n,q)===null)throw Error("certificate failed");
```
