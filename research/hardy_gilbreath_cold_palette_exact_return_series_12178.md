# Exact return series for the 21-position cold palette

The [21-position all-wheel palette](https://github.com/eliottcassidy2000/math/blob/dcda97894dbbb18c84e6655d6d7774b7aba60b19/research/hardy_gilbreath_all_wheel_cold_language_base_1214.md) in the wake of the short-return grammars has a compact exact rational return series. At hub (54,55), let a_j count returns of length 4j. Then
```
Σ a_j z^j = (1−3z+2z²−z⁶+z⁷)
           / (1−4z+4z²−z⁴+2z⁵−z⁶+z⁷+z¹⁰).
```
An exact integer check at 10,000 steps raises the all-wheel lower base to **strictly above 1.2178**, since a_2500·5000^10000 > 6089^10000. The same hot append and one common primorial drift work for concatenated returns. This is admissibility, not occurrence on consecutive primes.

**Finite recurrence proof.** Restrict the transition graph to states reachable from the hub and able to return. There are 56. The sequence a_j is one entry of successive powers of the fourth power of its 56×56 integral adjacency matrix. Once the candidate order-ten recurrence holds for 56 consecutive initial residuals, Cayley–Hamilton gives every subsequent residual. The following checks the numerator, all those residuals, and the integer lower bound independently from the short-return calculations.

```js
const C=[6,7,9,10,12,16,21,25,27,30,34,37,39,40,42,45,49,51,52,54,55];
const G=C.flatMap(a=>C.map(b=>[a,b])), m=new Map(G.map(([a,b],i)=>[a+','+b,i])), h=m.get('54,55');
const A=G.map(([a,b])=>[-1,1].map(s=>m.get(b+','+(2*b-a+s))).filter(x=>x!==undefined));
const R=A.map((_,i)=>A.flatMap((row,j)=>row.includes(i)?[j]:[]));
function reach(A){const q=[h],s=new Set(q);for(const u of q)for(const v of A[u])if(!s.has(v)){s.add(v);q.push(v);}return s;}
const L=reach(R), V=[...reach(A)].filter(x=>L.has(x)), idx=new Map(V.map((x,i)=>[x,i]));
const B=V.map(u=>A[u].filter(v=>idx.has(v)).map(v=>idx.get(v))), root=idx.get(h);
let dp=B.map((_,i)=>i===root?1n:0n), a=[1n];
for(let i=1;i<=10000;i++){dp=B.map(row=>row.reduce((s,j)=>s+dp[j],0n));if(i%4===0)a.push(dp[root]);}
const den=[1n,-4n,4n,0n,-1n,2n,-1n,1n,0n,0n,1n],num=[1n,-3n,2n,0n,0n,0n,-1n,1n];
if(V.length!==56)throw Error('core');
for(let i=0;i<66;i++){
 const z=den.reduce((s,x,j)=>s+(j<=i?x*a[i-j]:0n),0n);
 if(z!==(num[i]??0n))throw Error(i);
}
if(a[2500]*5000n**10000n<=6089n**10000n)throw Error('lower base');
```

The recurrence concerns a fixed palette and marked hub. It is not an optimality claim for all palettes, and no sieve assumption enters the integer count.
